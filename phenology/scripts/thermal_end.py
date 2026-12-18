"""Thermal-time END model with a minimum ageing rate -- it always terminates.

FRC's end model is pure thermal time: from the start day, flowering progresses by
max(T - Tbase, 0) / EGDD per day and ends when progress reaches 1. On a day colder
than Tbase nothing happens at all, so in a cool autumn or at a cold site the
accumulation stalls and the plant blooms indefinitely (0.5% of site-years in
Tiers 1-2, 13% in Tier 3 at Tbase 10 C).

Biologically, flowers keep ageing when it is cold -- tissues senesce and the
plant's resources run down -- just more slowly. So each day contributes

    rate = r0 + k * max(T - Tbase, 0),      flowering ends when the sum reaches 1

  r0     chronological ageing; flowering can never outlast Dmax = 1 / r0 days
  k      warmth accelerating it -- FRC's thermal-time term

It nests both classic forms: r0 = 0 is FRC's pure thermal time, k = 0 a fixed
duration. Each species' data decides where it sits between them.

Fitting, per species and inside each training fold only:
  * Dmax is searched as a multiple m of the training median duration
    (MULTS), never beyond one year; Tbase over BASES.
  * For each (Tbase, m), k is the training median of (1 - D/Dmax) / G(D), where
    G(D) is the degree-days actually accumulated over the observed duration D --
    the same median-threshold construction FRC uses, with the ageing share
    removed first.
  * The (Tbase, m) with the lowest training RMSE in days is kept; the held-out
    fold is never seen.

Weather comes from the consolidated daily table, which holds the year after each
pair as well, so a late start can be walked past 31 December.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

HORIZON = 365                                   # days walked forward from the start
BASES = (0, 2, 5, 7, 10)
MULTS = (1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 8.0)


def temp_matrix(g: pd.DataFrame, weather) -> np.ndarray:
    """(n, HORIZON) daily mean temperature from each pair's start day onward.

    Day 0 is the start day. NaN where the weather record runs out.
    """
    n = len(g)
    T = np.full((n, HORIZON), np.nan, dtype=np.float32)
    cells = g["cell"].to_numpy()
    years = g["year"].to_numpy(dtype=int)
    starts = np.rint(g["start_doy"].to_numpy(dtype=float)).astype(int)
    for i in range(n):
        cur = weather.daily(cells[i], years[i])
        if cur is None:
            continue
        doy, t = cur
        seg = [t[doy >= starts[i]]]
        nxt = weather.daily(cells[i], years[i] + 1)
        if nxt is not None:
            seg.append(nxt[1])
        s = np.concatenate(seg)[:HORIZON]
        T[i, :len(s)] = s
    return T


def cum_gdd(T: np.ndarray, base: float) -> np.ndarray:
    """Cumulative degree-days from the start day; NaN once the record runs out."""
    return np.cumsum(np.clip(T - base, 0.0, None), axis=1, dtype=np.float32)


def walk(G: np.ndarray, r0: float, k: float) -> np.ndarray:
    """Predicted duration (days) for each row, given its cumulative degree-days.

    Returns np.inf where progress never reaches 1 within HORIZON on complete
    weather (non-termination), NaN where the weather ran out first.
    """
    days = np.arange(1, G.shape[1] + 1, dtype=np.float32)
    prog = r0 * days + k * G
    hit = prog >= 1.0
    any_hit = hit.any(axis=1)
    d = np.where(any_hit, hit.argmax(axis=1) + 1.0, np.inf)
    incomplete = ~np.isfinite(G[:, -1])
    return np.where(~any_hit & incomplete, np.nan, d)


def _k_for(Gd: np.ndarray, D: np.ndarray, dmax: float) -> float | None:
    ok = np.isfinite(Gd) & (Gd > 0) & (D < dmax)
    if ok.sum() < 2:
        return None
    return float(np.median((1.0 - D[ok] / dmax) / Gd[ok]))


def _fit(Gs: dict, D: np.ndarray, rows: np.ndarray):
    """Best (base, m, k, dmax) on the given rows, by in-sample RMSE in days."""
    med = float(np.median(D[rows]))
    best = None
    for base, G in Gs.items():
        Gd = G[rows, np.clip(D[rows].astype(int) - 1, 0, HORIZON - 1)]
        for m in MULTS:
            dmax = m * med
            # No flowering outlasts a year: that also guarantees every prediction
            # terminates inside the HORIZON walked.
            if dmax > HORIZON:
                continue
            k = _k_for(Gd, D[rows], dmax)
            if k is None or k < 0:
                continue
            p = walk(G[rows], 1.0 / dmax, k)
            ok = np.isfinite(p)
            if ok.sum() < 2:
                continue
            rmse = float(np.sqrt(np.mean((D[rows][ok] - p[ok]) ** 2)))
            if best is None or rmse < best[0]:
                best = (rmse, base, m, k, dmax)
    return best


def fit_predict(g: pd.DataFrame, y: np.ndarray, folds, weather
                ) -> tuple[np.ndarray, dict]:
    """Out-of-fold durations for one species, and what was chosen."""
    T = temp_matrix(g, weather)
    Gs = {b: cum_gdd(T, b) for b in BASES}
    D = np.rint(y).astype(float)
    pred = np.full(len(y), np.nan)
    chosen = []
    for tr, te in folds:
        trr = np.nonzero(tr & np.isfinite(D) & (D >= 1))[0]
        if len(trr) < 3:
            continue
        b = _fit(Gs, D, trr)
        if b is None:
            continue
        _, base, m, k, dmax = b
        tei = np.nonzero(te)[0]
        pred[tei] = walk(Gs[base][tei], 1.0 / dmax, k)
        chosen.append((base, m, dmax))
    if not chosen:
        return pred, {}
    c = pd.DataFrame(chosen, columns=["base", "m", "dmax"])
    info = {"tf_base": float(c.base.mode()[0]), "tf_m": float(c.m.mode()[0]),
            "tf_dmax": float(c.dmax.median()),
            "tf_nonterm": int(np.isinf(pred).sum())}
    return pred, info


def fit_full(g: pd.DataFrame, y: np.ndarray, weather) -> dict | None:
    """Deployment parameters, fitted on every pair of the species."""
    T = temp_matrix(g, weather)
    Gs = {b: cum_gdd(T, b) for b in BASES}
    D = np.rint(y).astype(float)
    rows = np.nonzero(np.isfinite(D) & (D >= 1))[0]
    b = _fit(Gs, D, rows)
    if b is None:
        return None
    rmse, base, m, k, dmax = b
    return {"Tbase": base, "r0": 1.0 / dmax, "k": k, "Dmax": dmax, "m": m,
            "train_rmse": rmse}


def frc_durations(g: pd.DataFrame, tbase: float, egdd: float, weather,
                  tupper: float | None = None) -> np.ndarray:
    """FRC's shipped pure thermal-time durations (r0 = 0), for reference.

    Follows their notebook 15: a day warmer than `tupper` (when set) contributes
    nothing; the start day's own degree-days count; duration = the index of the
    first day the accumulation reaches EGDD (so 0 if the start day alone does).
    np.inf where it is never reached. (Their daily mean is (Tmax + Tmin) / 2;
    ours is the mean of the hourly values -- a small difference.)
    """
    T = temp_matrix(g, weather)
    gdd = np.clip(T - tbase, 0.0, None)
    if tupper is not None and np.isfinite(tupper):
        gdd = np.where(T > tupper, 0.0, gdd)
    G = np.cumsum(gdd, axis=1, dtype=np.float32)
    hit = G >= egdd
    any_hit = hit.any(axis=1)
    d = np.where(any_hit, hit.argmax(axis=1).astype(float), np.inf)
    incomplete = ~np.isfinite(G[:, -1])
    return np.where(~any_hit & incomplete, np.nan, d)


# Default ageing multiple for species too sparse to fit one: Dmax = M_DEFAULT x the
# species' own median observed duration. Of the multiples tested (1.5, 2, 3) on the 121
# fallback species, 1.5 left the fewest Danish years ending after 31 December.
M_DEFAULT = 1.5


def fit_fixed(g: pd.DataFrame, y: np.ndarray, weather, tbase: float,
              m: float = M_DEFAULT) -> dict | None:
    """thermal_floor for species with 1-4 pairs: base and ageing multiple fixed, k fitted.

    Only k -- the warmth term -- comes from the species' own pairs; Tbase is the
    literature default FRC also uses and Dmax = m x the species' median duration.
    With one pair k reproduces that pair exactly, so the in-sample error says
    nothing about accuracy; what the form buys is guaranteed termination.
    If our weather covers none of its pairs there is no warmth information at all:
    k = 0 and Dmax = the observed median, i.e. a fixed duration equal to what was seen.
    """
    D = np.rint(np.asarray(y, float))
    ok = np.isfinite(D) & (D >= 1)
    if not ok.any():
        return None
    dmax = min(m * float(np.median(D[ok])), float(HORIZON))
    G = cum_gdd(temp_matrix(g, weather), tbase)
    Gd = G[np.arange(len(D)), np.clip(D.astype(int) - 1, 0, HORIZON - 1)]
    k = _k_for(Gd[ok], D[ok], dmax) if ok.sum() >= 2 else None
    if k is None:
        use = ok & np.isfinite(Gd) & (Gd > 0) & (D < dmax)
        if use.any():
            k = float(np.median((1.0 - D[use] / dmax) / Gd[use]))
        else:
            k, dmax = 0.0, float(np.median(D[ok]))
    return {"Tbase": float(tbase), "r0": 1.0 / dmax, "k": max(k, 0.0), "Dmax": dmax, "m": m}


def walk_series(temps: np.ndarray, start_idx: int, tbase: float, r0: float, k: float,
                tupper: float | None = None) -> float:
    """Days from start_idx until progress reaches 1 on a flat daily temperature series
    (np.inf if not within HORIZON). r0 = 0, k = 1/EGDD, tupper set gives FRC's model."""
    T = np.asarray(temps[start_idx:start_idx + HORIZON], float)
    gdd = np.clip(T - tbase, 0.0, None)
    if tupper is not None and np.isfinite(tupper):
        gdd = np.where(T > tupper, 0.0, gdd)
    prog = r0 * np.arange(1, len(T) + 1) + k * np.cumsum(gdd)
    hit = np.nonzero(prog >= 1.0)[0]
    return float(hit[0] + 1) if len(hit) else np.inf
