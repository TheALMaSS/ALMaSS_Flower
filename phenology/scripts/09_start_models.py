"""
Flowering START models: every method on every species with >= 5 start records.

All models are per species and scored on the same ten folds of that species' data:

    thermal       thermal time: the day cumulative degree-days from 1 January reach a
                  per-species threshold (the FRC form); base chosen per species
                  (thermal_start.py)
    climate       ridge regression on calendar-anchored weather features
                  (04_build_start_features.py), up to 20 selected inside each fold
    elastic_net   elastic net on 7 seasonal metrics x 5 seasons, seasons cut at the
                  species' mean flowering day (06_build_seasonal_features.py)
    lstm_mb64     LSTM on 21 daily weather series, trained in mini-batches of 64
                  (out-of-fold predictions from 08_lstm_cv.py --collect)

Scored by 10-fold out-of-sample prediction (MAE, RMSE, R2), against the FRC
published `MAE_start_days` where one exists. Each species' start method is the one
with the lowest RMSE; species with fewer than five start records keep the FRC
thermal-time model (12_species_tables.py).

Every feature is anchored to the calendar, never to the observed start; features
whose cut-off falls after a given observation's start are masked in
04_build_start_features.py. (The duration features of 03_build_features.py are
anchored on the observed start and would leak the target.)

Config keys: work_dir.

Outputs (in <work_dir>/phenology/tables/)
    start_model_comparison.csv     one row per species x method
    start_best_models.csv          lowest-RMSE method per species
    start_oof_predictions.parquet  out-of-fold predictions (scores the end from a predicted start)
    start_summary.md

Usage
    python 09_start_models.py
    python 09_start_models.py --species 163 217
"""

from __future__ import annotations

import argparse
import logging
import warnings

import numpy as np
import pandas as pd
from sklearn.linear_model import ElasticNetCV, Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

import phen_paths as P
import thermal_start

warnings.filterwarnings("ignore")

FEATURE_DIR = P.FEATURES
OUT_TABLES = P.TABLES
TIERS_CSV = P.TIERS_CSV

META = {"species_id", "species", "lat", "lon", "year", "start_doy", "cell"}
MIN_N = 5
KFOLD = 10
MAX_FEATURES = 20

log = logging.getLogger("start_models")


def score(y: np.ndarray, pred: np.ndarray) -> dict:
    ok = np.isfinite(pred) & np.isfinite(y)
    if ok.sum() < 5:
        return {}
    res = y[ok] - pred[ok]
    ss_res = float(np.sum(res ** 2))
    ss_tot = float(np.sum((y[ok] - y[ok].mean()) ** 2))
    return {"mae": float(np.mean(np.abs(res))),
            "rmse": float(np.sqrt(np.mean(res ** 2))),
            "r2": float(1 - ss_res / ss_tot) if ss_tot > 0 else np.nan,
            "n": int(ok.sum())}


def folds(n: int, k: int = KFOLD):
    rng = np.random.default_rng(42)
    f = rng.permutation(n) % min(k, n)
    for j in range(min(k, n)):
        te = f == j
        if te.any() and not te.all():
            yield ~te, te


# A feature is usable for a species only if it is present for nearly every
# observation. `mask_future` blanks each feature per ROW when its cut-off falls
# at or after that observation's start, so within a species the early-flowering
# years mask different columns than the late ones; requiring complete columns
# would leave almost none.
MIN_COVERAGE = 0.90


def fit_climate(g: pd.DataFrame, y: np.ndarray, k: int) -> np.ndarray:
    """Ridge on calendar-anchored features, selected inside each fold.

    Columns are kept when they cover at least MIN_COVERAGE of the species' rows;
    the few remaining gaps are filled with the training-fold median, computed
    inside the fold so nothing leaks from the held-out rows.
    """
    cols = [c for c in g.columns if c not in META]
    X = g[cols].to_numpy(float)

    coverage = np.isfinite(X).mean(axis=0)
    usable = np.nonzero(coverage >= MIN_COVERAGE)[0]
    if len(usable) < 2:
        return np.full(len(y), np.nan)
    X = X[:, usable]

    pred = np.full(len(y), np.nan)
    for tr, te in folds(len(y)):
        ytr = y[tr]
        # Impute from the TRAINING fold only.
        med = np.nanmedian(X[tr], axis=0)
        med = np.where(np.isfinite(med), med, 0.0)
        Xf = np.where(np.isfinite(X), X, med)

        scored = []
        for j in range(Xf.shape[1]):
            v = Xf[tr, j]
            if np.std(v) < 1e-9:
                continue
            r = np.corrcoef(v, ytr)[0, 1]
            if np.isfinite(r):
                scored.append((abs(r), j))
        if len(scored) < 2:
            continue
        scored.sort(reverse=True)
        keep = [j for _, j in scored[:k]]
        try:
            m = make_pipeline(StandardScaler(), Ridge(alpha=10.0))
            m.fit(Xf[np.ix_(tr, keep)], ytr)
            pred[te] = m.predict(Xf[np.ix_(te, keep)])
        except Exception:                      # noqa: BLE001
            pass
    return pred


SEASONAL = FEATURE_DIR / "start_seasonal.parquet"
SEASONAL_META = META | {"mfd"}
# Out-of-fold LSTM predictions from 08_lstm_cv.py --collect, indexed by the row
# position within each species' start_seasonal rows (the same folds as here).
LSTM_PREDS = {"lstm_mb64": P.LSTM_START / "mb64_preds.parquet"}


def fit_elasticnet(g: pd.DataFrame, y: np.ndarray) -> tuple[np.ndarray, dict]:
    """Elastic net on the seasonal features, scored the same way as the rest.

    Penalty strength and L1/L2 mix are chosen by an inner 5-fold CV inside each
    outer training fold, so the choice never sees the held-out observations.
    Features are standardised inside the fold; columns missing for more than 10%
    of the species' rows are dropped and the rest imputed with the training
    median, exactly as for `climate`.
    """
    cols = [c for c in g.columns if c not in SEASONAL_META]
    X = g[cols].to_numpy(float)
    coverage = np.isfinite(X).mean(axis=0)
    usable = np.nonzero(coverage >= MIN_COVERAGE)[0]
    pred = np.full(len(y), np.nan)
    if len(usable) < 2:
        return pred, {}
    X = X[:, usable]
    used_l1, used_alpha = [], []
    for tr, te in folds(len(y)):
        med = np.nanmedian(X[tr], axis=0)
        med = np.where(np.isfinite(med), med, 0.0)
        Xf = np.where(np.isfinite(X), X, med)
        keep = np.nonzero(np.std(Xf[tr], axis=0) > 1e-9)[0]
        # The inner CV needs at least 3 training rows; for species with only a
        # handful of records it shrinks from 5 folds to what the data allow.
        inner = min(5, int(tr.sum()))
        if len(keep) < 2 or inner < 3:
            continue
        try:
            en = ElasticNetCV(l1_ratio=[0.1, 0.5, 0.9, 0.99], n_alphas=50, cv=inner,
                              max_iter=5000, n_jobs=8)
            m = make_pipeline(StandardScaler(), en)
            m.fit(Xf[np.ix_(tr, keep)], y[tr])
            pred[te] = m.predict(Xf[np.ix_(te, keep)])
            used_l1.append(en.l1_ratio_)
            used_alpha.append(en.alpha_)
        except Exception:                      # noqa: BLE001
            pass
    info = {"n_features": int(len(usable)),
            "en_l1_ratio": float(np.median(used_l1)) if used_l1 else np.nan,
            "en_alpha": float(np.median(used_alpha)) if used_alpha else np.nan}
    return pred, info


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--species", type=int, nargs="+")
    ap.add_argument("--min-n", type=int, default=MIN_N)
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    OUT_TABLES.mkdir(parents=True, exist_ok=True)

    fp = FEATURE_DIR / "start_features.parquet"
    if not fp.exists():
        log.error("missing %s -- run 04_build_start_features.py first", fp)
        return 1
    d = pd.read_parquet(fp)
    tiers = pd.read_csv(TIERS_CSV).set_index("species_id")
    log.info("loaded %s: %s rows, %d species", fp.name, f"{len(d):,}",
             d.species_id.nunique())

    ids = sorted(set(args.species) & set(d.species_id)) if args.species \
        else sorted(d.species_id.unique())

    # Loaded once for the whole run and indexed in memory.
    tcache = thermal_start.WeatherIndex()
    seasonal = None
    if SEASONAL.exists():
        seasonal = dict(tuple(pd.read_parquet(SEASONAL).groupby("species_id")))
        log.info("seasonal features loaded for %d species", len(seasonal))
    else:
        log.warning("%s missing -- elastic_net skipped; run "
                    "06_build_seasonal_features.py", SEASONAL.name)
    lstm = {}
    for name, path in LSTM_PREDS.items():
        if path.exists():
            lstm[name] = dict(tuple(pd.read_parquet(path).groupby("species_id")))
            log.info("%s predictions loaded for %d species", name, len(lstm[name]))
        else:
            log.warning("%s missing -- %s skipped; run 08_lstm_cv.py --collect",
                        path.name, name)
    rows = []
    # Out-of-fold predictions, kept so the END models can be scored from a
    # predicted start rather than the observed one.
    oof: list[pd.DataFrame] = []

    def keep_oof(frame: pd.DataFrame, method: str, pred: np.ndarray) -> None:
        oof.append(pd.DataFrame({"species_id": frame["species_id"].to_numpy(),
                                 "lat": frame["lat"].to_numpy(),
                                 "lon": frame["lon"].to_numpy(),
                                 "year": frame["year"].to_numpy(),
                                 "method": method, "pred": pred.astype(np.float32)}))

    for i, sid in enumerate(ids, 1):
        g = d[d.species_id == sid]
        y = g["start_doy"].to_numpy(float)
        if len(y) < args.min_n or np.std(y) < 1e-9:
            continue
        tier = tiers.at[sid, "tier"] if sid in tiers.index else None
        frc_mae = (float(tiers.at[sid, "MAE_start_days"])
                   if sid in tiers.index and pd.notna(tiers.at[sid, "MAE_start_days"])
                   else np.nan)
        base = {"species_id": int(sid), "species": g["species"].iloc[0],
                "tier": tier, "n": len(y), "frc_mae": frc_mae,
                "sd_start": float(np.std(y))}

        fl = list(folds(len(y)))
        # The weather index is shared across species: far fewer cells than
        # (species, cell) pairs.
        pred, info = thermal_start.fit_predict(g, y, fl, tcache)
        keep_oof(g, "thermal", pred)
        s = score(y, pred)
        if s:
            rows.append({**base, "method": "thermal", **s,
                         "thermal_base": info.get("base"),
                         "thermal_never_reached": info.get("n_never_reached")})

        k = max(2, min(MAX_FEATURES, len(y) // 5))
        pred = fit_climate(g, y, k)
        keep_oof(g, "climate", pred)
        s = score(y, pred)
        if s:
            rows.append({**base, "method": "climate", **s, "n_features": k})

        # Scored on its own feature rows (built from the same observations).
        if seasonal is not None and sid in seasonal:
            gs = seasonal[sid]
            ys = gs["start_doy"].to_numpy(float)
            pred, info = fit_elasticnet(gs, ys)
            keep_oof(gs, "elastic_net", pred)
            s = score(ys, pred)
            if s:
                rows.append({**base, "method": "elastic_net", **s, **info})

            for name, preds in lstm.items():
                lp = preds.get(sid)
                if lp is None:
                    continue
                pred = np.full(len(ys), np.nan)
                pred[lp["pos"].to_numpy()] = lp["pred"].to_numpy()
                keep_oof(gs, name, pred)
                s = score(ys, pred)
                if s:
                    rows.append({**base, "method": name, **s,
                                 "lstm_redraws": int(lp.groupby("fold").redraws
                                                     .first().sum())})

        if i % 20 == 0 or i == len(ids):
            log.info("  [%d/%d] species scored", i, len(ids))

    if oof:
        pd.concat(oof, ignore_index=True).to_parquet(
            OUT_TABLES / "start_oof_predictions.parquet", index=False)
    r = pd.DataFrame(rows)
    if r.empty:
        log.error("nothing scored")
        return 1
    r.to_csv(OUT_TABLES / "start_model_comparison.csv", index=False)

    best = r.loc[r.groupby("species_id").rmse.idxmin()].copy()
    best["beats_frc"] = best.mae < best.frc_mae
    best["beats_mean"] = best.mae < best.sd_start
    best.to_csv(OUT_TABLES / "start_best_models.csv", index=False)

    agg = (r.groupby("method")
           .agg(species=("species_id", "size"), mae=("mae", "median"),
                rmse=("rmse", "median"), r2=("r2", "median"))
           .sort_values("mae"))
    cmp = best.dropna(subset=["frc_mae"])

    log.info("\n=== START models: %d species (>=%d obs) ===",
             best.species_id.nunique(), args.min_n)
    log.info("\n%s", agg.round(3).to_string())
    log.info("\nbest method per species: %s", best.method.value_counts().to_dict())
    log.info("by tier: %s",
             best.groupby(["tier", "method"]).size().to_dict())
    log.info("\nour best MAE  median %.2f d", best.mae.median())
    if len(cmp):
        log.info("FRC start MAE median %.2f d (%d species with a published value)",
                 cmp.frc_mae.median(), len(cmp))
        log.info("  beat FRC: %d/%d", int(cmp.beats_frc.sum()), len(cmp))
    log.info("  beat the species mean: %d/%d",
             int(best.beats_mean.sum()), len(best))

    lines = [
        "# Flowering START models -- all methods, all eligible species\n",
        f"Species with >={args.min_n} start observations: "
        f"**{best.species_id.nunique()}**\n",
        "Tier labels were assigned on PAIRED observations, which constrain the END",
        "date. Start is not so constrained -- 3.5M start records against 142k pairs",
        "-- so every method is offered to every species and the data decides.\n",
        "## Method comparison (10-fold out-of-sample)\n",
        agg.round(3).to_string(),
        "\n\n## Best method per species\n",
        best.method.value_counts().to_string(),
        "\n\n## By tier\n",
        best.groupby(["tier", "method"]).size().unstack(fill_value=0).to_string(),
        f"\n\n- our best MAE: median **{best.mae.median():.2f} d**",
        (f"- FRC start MAE: median **{cmp.frc_mae.median():.2f} d**; "
         f"we beat it on **{int(cmp.beats_frc.sum())}/{len(cmp)}** species"
         if len(cmp) else ""),
        f"- beat the species mean: **{int(best.beats_mean.sum())}/{len(best)}**",
    ]
    (OUT_TABLES / "start_summary.md").write_text("\n".join(lines))
    log.info("wrote start_model_comparison.csv, start_best_models.csv, start_summary.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
