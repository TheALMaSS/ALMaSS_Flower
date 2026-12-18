"""
End model for the species too sparse to cross-validate (< 5 start-end pairs).

FRC's model for these 121 species is an unfitted thermal-time threshold at Tbase
10 C. On Danish weather it ends after 31 December, or never, in a large share of
years for about half of them -- a plant left blooming through winter. Two species
(Dactylis glomerata, Malus pumila) have no FRC end model at all.

All of them use thermal_floor in its reduced form (`thermal_end.fit_fixed`): Tbase
10 C as FRC, Dmax = 1.5 x the species' own median observed duration, k fitted from
its own pairs. It always ends within Dmax days. Its accuracy cannot be validated --
with one pair, k reproduces that pair exactly.

Both the fallback and FRC's published end model (started on FRC's own SGDD) are run
on Danish weather (an ALMaSS .pre file), counting the share of years that end after
31 December, for every species.

Config keys: frc_data_root, era5_pre_dir (or --pre), work_dir.

Outputs (in <work_dir>/phenology/tables/)
    end_fallback_params.csv     fitted parameters, 121 species
    frc_dk_termination.csv      FRC's end model on Danish weather, 247 species

Usage
    python 11_end_fallback.py [--pre <ALMaSS weather file>]
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import numpy as np
import pandas as pd

import phen_paths as P
import thermal_end as te
import thermal_start
from almass_flower import config

OUT_TABLES = P.TABLES
TIERS_CSV = P.TIERS_CSV
FRC_INPUT = P.FRC_INPUT
GDD_DUR = P.GDD_DUR
DK_PRE = config.path("era5_pre_dir") / "DK_ID300_era5.pre"     # Danish reference landscape
TBASE_DEFAULT = 10.0
MIN_PAIRS = 5
GRID = 0.1

log = logging.getLogger("end_fallback")


def cell_id(glon: float, glat: float) -> str:
    glon = 0.0 if glon == 0 else glon
    glat = 0.0 if glat == 0 else glat
    return f"{glon:.1f}_{glat:.1f}"


def dk_daily(pre: Path) -> np.ndarray:
    """ALMaSS weather: daily mean of the hourly .pre, 365-day years (Feb 29 dropped)."""
    p = pd.read_csv(pre, sep="\t", skiprows=2)
    p = p[~((p.month == 2) & (p.day == 29))]
    t = p.groupby(["year", "month", "day"], sort=True).mean_temp.mean().to_numpy()
    return t[: (len(t) // 365) * 365]


def frc_start(dk: np.ndarray, year: int, tbase: float, sgdd: float) -> int:
    """FRC's start: first day cumulative GDD from 1 January reaches SGDD (0-based)."""
    G = np.cumsum(np.clip(dk[year * 365:(year + 1) * 365] - tbase, 0.0, None))
    return int(min(np.searchsorted(G, sgdd), 364))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pre", type=Path, default=DK_PRE, help="ALMaSS weather file (.pre)")
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    tiers = pd.read_csv(TIERS_CSV).set_index("species_id")
    frc = pd.read_csv(FRC_INPUT).set_index("PlantNo")
    dk = dk_daily(a.pre)
    years = len(dk) // 365 - 1          # the last year has no following year to run into
    log.info("DK weather: %d years usable", years)

    # --- FRC's end model on DK weather, every species --------------------------------
    rows = []
    for sid in tiers.index:
        if sid not in frc.index or pd.isna(frc.at[sid, "SGDD"]) or pd.isna(frc.at[sid, "EGDD_duration"]):
            rows.append({"species_id": sid, "frc_dk_past_dec31": np.nan})
            continue
        r = frc.loc[sid]
        fail = 0
        for y in range(years):
            s = frc_start(dk, y, r.Tbase_start, r.SGDD)
            d = te.walk_series(dk, y * 365 + s, r.Tbase_end, 0.0, 1.0 / r.EGDD_duration,
                               r.Tupper_end)
            fail += int(not np.isfinite(d) or s + d > 365)
        rows.append({"species_id": sid, "frc_dk_past_dec31": fail / years})
    fd = pd.DataFrame(rows)
    fd.to_csv(OUT_TABLES / "frc_dk_termination.csv", index=False)
    log.info("FRC on DK weather: %d/%d species end after 31 Dec in >=1 year",
             int((fd.frc_dk_past_dec31 > 0).sum()), int(fd.frc_dk_past_dec31.notna().sum()))

    # --- thermal_floor fallback for the sparse species --------------------------------
    sparse = tiers.index[tiers.n_pairs < MIN_PAIRS]
    raw = pd.read_parquet(GDD_DUR, columns=["SPECIES_ID", "LAT", "LONG", "YEAR", "DAY_start",
                                            "DURATION", "GDD_avg_base5"])
    # FRC's -1 sentinel marks pairs where THEIR climate was missing; ours may cover
    # them, and for species this sparse every pair counts (Dactylis glomerata's only
    # pair is one). fit_fixed copes with pairs our weather cannot cover either.
    raw = raw[raw.SPECIES_ID.isin(sparse) & raw.YEAR.between(1951, 2026)]
    pairs = (raw.groupby(["SPECIES_ID", "LAT", "LONG", "YEAR"], as_index=False)
                .agg(start_doy=("DAY_start", "median"), duration=("DURATION", "median")))
    snap = lambda v: np.round(np.round(np.asarray(v, float) / GRID) * GRID, 1)  # noqa: E731
    pairs["cell"] = [cell_id(a, b) for a, b in zip(snap(pairs.LONG), snap(pairs.LAT))]
    pairs = pairs.rename(columns={"YEAR": "year"})

    weather = thermal_start.WeatherIndex()
    out = []
    for sid in sparse:
        g = pairs[pairs.SPECIES_ID == sid]
        rec = {"species_id": int(sid), "species": tiers.at[sid, "species"],
               "n_pairs": len(g), "median_duration": float(g.duration.median()) if len(g) else np.nan}
        tb = (float(frc.at[sid, "Tbase_end"]) if sid in frc.index
              and pd.notna(frc.at[sid, "Tbase_end"]) else TBASE_DEFAULT)
        p = te.fit_fixed(g, g.duration.to_numpy(float), weather, tb) if len(g) else None
        if p is None:
            out.append({**rec, "fitted": False})
            continue
        rec.update(p)
        pred = te.walk(te.cum_gdd(te.temp_matrix(g, weather), tb), p["r0"], p["k"])
        fin = np.isfinite(pred)
        rec["insample_mae"] = (float(np.mean(np.abs(pred[fin] - g.duration.to_numpy()[fin])))
                               if fin.any() else np.nan)
        # Danish weather, starting on FRC's predicted start where it has one.
        if sid in frc.index and pd.notna(frc.at[sid, "SGDD"]):
            fail, durs = 0, []
            for y in range(years):
                s = frc_start(dk, y, frc.at[sid, "Tbase_start"], frc.at[sid, "SGDD"])
                d = te.walk_series(dk, y * 365 + s, tb, p["r0"], p["k"])
                durs.append(d)
                fail += int(s + d > 365)
            rec["dk_past_dec31"] = fail / years
            rec["dk_median_duration"] = float(np.median(durs))
        rec["fitted"] = True
        out.append(rec)
    o = pd.DataFrame(out)
    o.to_csv(OUT_TABLES / "end_fallback_params.csv", index=False)
    log.info("fallback thermal_floor fitted for %d/%d sparse species; k=0 (no warmth "
             "term) for %d; DK: %d species ever end after 31 Dec",
             int(o.fitted.sum()), len(o), int((o.k == 0).sum()),
             int((o.dk_past_dec31 > 0).sum()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
