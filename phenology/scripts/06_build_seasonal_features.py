"""
Seasonal features for the ELASTIC NET start and end models.

The feature set of the FRC project's Tier 1 / Tier 2 elastic-net models: 7 metrics
x 5 seasons = up to 35 features.

    metrics  TMAX  mean daily maximum temperature
             TMIN  mean daily minimum temperature
             NFFD  number of frost-free days (daily min >= 0 C)
             GDD   growing degree days above 10 C
             CH    chill days (daily mean < 7 C)
             SD    mean snow depth
             TP    total precipitation
    seasons  autumn_PY  Oct-Dec of the previous year
             winter_FY  Jan-Mar
             spring_FY  Apr-Jun
             summer_FY  Jul-Sep
             autumn_FY  Oct-Dec

A species' flowering-year seasons are cut at its MEAN flowering day (MFD): seasons
that begin after the MFD are dropped, and the season containing it is truncated
there. The cut is at the species' average, not at each observation's own start, so
an observation that flowered earlier than average is described partly by weather
from after it began flowering (in simulation the whole year's weather is known).

With --stage end the same features are built for the END (duration) model: on the
start-end PAIRS, cut at the species' mean flowering END day (MFE) instead of the
MFD, target = duration. That stage also writes the pair table every end method is
scored on.

Config keys: frc_data_root, weather_daily_dir, work_dir.

Outputs
    <work_dir>/phenology/features/start_seasonal.parquet   one row per (species, site, year)
    <work_dir>/phenology/features/end_pairs.parquet        --stage end: one row per site-year pair
    <work_dir>/phenology/features/end_seasonal.parquet     --stage end: end_pairs + features

Usage
    python 06_build_seasonal_features.py
    python 06_build_seasonal_features.py --species 163 --workers 32
    python 06_build_seasonal_features.py --stage end
"""

from __future__ import annotations

import argparse
import logging
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

import phen_paths as P

GDD_START = P.GDD_START
GDD_DUR = P.GDD_DUR
DAILY = P.DAILY
TIERS_CSV = P.TIERS_CSV
FEATURE_DIR = P.FEATURES

GRID = 0.1
MIN_OBS = 5         # >= 5 start records (start stage) or >= 5 pairs (end stage)
T_REF = 10.0        # GDD base
T_CHILL = 7.0       # chill threshold

# (months, start DOY used for the "season starts after MFD" rule)
FY_SEASONS = {"winter_FY": ((1, 2, 3), 1),
              "spring_FY": ((4, 5, 6), 91),
              "summer_FY": ((7, 8, 9), 182),
              "autumn_FY": ((10, 11, 12), 274)}
METRICS = ("TMAX", "TMIN", "NFFD", "GDD", "CH", "SD", "TP")

log = logging.getLogger("seasonal")


def snap(v):
    return np.round(np.round(np.asarray(v, dtype=float) / GRID) * GRID, 1)


def cell_id(glon: float, glat: float) -> str:
    glon = 0.0 if glon == 0 else glon
    glat = 0.0 if glat == 0 else glat
    return f"{glon:.1f}_{glat:.1f}"


def find_cell(cid: str) -> Path | None:
    for c in (cid, cid.replace("0.0_", "-0.0_", 1), cid.replace("_0.0", "_-0.0")):
        p = DAILY / f"{c}.parquet"
        if p.exists():
            return p
    return None


def metrics(tmax, tmin, tmean, snow, precip) -> dict:
    if len(tmean) == 0:
        return {m: np.nan for m in METRICS}
    return {"TMAX": float(np.mean(tmax)), "TMIN": float(np.mean(tmin)),
            "NFFD": float(np.sum(tmin >= 0.0)),
            "GDD": float(np.clip(tmean - T_REF, 0, None).sum()),
            "CH": float(np.sum(tmean < T_CHILL)),
            "SD": float(np.mean(snow)), "TP": float(np.sum(precip))}


def _cell_seasonal(task: tuple[str, list[tuple[int, int]]]) -> list[dict]:
    """Seasonal features for every needed (year, MFD) of one cell."""
    cid, needs = task
    p = find_cell(cid)
    if p is None:
        return []
    d = pd.read_parquet(p, columns=["date", "year", "doy", "tmax", "tmin",
                                    "tmean", "snow", "precip"])
    d["month"] = pd.to_datetime(d["date"]).dt.month
    by_year = {int(y): g for y, g in d.groupby("year")}

    out = []
    for year, mfd in needs:
        cur = by_year.get(year)
        if cur is None:
            continue
        row = {"cell": cid, "year": year, "mfd": mfd}

        prev = by_year.get(year - 1)
        if prev is not None:
            s = prev[prev["month"] >= 10]
            f = metrics(s.tmax.to_numpy(), s.tmin.to_numpy(), s.tmean.to_numpy(),
                        s.snow.to_numpy(), s.precip.to_numpy())
        else:
            f = {m: np.nan for m in METRICS}
        row.update({f"{m}_autumn_PY": v for m, v in f.items()})

        for season, (months, start_doy) in FY_SEASONS.items():
            if start_doy > mfd:
                continue                     # season begins after the species' MFD
            s = cur[cur["month"].isin(months) & (cur["doy"] < mfd)]
            f = metrics(s.tmax.to_numpy(), s.tmin.to_numpy(), s.tmean.to_numpy(),
                        s.snow.to_numpy(), s.precip.to_numpy())
            row.update({f"{m}_{season}": v for m, v in f.items()})
        out.append(row)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--min-obs", type=int, default=MIN_OBS)
    ap.add_argument("--species", type=int, nargs="+")
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--stage", choices=("start", "end"), default="start")
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    FEATURE_DIR.mkdir(parents=True, exist_ok=True)

    tiers = pd.read_csv(TIERS_CSV)
    count = "n_start" if args.stage == "start" else "n_pairs"
    keep = set(tiers.loc[tiers[count] >= args.min_obs, "species_id"].astype(int))
    if args.species:
        keep &= set(args.species)

    if args.stage == "start":
        obs = pd.read_parquet(GDD_START, columns=["SPECIES_ID", "SPECIES_NAME",
                                                  "LAT", "LONG", "YEAR", "DAY"])
        obs = obs[obs.SPECIES_ID.isin(keep)]
        obs = obs[(obs.YEAR >= 1951) & (obs.YEAR <= 2026)]
        obs = obs[(obs.DAY >= 1) & (obs.DAY <= 366)]
        obs = (obs.groupby(["SPECIES_ID", "SPECIES_NAME", "LAT", "LONG", "YEAR"],
                           as_index=False).DAY.median())
    else:
        # Pairs as in 03_build_features.py: drop the -1 no-climate sentinel, keep
        # one row per site-year. DAY holds the END day, the season cut-off.
        obs = pd.read_parquet(GDD_DUR, columns=["SPECIES_ID", "SPECIES_NAME", "LAT",
                                                "LONG", "YEAR", "DAY_start", "DAY_end",
                                                "DURATION", "GDD_avg_base5"])
        obs = obs[obs.SPECIES_ID.isin(keep) & (obs.GDD_avg_base5 > -1)]
        obs = obs[(obs.YEAR >= 1951) & (obs.YEAR <= 2026)]
        obs = (obs.groupby(["SPECIES_ID", "SPECIES_NAME", "LAT", "LONG", "YEAR"],
                           as_index=False)
                  .agg(DAY_start=("DAY_start", "median"), DAY=("DAY_end", "median"),
                       DURATION=("DURATION", "median")))
    # Mean flowering day (start) or mean end day (end) per species: the season
    # cut-off. Called `mfd` in both stages.
    obs["mfd"] = obs.groupby("SPECIES_ID").DAY.transform("mean").round().astype(int)
    obs["cell"] = [cell_id(lo, la) for lo, la in zip(snap(obs.LONG), snap(obs.LAT))]
    obs["YEAR"] = obs["YEAR"].astype(int)
    log.info("species: %d, observations: %s", obs.SPECIES_ID.nunique(), f"{len(obs):,}")

    need = obs[["cell", "YEAR", "mfd"]].drop_duplicates()
    tasks = [(cid, list(zip(g.YEAR.astype(int), g.mfd.astype(int))))
             for cid, g in need.groupby("cell")]
    log.info("distinct (cell, year, MFD): %s over %d cells",
             f"{len(need):,}", len(tasks))

    feats: list[dict] = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(_cell_seasonal, t) for t in tasks]
        for i, fut in enumerate(as_completed(futs), 1):
            feats.extend(fut.result())
            if i % 1000 == 0 or i == len(futs):
                log.info("  [%d/%d cells]", i, len(futs))
    f = pd.DataFrame(feats)
    if f.empty:
        log.error("no features built")
        return 1

    if args.stage == "start":
        rows = obs.rename(columns={"SPECIES_ID": "species_id", "SPECIES_NAME": "species",
                                   "LAT": "lat", "LONG": "lon", "YEAR": "year",
                                   "DAY": "start_doy"})
        rows["species_id"] = rows["species_id"].astype(int)
        d = rows.merge(f, on=["cell", "year", "mfd"], how="inner")
        out = FEATURE_DIR / "start_seasonal.parquet"
    else:
        rows = obs.rename(columns={"SPECIES_ID": "species_id", "SPECIES_NAME": "species",
                                   "LAT": "lat", "LONG": "lon", "YEAR": "year",
                                   "DAY_start": "start_doy", "DAY": "end_doy",
                                   "DURATION": "duration", "mfd": "mfe"})
        rows["species_id"] = rows["species_id"].astype(int)
        # The pair table: every end method is scored on exactly these
        # rows in this order, so all of them share the same folds.
        rows.to_parquet(FEATURE_DIR / "end_pairs.parquet", index=False)
        log.info("wrote end_pairs.parquet: %s pairs, %d species", f"{len(rows):,}",
                 rows.species_id.nunique())
        # LEFT join keeps that row set and order; rows without weather stay NaN.
        d = rows.merge(f.rename(columns={"mfd": "mfe"}), on=["cell", "year", "mfe"],
                       how="left")
        out = FEATURE_DIR / "end_seasonal.parquet"
    d.to_parquet(out, index=False)
    nfeat = len([c for c in d.columns if "_" in c and c.split("_")[0] in METRICS])
    log.info("wrote %s: %s rows, %d features, %d species",
             out.name, f"{len(d):,}", nfeat, d.species_id.nunique())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
