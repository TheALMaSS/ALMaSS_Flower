"""
Calendar-anchored features for modelling flowering START.

Separate from 03_build_features.py because that script's features are windowed on
each observation's OWN start day -- `pre_tmean_30`, `gdd5_to_start`, `tmean_7` and
the rest are all defined relative to the answer. They are correct for a duration
model, which legitimately knows the start, and useless for predicting the start
itself: a model given `gdd5_to_start` has been handed the target.

Every feature here is anchored to the CALENDAR, so it is knowable before flowering
begins:

    gdd{base}_to_doy{d}   thermal time accumulated from Jan 1 to a fixed date
    chill_*               winter chill, the dormancy-release driver
    tmean_janfeb etc.     fixed-window seasonal means
    prev_autumn_*         conditions in the preceding autumn

Cut-off dates stop at DOY 152 (1 June). A species flowering on DOY 100 must not be
given April-May weather, so at scoring time each feature is masked out for any
observation whose start precedes that feature's cut-off -- see `mask_future`.

Config keys: frc_data_root, weather_daily_dir, work_dir.

Outputs
    <work_dir>/phenology/features/start_features.parquet    one row per (species, site, year)

Usage
    python 04_build_start_features.py                  # all species with >= 5 start records
    python 04_build_start_features.py --species 163
    python 04_build_start_features.py --workers 32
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
DAILY = P.DAILY
TIERS_CSV = P.TIERS_CSV
FEATURE_DIR = P.FEATURES

GRID = 0.1
MIN_OBS = 5           # start models are fitted for every species with >= 5 start records
# Every observation is used. The features depend only on (cell, year), so they are
# computed once for each of the ~181k distinct pairs and joined back.
WORKERS = 32

# Fixed cut-off dates (DOY) at which thermal time is measured.
CUTOFFS = (32, 60, 91, 121, 152)          # 1 Feb, 1 Mar, 1 Apr, 1 May, 1 Jun
GDD_BASES = (0, 5)
CHILL_MAX = 60                            # chill accumulates to 1 March

log = logging.getLogger("start_features")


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


def features_for(daily: pd.DataFrame, year: int) -> dict:
    """Calendar-anchored predictors for one (site, year). No start date used."""
    f: dict[str, float] = {}
    cur = daily[daily["year"] == year]
    if cur.empty:
        return f
    cur = cur.sort_values("doy")
    doy = cur["doy"].to_numpy()
    tmean = cur["tmean"].to_numpy(dtype=float)

    for base in GDD_BASES:
        acc = np.cumsum(np.clip(tmean - base, 0.0, None))
        for c in CUTOFFS:
            i = np.searchsorted(doy, c)
            f[f"gdd{base}_to{c}"] = float(acc[min(i, len(acc) - 1)])

    # Winter chill to 1 March: the dormancy-release side of the story.
    w = cur[cur["doy"] <= CHILL_MAX]
    if len(w):
        t = w["tmean"].to_numpy(dtype=float)
        f["chill_days_to60"] = float((t < 7).sum())
        f["chill_hours_proxy"] = float(np.clip(7 - t, 0, None).sum())
        f["tmean_janfeb"] = float(t.mean())
        f["tmin_janfeb"] = float(w["tmin"].min())

    for lo, hi, name in ((60, 91, "mar"), (91, 121, "apr"), (121, 152, "may")):
        s = cur[(cur["doy"] >= lo) & (cur["doy"] < hi)]
        if len(s):
            f[f"tmean_{name}"] = float(s["tmean"].mean())
            f[f"rad_{name}"] = float(s["rad"].mean())
            f[f"precip_{name}"] = float(s["precip"].sum())
            f[f"soilt2_{name}"] = float(s["soilt2"].mean())

    # Preceding autumn conditions the plant went into dormancy with.
    prev = daily[(daily["year"] == year - 1) & (daily["doy"] >= 274)]
    if len(prev):
        f["prev_autumn_tmean"] = float(prev["tmean"].mean())
        f["prev_autumn_precip"] = float(prev["precip"].sum())
        f["prev_autumn_soilw1"] = float(prev["soilw1"].mean())
    return f


def _cell_features(task: tuple[str, tuple[int, ...]]) -> list[dict]:
    """Features for every needed year of one cell. Runs in a worker process.

    Features depend only on the cell's weather and the year, never on the species
    or the observation, so each (cell, year) is computed exactly once.
    """
    cid, years = task
    p = find_cell(cid)
    if p is None:
        return []
    daily = pd.read_parquet(p, columns=["year", "doy", "tmean", "tmin", "rad",
                                        "precip", "soilt2", "soilw1"])
    out = []
    for y in years:
        f = features_for(daily, int(y))
        if f:
            f["cell"] = cid
            f["year"] = int(y)
            out.append(f)
    return out


def mask_future(df: pd.DataFrame) -> pd.DataFrame:
    """Blank any feature whose cut-off falls on or after the observed start.

    Without this a species flowering on DOY 100 would be handed May weather --
    information that does not exist at prediction time. Masking rather than
    dropping keeps the column available to later-flowering species.
    """
    out = df.copy()
    start = out["start_doy"].to_numpy()
    for col in out.columns:
        cut = None
        if "_to" in col and col.startswith("gdd"):
            cut = int(col.split("_to")[1])
        elif col.endswith("_mar"):
            cut = 91
        elif col.endswith("_apr"):
            cut = 121
        elif col.endswith("_may"):
            cut = 152
        elif col.endswith("_to60") or col in ("tmean_janfeb", "tmin_janfeb",
                                              "chill_hours_proxy"):
            cut = 60
        if cut is None:
            continue
        out.loc[start < cut, col] = np.nan
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--min-obs", type=int, default=MIN_OBS)
    ap.add_argument("--species", type=int, nargs="+")
    ap.add_argument("--workers", type=int, default=WORKERS)
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    FEATURE_DIR.mkdir(parents=True, exist_ok=True)

    tiers = pd.read_csv(TIERS_CSV)
    keep = set(tiers.loc[tiers.n_start >= args.min_obs, "species_id"].astype(int))
    if args.species:
        keep &= set(args.species)
    log.info("species with >=%d start observations: %d", args.min_obs, len(keep))

    obs = pd.read_parquet(GDD_START, columns=["SPECIES_ID", "SPECIES_NAME",
                                              "LAT", "LONG", "YEAR", "DAY"])
    obs = obs[obs.SPECIES_ID.isin(keep)]
    obs = obs[(obs.YEAR >= 1951) & (obs.YEAR <= 2026)]
    obs = obs[(obs.DAY >= 1) & (obs.DAY <= 366)]
    # One observation per site-year, as elsewhere in the pipeline.
    obs = (obs.groupby(["SPECIES_ID", "SPECIES_NAME", "LAT", "LONG", "YEAR"],
                       as_index=False).DAY.median())
    log.info("start observations after dedup: %s", f"{len(obs):,}")

    obs["cell"] = [cell_id(lo, la) for lo, la in zip(snap(obs.LONG), snap(obs.LAT))]

    # Compute features once per (cell, year), in parallel across cells.
    want = obs.groupby("cell").YEAR.unique()
    tasks = [(cid, tuple(int(y) for y in yrs)) for cid, yrs in want.items()]
    log.info("distinct cells: %d, distinct (cell, year): %s",
             len(tasks), f"{sum(len(t[1]) for t in tasks):,}")

    feats: list[dict] = []
    missing = 0
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(_cell_features, t) for t in tasks]
        for i, fut in enumerate(as_completed(futs), 1):
            r = fut.result()
            if not r:
                missing += 1
            feats.extend(r)
            if i % 1000 == 0 or i == len(futs):
                log.info("  [%d/%d cells] %s (cell, year) feature rows",
                         i, len(futs), f"{len(feats):,}")
    if missing:
        log.warning("%d cells had no daily weather", missing)
    fcy = pd.DataFrame(feats)
    if fcy.empty:
        log.error("no features built")
        return 1

    # Join back onto every observation.
    rows = obs.rename(columns={"SPECIES_ID": "species_id", "SPECIES_NAME": "species",
                               "LAT": "lat", "LONG": "lon", "YEAR": "year",
                               "DAY": "start_doy"})
    rows["species_id"] = rows["species_id"].astype(int)
    rows["year"] = rows["year"].astype(int)
    rows["start_doy"] = rows["start_doy"].astype(float)
    d = rows.merge(fcy, on=["cell", "year"], how="inner")
    log.info("joined: %s observation rows with features (of %s)",
             f"{len(d):,}", f"{len(rows):,}")

    d = mask_future(d)

    out = FEATURE_DIR / "start_features.parquet"
    d.to_parquet(out, index=False)
    nfeat = len([c for c in d.columns if c not in
                 ("species_id", "species", "lat", "lon", "year", "start_doy", "cell")])
    log.info("wrote %s: %s rows, %d features, %d species",
             out.name, f"{len(d):,}", nfeat, d.species_id.nunique())
    log.info("start_doy: median %.0f, range %.0f-%.0f",
             d.start_doy.median(), d.start_doy.min(), d.start_doy.max())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
