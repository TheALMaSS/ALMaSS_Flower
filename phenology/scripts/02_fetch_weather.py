"""
Fetch hourly ERA5-Land weather for every observation site of the species in scope.

Builds the point list, then hands it to the fetcher in `almass_flower/era5_timeseries.py`.
Output is one parquet per 0.1-degree grid cell, covering that cell's whole
observation span.

Two choices keep the cost down:

1. YEAR-SCOPING. Only years that carry an observation are fetched, plus the
   preceding year -- phenology needs the autumn before bloom.

2. GRID-CELL DEDUPLICATION. ERA5-Land is 0.1 deg and CDS snaps every request to
   that grid, so two observation sites 5 km apart return identical weather.
   Snapping before requesting collapses about 17,500 observation sites to 7,754
   cells; the API charges per request.

One file per cell spans `min_year - 1 .. max_year` contiguously: a superset of the
years needed, which costs some extra years but fewer requests.

Config keys: frc_data_root, weather_era5land_hourly_dir, work_dir.

Outputs
    <weather_era5land_hourly_dir>/{glon:.1f}_{glat:.1f}.parquet   hourly, 19 variables
    <work_dir>/phenology/tables/weather_cells.csv                 the point list, with spans
    <work_dir>/phenology/tables/weather_fetch_failures.csv        only if something failed

Usage
    python 02_fetch_weather.py --plan          # build + report the point list, no fetching
    python 02_fetch_weather.py --limit 20      # fetch a small sample first
    python 02_fetch_weather.py --workers 8     # the full run (several hours)
    python 02_fetch_weather.py --verify        # check what is on disk
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import numpy as np
import pandas as pd

import phen_paths as P
from almass_flower.era5_timeseries import ALL_VARIABLES, DATASET_LAND, LAND_MIN_YEAR, fetch_points

# ---------------------------------------------------------------------------
# PATHS
# ---------------------------------------------------------------------------
GDD_START = P.GDD_START
GDD_DUR = P.GDD_DUR
TIERS_CSV = P.TIERS_CSV
STORE = P.HOURLY
OUT_TABLES = P.TABLES

GRID = 0.1                       # ERA5-Land resolution
MIN_YEAR = LAND_MIN_YEAR + 1     # 1951: need year-1 for the preceding autumn
MAX_YEAR = 2026

log = logging.getLogger("fetch_weather")


# ---------------------------------------------------------------------------
# POINT LIST
# ---------------------------------------------------------------------------
def snap(v: np.ndarray) -> np.ndarray:
    """Snap a coordinate to the ERA5-Land 0.1 deg grid."""
    return np.round(np.round(v / GRID) * GRID, 1)


def cell_id(glon: float, glat: float) -> str:
    return f"{glon:.1f}_{glat:.1f}"


def cell_path(point: dict) -> Path:
    return STORE / f"{point['id']}.parquet"


def build_cells() -> pd.DataFrame:
    """One row per 0.1-deg cell: coordinates, span, and how many sites it serves."""
    species = set(pd.read_csv(TIERS_CSV).species_id.astype(int))
    log.info("in-scope species: %d", len(species))

    frames = []
    for path, label in ((GDD_START, "start"), (GDD_DUR, "pairs")):
        df = pd.read_parquet(path, columns=["SPECIES_ID", "LAT", "LONG", "YEAR"])
        df = df[df.SPECIES_ID.isin(species)]
        log.info("  %s: %s observations", label, f"{len(df):,}")
        frames.append(df[["LAT", "LONG", "YEAR"]])

    obs = pd.concat(frames, ignore_index=True).dropna().drop_duplicates()
    obs = obs[(obs.YEAR >= MIN_YEAR) & (obs.YEAR <= MAX_YEAR)]
    n_sites = obs.groupby(["LAT", "LONG"]).ngroups
    log.info("observation (site, year) keys: %s across %s sites",
             f"{len(obs):,}", f"{n_sites:,}")

    obs["glat"] = snap(obs.LAT.to_numpy())
    obs["glon"] = snap(obs.LONG.to_numpy())

    cells = (obs.groupby(["glon", "glat"])
                .agg(year_min=("YEAR", "min"), year_max=("YEAR", "max"),
                     n_obs_years=("YEAR", "nunique"))
                .reset_index())
    # One extra year at the front: phenology needs the autumn preceding bloom.
    cells["start_year"] = (cells.year_min - 1).clip(lower=LAND_MIN_YEAR).astype(int)
    cells["end_year"] = cells.year_max.astype(int)
    cells["span"] = cells.end_year - cells.start_year + 1
    cells["id"] = [cell_id(lo, la) for lo, la in zip(cells.glon, cells.glat)]
    cells = cells.rename(columns={"glon": "lon", "glat": "lat"})

    log.info("distinct 0.1deg cells: %s  (%.0f%% of raw sites)",
             f"{len(cells):,}", 100 * len(cells) / n_sites)
    log.info("site-years to fetch: %s (median span %.0f y per cell)",
             f"{int(cells.span.sum()):,}", cells.span.median())
    return cells[["id", "lon", "lat", "start_year", "end_year",
                  "span", "n_obs_years", "year_min", "year_max"]]


# ---------------------------------------------------------------------------
# VERIFY
# ---------------------------------------------------------------------------
def verify(cells: pd.DataFrame, sample: int = 25) -> int:
    """Check coverage on disk, and read a sample for structural sanity."""
    paths = {r.id: cell_path({"id": r.id}) for r in cells.itertuples()}
    present = {k: p for k, p in paths.items() if p.exists()}
    print(f"\ncells expected : {len(paths):,}")
    print(f"cells on disk  : {len(present):,} ({100*len(present)/len(paths):.1f}%)")
    if not present:
        print("nothing to verify yet")
        return 1

    size = sum(p.stat().st_size for p in present.values())
    print(f"store size     : {size/1e9:.2f} GB")

    idx = cells.set_index("id")
    rng = np.random.default_rng(42)
    keys = list(present)
    pick = [keys[i] for i in rng.choice(len(keys), min(sample, len(keys)), replace=False)]

    short = {"t2m", "d2m", "tp", "ssrd", "sde", "stl1", "stl2",
             "swvl1", "swvl2", "u10", "v10"}
    problems = []
    for k in pick:
        df = pd.read_parquet(present[k])
        want = idx.loc[k]
        missing = short - set(df.columns)
        if missing:
            problems.append(f"{k}: missing {sorted(missing)}")
            continue
        yrs = df.valid_time.dt.year
        if yrs.min() > want.start_year or yrs.max() < want.end_year:
            problems.append(f"{k}: years {yrs.min()}-{yrs.max()} "
                            f"want {want.start_year}-{want.end_year}")
        t = df.t2m - 273.15
        if not (-60 < t.min() and t.max() < 55):
            problems.append(f"{k}: t2m out of range {t.min():.0f}..{t.max():.0f}")
        if df.valid_time.duplicated().any():
            problems.append(f"{k}: duplicate timestamps")
        if df.t2m.isna().all():
            problems.append(f"{k}: t2m all null")

    print(f"sampled {len(pick)} cells -> "
          f"{'no problems' if not problems else str(len(problems)) + ' problems'}")
    for p in problems[:10]:
        print("   ", p)
    return 0 if not problems and len(present) == len(paths) else 1


# ---------------------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--plan", action="store_true", help="build the point list only")
    ap.add_argument("--verify", action="store_true", help="check the store on disk")
    ap.add_argument("--limit", type=int, help="fetch only the first N cells")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    OUT_TABLES.mkdir(parents=True, exist_ok=True)

    cells = build_cells()
    cells.to_csv(OUT_TABLES / "weather_cells.csv", index=False)
    log.info("wrote %s", OUT_TABLES / "weather_cells.csv")

    if args.verify:
        return verify(cells)

    done = sum(1 for r in cells.itertuples() if cell_path({"id": r.id}).exists())
    est_h = (len(cells) - done) * 35 / 3600 / max(args.workers, 1)
    log.info("already on disk: %s;  est. remaining %.1f h at %d workers",
             f"{done:,}", est_h, args.workers)

    if args.plan:
        log.info("--plan: stopping before any fetch")
        return 0

    pts = cells.to_dict("records")
    if args.limit:
        pts = pts[:args.limit]
        log.info("--limit %d: fetching a sample only", args.limit)

    STORE.mkdir(parents=True, exist_ok=True)
    res = fetch_points(pts, out_dir=STORE, variables=ALL_VARIABLES,
                       dataset=DATASET_LAND, workers=args.workers,
                       overwrite=args.overwrite, path_fn=cell_path)

    log.info("done: written=%d skipped=%d failed=%d",
             res["written"], res["skipped"], len(res["failed"]))
    if res["failed"]:
        fp = OUT_TABLES / "weather_fetch_failures.csv"
        pd.DataFrame(res["failed"]).to_csv(fp, index=False)
        log.warning("failures written to %s -- rerun to retry them", fp)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
