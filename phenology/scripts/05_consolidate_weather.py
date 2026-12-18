"""Consolidate the per-cell daily weather into ONE table for the weather-driven fits.

The daily store is 7,754 parquet files of ~281 KB each. Reading them is
overhead-dominated, so any design that opens a file per cell on demand pays that
cost again and again; the thermal start sweep and the thermal end models revisit
the same cells.

This writes a single parquet holding the (cell, year) combinations needed by:

  * the start models -- every row of start_features (~181k pairs)
  * the end models and the termination check -- every site-year pair in the
    duration data, and the year after it (an end can run past 31 December)

with the three columns those fits need. It is loaded once and indexed in memory
by `thermal_start.WeatherIndex`. Cells are read in parallel.

Config keys: frc_data_root, weather_daily_dir, work_dir.

Output
    <work_dir>/phenology/features/weather_daily_consolidated.parquet

Usage
    python 05_consolidate_weather.py --workers 32
"""

from __future__ import annotations

import argparse
import logging
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

import phen_paths as P

DAILY = P.DAILY
GDD_DUR = P.GDD_DUR
OUT = P.FEATURES / "weather_daily_consolidated.parquet"
FEATS = P.FEATURES / "start_features.parquet"
TIERS_CSV = P.TIERS_CSV
GRID = 0.1

log = logging.getLogger("consolidate")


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


def _read(task: tuple[str, tuple[int, ...]]) -> pd.DataFrame | None:
    cid, years = task
    p = find_cell(cid)
    if p is None:
        return None
    d = pd.read_parquet(p, columns=["year", "doy", "tmean"])
    d = d[d.year.isin(years)]
    if d.empty:
        return None
    d = d.assign(cell=cid)
    return d


def needed_pairs() -> pd.DataFrame:
    """(cell, year) used by the start features and by the duration site-years."""
    parts = [pd.read_parquet(FEATS, columns=["cell", "year"])]

    ids = set(pd.read_csv(TIERS_CSV).species_id.astype(int))
    p = pd.read_parquet(GDD_DUR, columns=["SPECIES_ID", "LAT", "LONG", "YEAR"])
    p = p[p.SPECIES_ID.isin(ids) & (p.YEAR >= 1951) & (p.YEAR <= 2026)]
    p = p[["LAT", "LONG", "YEAR"]].drop_duplicates()
    p["cell"] = [cell_id(lo, la) for lo, la in zip(snap(p.LONG), snap(p.LAT))]
    parts.append(p.rename(columns={"YEAR": "year"})[["cell", "year"]])
    # And the FOLLOWING year: an end model walks forward from the start day, and
    # for a late start that walk can run past 31 December.
    nxt = p.rename(columns={"YEAR": "year"})[["cell", "year"]].copy()
    nxt["year"] = nxt["year"] + 1
    parts.append(nxt)

    need = pd.concat(parts, ignore_index=True)
    need["year"] = need["year"].astype(int)
    return need.drop_duplicates()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workers", type=int, default=32)
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")

    need = needed_pairs()
    want = need.groupby("cell").year.unique()
    tasks = [(cid, tuple(int(y) for y in yrs)) for cid, yrs in want.items()]
    log.info("cells needed: %d, (cell, year) pairs: %s", len(tasks), f"{len(need):,}")

    parts, missing = [], 0
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(_read, t) for t in tasks]
        for i, fut in enumerate(as_completed(futs), 1):
            d = fut.result()
            if d is None:
                missing += 1
            else:
                parts.append(d)
            if i % 1000 == 0 or i == len(futs):
                log.info("  [%d/%d] cells read", i, len(futs))

    if not parts:
        log.error("nothing read")
        return 1
    out = pd.concat(parts, ignore_index=True)
    out["cell"] = out["cell"].astype("category")
    out["year"] = out["year"].astype("int16")
    out["doy"] = out["doy"].astype("int16")
    out["tmean"] = out["tmean"].astype("float32")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    tmp = OUT.with_suffix(".tmp.parquet")
    out.to_parquet(tmp, index=False, compression="snappy")
    tmp.replace(OUT)
    log.info("wrote %s: %s rows, %.2f GB, %d cells missing",
             OUT.name, f"{len(out):,}", OUT.stat().st_size / 1e9, missing)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
