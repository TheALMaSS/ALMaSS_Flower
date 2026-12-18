"""
Build per-species feature matrices for flowering duration modelling.

Two stages, because the hourly store is 202 GB and re-reading it per species
would be hopeless:

  1. DAILY CACHE.  Each 0.1-degree weather cell is aggregated once from hourly to
     daily and written to the daily store.  About 24x smaller and reused by every
     species that touches the cell.
  2. FEATURE MATRIX.  For each species, every (site, year) pair becomes one row of
     start-anchored predictors plus the observed duration.

Two constraints shape the feature set
-------------------------------------
CIRCULARITY.  `GDD_avg_*` / `GDD_capped_*` in `flowering_duration_gdd_era5.parquet`
are accumulated over the flowering window ITSELF: `GDD_avg_base0 / DURATION` is a
near-constant ~12 C/day (r = 0.888 with duration).  They encode the target and are
never used as predictors here.  Everything below derives from position, date, and
weather anchored to the START day only.

DEPLOYMENT.  The model runs inside ALMaSS, whose only weather input is the `.pre`
file.  So features are restricted to what `.pre` carries: temperature, dewpoint
(exactly recoverable from its humidity encoding), precipitation, radiation, soil
temperature and water for layers 1-2, wind and snow.  Variables in the store but
absent from `.pre` -- skt, strd, sp, snowc, soil layers 3-4 -- are deliberately
excluded, however predictive they might look here.

The pair features feed the climate and bounded end models (10_end_models.py) and,
through `features_for_pair`, the same end models in simulation (phen_models.py).

Config keys: frc_data_root, weather_era5land_hourly_dir, weather_daily_dir, work_dir.

Outputs
    <weather_daily_dir>/{cell}.parquet                         daily cache
    <work_dir>/phenology/features/tier{N}_features.parquet     one row per (species, site, year)
    <work_dir>/phenology/tables/feature_build_summary.csv

Usage
    python 03_build_features.py --daily-only      # stage 1
    python 03_build_features.py --tier 1          # stage 2 for one tier
    python 03_build_features.py                   # both, all tiers
"""

from __future__ import annotations

import argparse
import logging
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

import phen_paths as P

GDD_DUR = P.GDD_DUR
WEATHER = P.HOURLY
DAILY = P.DAILY
TIERS_CSV = P.TIERS_CSV
FEATURE_DIR = P.FEATURES
OUT_TABLES = P.TABLES

GRID = 0.1
K = 273.15

# Windows (days) after the observed start over which weather is summarised.
POST_WINDOWS = (7, 14, 30, 60)
# Windows (days) before the start, for pre-season conditioning.
PRE_WINDOWS = (30, 90)
# GDD base temperatures to accumulate from the start day.
GDD_BASES = (0, 5, 10)

log = logging.getLogger("features")


# ---------------------------------------------------------------------------
# CELL IDS
# ---------------------------------------------------------------------------
def snap(v):
    return np.round(np.round(np.asarray(v, dtype=float) / GRID) * GRID, 1)


def cell_id(glon: float, glat: float) -> str:
    """Cell id, with negative zero normalised.

    np.round yields -0.0 for small negative longitudes, and the fetch wrote those
    files as `-0.0_*`.  Every id is normalised here so joins cannot silently miss
    the 26 cells on the meridian -- several UK Tier 1 sites sit there.
    """
    glon = 0.0 if glon == 0 else glon
    glat = 0.0 if glat == 0 else glat
    return f"{glon:.1f}_{glat:.1f}"


def find_cell_file(cid: str, root: Path) -> Path | None:
    """Locate a cell file, tolerating the -0.0 spelling on disk."""
    p = root / f"{cid}.parquet"
    if p.exists():
        return p
    for alt in (cid.replace("0.0_", "-0.0_", 1),
                cid.replace("_0.0", "_-0.0")):
        q = root / f"{alt}.parquet"
        if q.exists():
            return q
    return None


# ---------------------------------------------------------------------------
# STAGE 1 -- DAILY CACHE
# ---------------------------------------------------------------------------
def aggregate_cell(args: tuple[str, str]) -> tuple[str, str]:
    """Hourly -> daily for one cell. Runs in a worker process."""
    src_name, dst_name = args
    dst = DAILY / dst_name
    if dst.exists():
        return dst_name, "skipped"
    try:
        import pyarrow.parquet as pq
        # A few cells come back without the snow family -- CDS does not serve it
        # everywhere.  Read what is present and fill the rest with zeros rather
        # than dropping an otherwise complete cell.
        have = set(pq.ParquetFile(WEATHER / src_name).schema_arrow.names)
        want = ["valid_time", "t2m", "d2m", "tp", "ssrd", "sde",
                "stl1", "stl2", "swvl1", "swvl2", "u10", "v10"]
        h = pd.read_parquet(WEATHER / src_name,
                            columns=[c for c in want if c in have])
        for c in want:
            if c not in h.columns:
                h[c] = 0.0
        h["date"] = pd.to_datetime(h["valid_time"]).dt.floor("D")
        t = h["t2m"] - K
        td = h["d2m"] - K
        # Magnus: saturation vapour pressure, hPa.  VPD is the moisture-stress
        # term the FRC thermal-time model has no equivalent of.
        es = 6.112 * np.exp(17.62 * t / (243.12 + t))
        ea = 6.112 * np.exp(17.62 * td / (243.12 + td))
        h["vpd"] = (es - ea).clip(lower=0)
        h["tc"] = t
        h["wind"] = np.sqrt(h["u10"] ** 2 + h["v10"] ** 2)

        g = h.groupby("date")
        d = pd.DataFrame({
            "tmean": g["tc"].mean(), "tmax": g["tc"].max(), "tmin": g["tc"].min(),
            "vpd_mean": g["vpd"].mean(), "vpd_max": g["vpd"].max(),
            "precip": g["tp"].sum() * 1000.0,
            "rad": g["ssrd"].sum() / 1e6,           # MJ/m2/day
            "snow": g["sde"].mean() * 1000.0,
            "soilt1": g["stl1"].mean() - K, "soilt2": g["stl2"].mean() - K,
            "soilw1": g["swvl1"].mean(), "soilw2": g["swvl2"].mean(),
            "wind": g["wind"].mean(),
        }).reset_index()
        d["year"] = d["date"].dt.year
        d["doy"] = d["date"].dt.dayofyear
        tmp = DAILY / (dst_name + ".tmp")
        d.to_parquet(tmp, index=False, compression="snappy")
        os.replace(tmp, dst)
        return dst_name, "written"
    except Exception as exc:                       # noqa: BLE001
        return dst_name, f"FAILED {type(exc).__name__}: {exc}"


def build_daily(workers: int, limit: int | None = None) -> None:
    DAILY.mkdir(parents=True, exist_ok=True)
    files = sorted(f for f in os.listdir(WEATHER) if f.endswith(".parquet"))
    if limit:
        files = files[:limit]
    todo = [(f, f) for f in files if not (DAILY / f).exists()]
    log.info("daily cache: %d cells total, %d to build (workers=%d)",
             len(files), len(todo), workers)
    if not todo:
        return
    done = fail = 0
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futs = {pool.submit(aggregate_cell, a): a for a in todo}
        for i, fut in enumerate(as_completed(futs), 1):
            _, status = fut.result()
            if status == "written":
                done += 1
            elif status.startswith("FAILED"):
                fail += 1
                if fail <= 5:
                    log.error("%s", status)
            if i % 250 == 0 or i == len(todo):
                log.info("  [%d/%d] written=%d failed=%d", i, len(todo), done, fail)


# ---------------------------------------------------------------------------
# STAGE 2 -- FEATURES
# ---------------------------------------------------------------------------
def _win(d: pd.DataFrame, lo: int, hi: int) -> pd.DataFrame:
    return d[(d["doy"] >= lo) & (d["doy"] < hi)]


def features_for_pair(daily: pd.DataFrame, year: int, start_doy: int) -> dict:
    """Start-anchored predictors for one (site, year) pair.

    Nothing here looks at or after the observed END day -- only at the start day
    and the weather around it, which is all that is knowable at prediction time.
    """
    f: dict[str, float] = {}
    dy = daily[daily["year"] == year]
    if dy.empty:
        return f

    # Post-start windows: conditions the flowering period actually experiences.
    for w in POST_WINDOWS:
        s = _win(dy, start_doy, start_doy + w)
        if s.empty:
            continue
        f[f"tmean_{w}"] = s["tmean"].mean()
        f[f"tmax_{w}"] = s["tmax"].max()
        f[f"vpd_{w}"] = s["vpd_mean"].mean()
        f[f"vpdmax_{w}"] = s["vpd_max"].max()
        f[f"precip_{w}"] = s["precip"].sum()
        f[f"rad_{w}"] = s["rad"].mean()
        f[f"soilw1_{w}"] = s["soilw1"].mean()
        f[f"soilw2_{w}"] = s["soilw2"].mean()
        f[f"soilt2_{w}"] = s["soilt2"].mean()
        f[f"wind_{w}"] = s["wind"].mean()
        f[f"dry_{w}"] = float((s["precip"] < 1.0).mean())   # dry-day fraction

    # Thermal time accumulated from the start day, several bases.
    for base in GDD_BASES:
        s = _win(dy, start_doy, start_doy + 60)
        if not s.empty:
            f[f"gdd{base}_60"] = float((s["tmean"] - base).clip(lower=0).sum())

    # Pre-start conditioning: how the plant arrived at flowering.
    for w in PRE_WINDOWS:
        s = _win(dy, max(start_doy - w, 1), start_doy)
        if s.empty:
            continue
        f[f"pre_tmean_{w}"] = s["tmean"].mean()
        f[f"pre_precip_{w}"] = s["precip"].sum()
        f[f"pre_vpd_{w}"] = s["vpd_mean"].mean()
        f[f"pre_soilw1_{w}"] = s["soilw1"].mean()

    # Winter chill before this season (Jan 1 to start).
    s = _win(dy, 1, start_doy)
    if not s.empty:
        f["chill_days"] = float((s["tmean"] < 7).sum())
        f["gdd5_to_start"] = float((s["tmean"] - 5).clip(lower=0).sum())
    return f


def build_features(tier: str, tiers: pd.DataFrame) -> pd.DataFrame:
    ids = set(tiers.loc[tiers.tier == tier, "species_id"].astype(int))
    pairs = pd.read_parquet(
        GDD_DUR, columns=["SPECIES_ID", "SPECIES_NAME", "YEAR", "LAT", "LONG",
                          "DAY_start", "DAY_end", "DURATION", "GDD_avg_base5"])
    pairs = pairs[pairs.SPECIES_ID.isin(ids)].copy()
    # The -1 sentinel marks pairs with no usable climate.
    pairs = pairs[pairs.GDD_avg_base5 > -1]
    pairs = pairs[(pairs.YEAR >= 1951) & (pairs.YEAR <= 2026)]
    pairs = pairs.drop(columns=["GDD_avg_base5"])
    # One row per site-year: the raw join double-counts when a site-year holds
    # several start records matching the same end record.
    pairs = (pairs.groupby(["SPECIES_ID", "SPECIES_NAME", "LAT", "LONG", "YEAR"],
                           as_index=False)
                  .agg(DAY_start=("DAY_start", "median"),
                       DAY_end=("DAY_end", "median"),
                       DURATION=("DURATION", "median")))
    log.info("%s: %d species, %d site-year pairs", tier, len(ids), len(pairs))

    pairs["cell"] = [cell_id(lo, la) for lo, la
                     in zip(snap(pairs.LONG), snap(pairs.LAT))]

    rows, missing = [], set()
    cache: dict[str, pd.DataFrame | None] = {}
    for i, (cid, grp) in enumerate(pairs.groupby("cell"), 1):
        if cid not in cache:
            p = find_cell_file(cid, DAILY)
            cache[cid] = pd.read_parquet(p) if p else None
            if p is None:
                missing.add(cid)
        daily = cache[cid]
        if daily is None:
            continue
        for r in grp.itertuples():
            f = features_for_pair(daily, int(r.YEAR), int(r.DAY_start))
            if not f:
                continue
            f.update({"species_id": int(r.SPECIES_ID), "species": r.SPECIES_NAME,
                      "lat": r.LAT, "lon": r.LONG, "year": int(r.YEAR),
                      "start_doy": int(r.DAY_start), "end_doy": int(r.DAY_end),
                      "duration": float(r.DURATION), "cell": cid})
            rows.append(f)
        if i % 500 == 0:
            log.info("  [%d cells] %d rows", i, len(rows))
        # Keep memory bounded: the daily frames are a few MB each.
        if len(cache) > 400:
            cache = {cid: cache[cid]}

    if missing:
        log.warning("%s: %d cells had no daily cache (e.g. %s)",
                    tier, len(missing), sorted(missing)[:3])
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--daily-only", action="store_true")
    ap.add_argument("--skip-daily", action="store_true")
    ap.add_argument("--tier", type=int, choices=[1, 2, 3])
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--limit", type=int)
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    FEATURE_DIR.mkdir(parents=True, exist_ok=True)
    OUT_TABLES.mkdir(parents=True, exist_ok=True)

    if not args.skip_daily:
        build_daily(args.workers, args.limit)
    if args.daily_only:
        return 0

    tiers = pd.read_csv(TIERS_CSV)
    want = [f"Tier {args.tier}"] if args.tier else ["Tier 1", "Tier 2", "Tier 3"]
    summary = []
    for tier in want:
        df = build_features(tier, tiers)
        if df.empty:
            log.error("%s: no features built", tier)
            continue
        out = FEATURE_DIR / f"tier{tier[-1]}_features.parquet"
        df.to_parquet(out, index=False)
        log.info("%s -> %s  (%d rows, %d features, %d species)",
                 tier, out.name, len(df),
                 len([c for c in df.columns if c not in
                      ("species_id", "species", "lat", "lon", "year",
                       "start_doy", "end_doy", "duration", "cell")]),
                 df.species_id.nunique())
        summary.append({"tier": tier, "rows": len(df),
                        "species": df.species_id.nunique(),
                        "features": len(df.columns) - 9,
                        "median_pairs": int(df.groupby("species_id").size().median())})
    if summary:
        pd.DataFrame(summary).to_csv(
            OUT_TABLES / "feature_build_summary.csv", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
