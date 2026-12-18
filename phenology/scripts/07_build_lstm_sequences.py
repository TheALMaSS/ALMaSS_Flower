"""
Daily weather SEQUENCES for the LSTM start and end models.

The input of the FRC project's Tier 1 LSTM: 21 daily features aggregated from
HOURLY ERA5-Land, over a window that opens on 2 October of the previous year (UTC).
The model keeps the first 90 + MFD days -- i.e. up to roughly the species' mean
flowering day -- and that truncation is applied at training time (08_lstm_cv.py),
because the MFD differs by species while the sequence itself depends only on
(cell, year).

    daily_TMAX, daily_TMEAN, daily_TMIN      hourly t2m max / mean / min, C
    daily_light_hours                        hours with radiation >= 1 W/m2
    daily_humidity                           mean of 100 - 5 (T - Td)
    daily_snowdepth                          mean snow depth, mm
    T_h_*   hours in 8 temperature bands     <0, 0-5, ..., 25-30, >=30 C
    R_h_*   hours in 7 radiation bands       <=50, 50-150, ..., 700-900, >900 W/m2

Radiation is `ssrd / 3600`: the hourly store holds de-accumulated hourly J/m2.

Each (cell, year) is built once -- 181k of them behind 3.3M observations -- and
written to one float32 array so the trainer can memory-map it.

With --stage end it builds the input of the END model instead: the 90 days FROM
each pair's start day, one window per distinct (cell, year, start day).

`daily_series` is also used by phen_models.Wx to build the same series from an
ALMaSS weather file.

Config keys: weather_era5land_hourly_dir, work_dir.

Outputs (in <work_dir>/phenology/features/)
    lstm_seq.npy                  (n_pairs, SEQ_DAYS, 21) float32, NaN-padded
    lstm_seq_index.parquet        cell, year -> row of lstm_seq.npy
    lstm_end_seq.npy              --stage end: (n, 90, 21)
    lstm_end_seq_index.parquet    cell, year, start_doy -> row

Usage
    python 07_build_lstm_sequences.py --workers 32
    python 07_build_lstm_sequences.py --stage end --workers 32
"""

from __future__ import annotations

import argparse
import logging
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

import phen_paths as P

HOURLY = P.HOURLY
FEATURE_DIR = P.FEATURES
SEASONAL = FEATURE_DIR / "start_seasonal.parquet"
OUT_SEQ = FEATURE_DIR / "lstm_seq.npy"
OUT_IDX = FEATURE_DIR / "lstm_seq_index.parquet"
END_PAIRS = FEATURE_DIR / "end_pairs.parquet"
OUT_END_SEQ = FEATURE_DIR / "lstm_end_seq.npy"
OUT_END_IDX = FEATURE_DIR / "lstm_end_seq_index.parquet"
END_DAYS = 90

K = 273.15
LIGHT_THRESHOLD = 1.0
# 90 + the largest MFD among the modelled species (223) is 313; keep a margin.
SEQ_DAYS = 320

FEATURES = ["daily_TMAX", "daily_TMEAN", "daily_TMIN", "daily_light_hours",
            "daily_humidity", "daily_snowdepth",
            "T_h_below_0", "T_h_0-5", "T_h_5-10", "T_h_10-15", "T_h_15-20",
            "T_h_20-25", "T_h_25-30", "T_h_30-plus",
            "R_h_0-50", "R_h_50-150", "R_h_150-300", "R_h_300-500",
            "R_h_500-700", "R_h_700-900", "R_h_900-plus"]
T_EDGES = (0, 5, 10, 15, 20, 25, 30)
R_EDGES = (50, 150, 300, 500, 700, 900)

log = logging.getLogger("lstm_seq")


def find_cell(cid: str) -> Path | None:
    for c in (cid, cid.replace("0.0_", "-0.0_", 1), cid.replace("_0.0", "_-0.0")):
        p = HOURLY / f"{c}.parquet"
        if p.exists():
            return p
    return None


def daily_series(h: pd.DataFrame) -> pd.DataFrame:
    """The 21 daily features from hourly rows, grouped by UTC date."""
    t = h["t2m"].to_numpy() - K
    td = h["d2m"].to_numpy() - K
    rad = h["ssrd"].to_numpy() / 3600.0
    f = pd.DataFrame({"date": h["valid_time"].dt.floor("D").to_numpy(),
                      "tmax": t, "tmean": t, "tmin": t,
                      "light": (rad >= LIGHT_THRESHOLD).astype(float),
                      "hum": 100 - 5 * (t - td),
                      "snow": h["sde"].to_numpy() * 1000})
    # Right-open temperature bands: <0, [0,5), ..., [25,30), >=30.
    tb = np.digitize(t, T_EDGES)
    for j in range(8):
        f[f"T{j}"] = (tb == j).astype(float)
    # Right-closed radiation bands: <=50, (50,150], ..., (700,900], >900.
    rb = np.digitize(rad, R_EDGES, right=True)
    for j in range(7):
        f[f"R{j}"] = (rb == j).astype(float)
    nan = ~np.isfinite(t)
    f.loc[nan, f.columns[1:]] = np.nan          # missing hours count as missing

    agg = {"tmax": "max", "tmean": "mean", "tmin": "min", "light": "sum",
           "hum": "mean", "snow": "mean"}
    agg |= {f"T{j}": "sum" for j in range(8)} | {f"R{j}": "sum" for j in range(7)}
    d = f.groupby("date").agg(agg)
    d.loc[f.groupby("date")["tmean"].count() == 0] = np.nan
    return d


def _cell_sequences(task: tuple[str, tuple[int, ...]]):
    cid, years = task
    p = find_cell(cid)
    if p is None:
        return cid, [], None
    # One cell (13.3_47.4) comes back without the snow family -- CDS does not serve
    # it everywhere. Fill with zero, as 03_build_features.py does for the daily store.
    import pyarrow.parquet as pq
    have = set(pq.read_schema(p).names)
    want = ["valid_time", "t2m", "d2m", "ssrd", "sde"]
    h = pd.read_parquet(p, columns=[c for c in want if c in have])
    for c in want:
        if c not in h.columns:
            h[c] = 0.0
    lo = pd.Timestamp(min(years) - 1, 10, 2)
    hi = pd.Timestamp(max(years), 12, 31) + pd.Timedelta(days=1)
    h = h[(h.valid_time >= lo) & (h.valid_time < hi)]
    if h.empty:
        return cid, [], None
    d = daily_series(h)

    out_years, out = [], []
    for y in years:
        start = pd.Timestamp(y - 1, 10, 2)
        days = pd.date_range(start, periods=SEQ_DAYS, freq="D")
        w = d.reindex(days).to_numpy(np.float32)
        # The previous autumn must be present.
        if not np.isfinite(w[:90]).all():
            continue
        out_years.append(int(y))
        out.append(w)
    return cid, out_years, (np.stack(out) if out else None)


def _cell_end_windows(task: tuple[str, tuple[tuple[int, int], ...]]):
    """90-day windows from each (year, start day) of one cell."""
    cid, needs = task
    p = find_cell(cid)
    if p is None:
        return cid, [], None
    import pyarrow.parquet as pq
    have = set(pq.read_schema(p).names)
    want = ["valid_time", "t2m", "d2m", "ssrd", "sde"]
    h = pd.read_parquet(p, columns=[c for c in want if c in have])
    for c in want:
        if c not in h.columns:
            h[c] = 0.0
    years = [y for y, _ in needs]
    lo = pd.Timestamp(min(years), 1, 1)
    hi = pd.Timestamp(max(years) + 1, 12, 31) + pd.Timedelta(days=1)
    h = h[(h.valid_time >= lo) & (h.valid_time < hi)]
    if h.empty:
        return cid, [], None
    d = daily_series(h)
    keys, out = [], []
    for y, sd in needs:
        start = pd.Timestamp(y, 1, 1) + pd.Timedelta(days=sd - 1)
        w = d.reindex(pd.date_range(start, periods=END_DAYS, freq="D")).to_numpy(np.float32)
        if not np.isfinite(w).all():
            continue
        keys.append((int(y), int(sd)))
        out.append(w)
    return cid, keys, (np.stack(out) if out else None)


def main_end(workers: int) -> int:
    pairs = pd.read_parquet(END_PAIRS, columns=["cell", "year", "start_doy"])
    pairs["year"] = pairs["year"].astype(int)
    pairs["start_doy"] = np.rint(pairs["start_doy"]).astype(int)
    need = pairs.drop_duplicates()
    tasks = [(cid, tuple(zip(g.year, g.start_doy))) for cid, g in need.groupby("cell")]
    log.info("end windows: %s distinct (cell, year, start) over %d cells, %d days x %d",
             f"{len(need):,}", len(tasks), END_DAYS, len(FEATURES))
    tmp = OUT_END_SEQ.with_suffix(".tmp.npy")
    seq = np.lib.format.open_memmap(tmp, mode="w+", dtype=np.float32,
                                    shape=(len(need), END_DAYS, len(FEATURES)))
    index, row = [], 0
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futs = [pool.submit(_cell_end_windows, t) for t in tasks]
        for i, fut in enumerate(as_completed(futs), 1):
            cid, keys, arr = fut.result()
            if arr is not None:
                seq[row:row + len(keys)] = arr
                index.extend((cid, y, sd, row + k) for k, (y, sd) in enumerate(keys))
                row += len(keys)
            if i % 500 == 0 or i == len(futs):
                log.info("  [%d/%d cells] %s windows", i, len(futs), f"{row:,}")
    seq.flush()
    del seq
    full = np.load(tmp, mmap_mode="r")
    out = np.lib.format.open_memmap(OUT_END_SEQ, mode="w+", dtype=np.float32,
                                    shape=(row,) + full.shape[1:])
    for a in range(0, row, 20000):
        out[a:a + 20000] = full[a:min(a + 20000, row)]
    out.flush()
    del out, full
    tmp.unlink()
    pd.DataFrame(index, columns=["cell", "year", "start_doy", "row"]).to_parquet(
        OUT_END_IDX, index=False)
    log.info("wrote %s: %s windows (%d incomplete dropped), %.2f GB", OUT_END_SEQ.name,
             f"{row:,}", len(need) - row, OUT_END_SEQ.stat().st_size / 1e9)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--stage", choices=("start", "end"), default="start")
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    if args.stage == "end":
        return main_end(args.workers)

    need = pd.read_parquet(SEASONAL, columns=["cell", "year"]).drop_duplicates()
    need["year"] = need["year"].astype(int)
    tasks = [(cid, tuple(sorted(g.year.unique())))
             for cid, g in need.groupby("cell")]
    n_pairs = len(need)
    log.info("cells: %d, (cell, year) pairs: %s, sequence length %d days x %d",
             len(tasks), f"{n_pairs:,}", SEQ_DAYS, len(FEATURES))

    tmp = OUT_SEQ.with_suffix(".tmp.npy")
    seq = np.lib.format.open_memmap(tmp, mode="w+", dtype=np.float32,
                                    shape=(n_pairs, SEQ_DAYS, len(FEATURES)))
    index, row, missing = [], 0, 0
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(_cell_sequences, t) for t in tasks]
        for i, fut in enumerate(as_completed(futs), 1):
            cid, yrs, arr = fut.result()
            if arr is None:
                missing += 1
            else:
                seq[row:row + len(yrs)] = arr
                index.extend((cid, y, row + k) for k, y in enumerate(yrs))
                row += len(yrs)
            if i % 500 == 0 or i == len(futs):
                log.info("  [%d/%d cells] %s sequences", i, len(futs), f"{row:,}")
    seq.flush()
    del seq

    # Trim to the rows actually filled.
    if row < n_pairs:
        full = np.load(tmp, mmap_mode="r")
        trimmed = np.lib.format.open_memmap(OUT_SEQ.with_suffix(".trim.npy"), mode="w+",
                                            dtype=np.float32, shape=(row,) + full.shape[1:])
        for a in range(0, row, 10000):
            trimmed[a:a + 10000] = full[a:min(a + 10000, row)]
        trimmed.flush()
        del trimmed, full
        tmp.unlink()
        OUT_SEQ.with_suffix(".trim.npy").replace(OUT_SEQ)
    else:
        tmp.replace(OUT_SEQ)
    pd.DataFrame(index, columns=["cell", "year", "row"]).to_parquet(OUT_IDX, index=False)
    log.info("wrote %s: %s sequences (%d of %s pairs dropped: missing cell or "
             "incomplete previous autumn), %d cells missing, %.2f GB",
             OUT_SEQ.name, f"{row:,}", n_pairs - row, f"{n_pairs:,}", missing,
             OUT_SEQ.stat().st_size / 1e9)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
