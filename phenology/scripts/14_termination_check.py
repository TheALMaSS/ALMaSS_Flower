"""
Termination check -- does FRC's thermal-time end model always produce an end date?

A pure thermal-time threshold has an unbounded failure mode that MAE, RMSE and R2
cannot see. Accumulate GDD above a base temperature from the start day, and if the
season cools below that base before the threshold is met, the accumulation stalls
and flowering never ends. In ALMaSS that means a plant left in bloom indefinitely,
producing nectar and pollen through the winter.

The error metrics are blind to this because they are computed on observed pairs --
site-years where flowering demonstrably *did* end. A model that fails to terminate
in a fifth of cold years can still post a respectable MAE on the years it did.

This script runs each species' published FRC end model from every observed start,
on the daily weather of that site-year, and counts:

    never   the threshold is never reached within the calendar year
    late    it is reached, but after LATE_DOY -- flowering into winter

Every site-year is simulated; weather comes from the consolidated index
(05_consolidate_weather.py). The Tier 3 run gives the share of data-poor
site-years that never end (Section 5.1 of the paper); the end models chosen in
10_end_models.py are checked for termination there.

Config keys: frc_data_root, work_dir.

Outputs (in <work_dir>/phenology/tables/)
    termination_check[_tier<N>].csv        one row per species
    termination_summary[_tier<N>].md

Usage
    python 14_termination_check.py                 # all species
    python 14_termination_check.py --tier 1
    python 14_termination_check.py --tier 3 --min-tested 1
"""

from __future__ import annotations

import argparse
import logging

import numpy as np
import pandas as pd

import phen_paths as P
import thermal_start  # consolidated weather index

FRC_INPUT = P.FRC_INPUT
GDD_DUR = P.GDD_DUR
TIERS_CSV = P.TIERS_CSV
OUT_TABLES = P.TABLES

GRID = 0.1
# Flowering that ends after this is treated as a failure even though the
# threshold was technically met: nothing in this dataset ends past DOY 309.
LATE_DOY = 330
# Above this share of non-terminating site-years a model is unfit to deploy,
# whatever its MAE.
FAIL_PCT = 5.0
MIN_TESTED = 10

log = logging.getLogger("termination")


def snap(v):
    return np.round(np.round(np.asarray(v, dtype=float) / GRID) * GRID, 1)


def cell_id(glon: float, glat: float) -> str:
    glon = 0.0 if glon == 0 else glon
    glat = 0.0 if glat == 0 else glat
    return f"{glon:.1f}_{glat:.1f}"


def simulate_arrays(doy: np.ndarray, tmean: np.ndarray, start_doy: int,
                    base: float, upper: float | None, thr: float) -> float | None:
    """Day the GDD accumulation from start_doy crosses the threshold. None if never reached."""
    m = doy >= start_doy
    if not m.any():
        return None
    tm = tmean[m]
    if upper is not None and np.isfinite(upper):
        tm = np.minimum(tm, upper)
    acc = np.cumsum(np.clip(tm - base, 0.0, None))
    hit = int(np.searchsorted(acc, thr))
    if hit >= len(acc):
        return None
    return float(doy[m][hit])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tier", type=int, choices=[1, 2, 3])
    ap.add_argument("--min-tested", type=int, default=10,
                    help="min site-years per species (Tier 3 needs 1)")
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    OUT_TABLES.mkdir(parents=True, exist_ok=True)
    global MIN_TESTED
    MIN_TESTED = args.min_tested

    tiers = pd.read_csv(TIERS_CSV)
    if args.tier:
        tiers = tiers[tiers.tier == f"Tier {args.tier}"]
    ids = set(tiers.species_id.astype(int))
    frc = pd.read_csv(FRC_INPUT).set_index("PlantNo")
    tier_of = dict(zip(tiers.species_id, tiers.tier))
    log.info("species in scope: %d", len(ids))

    pairs = pd.read_parquet(GDD_DUR, columns=["SPECIES_ID", "SPECIES_NAME",
                                              "YEAR", "LAT", "LONG",
                                              "DAY_start", "DURATION"])
    pairs = pairs[pairs.SPECIES_ID.isin(ids)]
    pairs = pairs[(pairs.YEAR >= 1951) & (pairs.YEAR <= 2026)]
    pairs = (pairs.groupby(["SPECIES_ID", "SPECIES_NAME", "LAT", "LONG", "YEAR"],
                           as_index=False)
                  .agg(DAY_start=("DAY_start", "median"),
                       DURATION=("DURATION", "median")))
    pairs["cell"] = [cell_id(lo, la) for lo, la
                     in zip(snap(pairs.LONG), snap(pairs.LAT))]
    log.info("site-year pairs: %d", len(pairs))

    weather = thermal_start.WeatherIndex()
    rows = []
    for i, (sid, g) in enumerate(pairs.groupby("SPECIES_ID"), 1):
        if sid not in frc.index:
            continue
        r = frc.loc[sid]
        if pd.isna(r.get("EGDD_duration")) or pd.isna(r.get("Tbase_end")):
            continue
        base = float(r["Tbase_end"])
        upper = float(r["Tupper_end"]) if pd.notna(r.get("Tupper_end")) else None
        thr = float(r["EGDD_duration"])

        sub = g                      # every site-year
        never = late = tested = 0
        pred_dur = []
        for t in sub.itertuples():
            w = weather.daily(t.cell, int(t.YEAR))
            if w is None:
                continue
            end = simulate_arrays(w[0], w[1], int(t.DAY_start), base, upper, thr)
            tested += 1
            if end is None:
                never += 1
            elif end > LATE_DOY:
                late += 1
            else:
                pred_dur.append(end - t.DAY_start)
        # Tier 3 species have at most 4 pairs each, so a fixed floor of 10 would
        # silently exclude the entire tier -- which is where the risk is highest.
        if tested < MIN_TESTED:
            continue
        fails = never + late
        rows.append({
            "species_id": int(sid), "species": g.SPECIES_NAME.iloc[0],
            "tier": tier_of.get(sid), "tbase_end": base,
            "tupper_end": upper if upper is not None else np.nan,
            "egdd": thr, "n_tested": tested, "never": never, "late": late,
            "pct_fail": 100.0 * fails / tested,
            "median_start_doy": float(sub.DAY_start.median()),
            "median_obs_duration": float(sub.DURATION.median()),
            "median_pred_duration": float(np.median(pred_dur)) if pred_dur else np.nan,
            "frc_reliability": r.get("RELIABILITY_end"),
        })
        if i % 25 == 0:
            log.info("  [%d] species simulated", i)

    d = pd.DataFrame(rows)
    if d.empty:
        log.error("nothing simulated -- try a lower --min-tested")
        return 1
    d = d.sort_values("pct_fail", ascending=False)
    d["unfit"] = d.pct_fail >= FAIL_PCT
    suffix = f"_tier{args.tier}" if args.tier else ""
    d.to_csv(OUT_TABLES / f"termination_check{suffix}.csv", index=False)

    any_fail = d[d.pct_fail > 0]
    lines = [
        "# Termination check -- can the GDD end model always finish?\n",
        f"Species simulated: **{len(d)}**  |  site-years tested: "
        f"**{int(d.n_tested.sum()):,}**\n",
        f"- species with ANY non-terminating site-year: **{len(any_fail)}**",
        f"- species failing >={FAIL_PCT:.0f}% of site-years (**unfit to deploy**): "
        f"**{int(d.unfit.sum())}**",
        f"- total non-terminating site-years: **{int(d.never.sum() + d.late.sum()):,}** "
        f"({100*(d.never.sum()+d.late.sum())/d.n_tested.sum():.2f}%)\n",
        "## Why it happens\n",
        "Flowering that starts late meets an autumn that cools below the base",
        "temperature, so the accumulation stalls before the threshold is met.",
        f"Failing species start at median DOY "
        f"**{any_fail.median_start_doy.median():.0f}** against "
        f"**{d[d.pct_fail==0].median_start_doy.median():.0f}** for the rest, and use a",
        f"base of **{any_fail.tbase_end.mean():.1f} C** against "
        f"**{d[d.pct_fail==0].tbase_end.mean():.1f} C**.\n",
        "MAE and R2 cannot see this: they are computed on observed pairs, which by",
        "definition are site-years where flowering did end.\n",
        "## Species at risk\n",
        any_fail[["species", "tier", "tbase_end", "egdd", "n_tested",
                  "never", "late", "pct_fail"]].round(1).to_string(index=False)
        if len(any_fail) else "_none_",
    ]
    (OUT_TABLES / f"termination_summary{suffix}.md").write_text("\n".join(lines))

    log.info("simulated %d species over %d site-years", len(d), int(d.n_tested.sum()))
    log.info("  any failure: %d species; unfit (>=%.0f%%): %d",
             len(any_fail), FAIL_PCT, int(d.unfit.sum()))
    log.info("  non-terminating site-years: %d (%.2f%%)",
             int(d.never.sum() + d.late.sum()),
             100 * (d.never.sum() + d.late.sum()) / d.n_tested.sum())
    log.info("wrote termination_check.csv and termination_summary.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
