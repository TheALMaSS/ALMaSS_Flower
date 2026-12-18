"""
The species in scope, their record counts, their FRC model and their tier.

Scope: every species for which the FRC (Floral Resource Calculator) data set has a
start-of-flowering model (SGDD) and at least one start-end pair -- 245 species with a
start and an end model, plus Dactylis glomerata and Malus pumila, which have a start
model only. Names are those of the FRC production table; genus and family come from
the FRC species lookup.

Counts, per species:
    n_start   BBCH 60 (start of flowering) records in gdd_bbch60_era5.parquet
    n_pairs   start-end records in flowering_duration_gdd_era5.parquet

Tiers, by the number of start-end pairs (the binding constraint for the end of
flowering): Tier 1 >= 20 pairs, Tier 2 5-19, Tier 3 < 5. The FRC model parameters and
published errors are copied alongside, as the reference every later step compares to.

Output
    <work_dir>/phenology/tables/species_tiers.csv

Usage
    python 01_species_tiers.py
"""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd

import phen_paths as P

TIER1_MIN_PAIRS = 20
TIER2_MIN_PAIRS = 5
FRC_COLS = ["SGDD", "EGDD_duration", "Tbase_start", "Tbase_end", "Tupper_end",
            "MAE_start_days", "MAE_end_days", "RELIABILITY_start", "RELIABILITY_end"]

log = logging.getLogger("species_tiers")


def tier_of(n_pairs: int) -> str:
    if n_pairs >= TIER1_MIN_PAIRS:
        return "Tier 1"
    if n_pairs >= TIER2_MIN_PAIRS:
        return "Tier 2"
    return "Tier 3"


def main() -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    frc = pd.read_csv(P.FRC_INPUT).set_index("PlantNo")
    starts = pd.read_parquet(P.GDD_START, columns=["SPECIES_ID", "SPECIES_NAME"])
    pairs = pd.read_parquet(P.GDD_DUR, columns=["SPECIES_ID"])
    n_start = starts.groupby("SPECIES_ID").size()
    n_pairs = pairs.groupby("SPECIES_ID").size()
    frc = frc[frc.SGDD.notna() & (n_pairs.reindex(frc.index).fillna(0) >= 1)]
    ids = sorted(int(i) for i in frc.index)

    prod = pd.read_csv(P.FRC_PRODUCTION, sep=";")
    names = prod.drop_duplicates("PlantNo").set_index("PlantNo").Plant
    obs_names = starts.drop_duplicates("SPECIES_ID").set_index("SPECIES_ID").SPECIES_NAME
    look = (pd.read_csv(P.SPECIES_LOOKUP).drop_duplicates("SPECIES_ID")
              .set_index("SPECIES_ID"))

    rows = []
    for sid in ids:
        np_ = int(n_pairs.get(sid, 0))
        rows.append({"species_id": sid,
                     "species": names.get(sid, obs_names.get(sid, np.nan)),
                     "genus": look.genus.get(sid, np.nan),
                     "family": look.family.get(sid, np.nan),
                     "n_start": int(n_start.get(sid, 0)), "n_pairs": np_,
                     **{c: frc.at[sid, c] for c in FRC_COLS if c in frc.columns},
                     "two_stage": bool(pd.notna(frc.at[sid, "EGDD_duration"])),
                     "tier": tier_of(np_)})
    t = pd.DataFrame(rows)
    P.TABLES.mkdir(parents=True, exist_ok=True)
    t.to_csv(P.TIERS_CSV, index=False)
    log.info("wrote %s: %d species; %s", P.TIERS_CSV, len(t), t.tier.value_counts().to_dict())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
