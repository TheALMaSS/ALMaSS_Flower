"""
Step 02: per-species floral resources keyed by FRC ID.

One row per species that appears in the base composition (step 01 report): nectar, sugar and pollen per floral unit
in mg (FRC production_per_floral_unit.csv, ug / 1000), and the three pollen-quality values the generator carries
(honeybee / osmia / bumblebee).

Pollen quality = the pollen preference score in SupplementaryMaterial_2_Pollen_preference_score_UPDATE.xlsx, sheet
"FINAL SCORE - bees" (Apis mellifera -> honeybee, Osmia bicornis -> osmia, Bombus terrestris -> bumblebee): 0-3, the
sum of three 0/1 criteria - the bee has been recorded visiting the plant; the pollen's protein:lipid ratio is in the
bee's preferred range; its K:Na ratio is below the mean of the plants the bee visits (no interaction -> 0, nothing
else scored). Kept on the 0-3 scale: ALMaSS's honeybee stores pollen quality as an integer. Species are matched by
name with the same resolver as step 01; where two sheet rows map to one FRC ID (synonyms), the row named as FRC's
lookup names the species wins. Species not in the sheet get -1 (unknown); the generator leaves them out of the
quality average.

-1 marks a missing value (no FRC production row, or FRC's own -1); the generator treats it as 0 resource.

Literature values filling FRC gaps (VALUE_OVERRIDE):
  Fragaria x ananassa (804) pollen 1.0 mg per flower: 104,000-373,000 grains per flower (Camarosa 249,000), grains
  ~25 um (Symington & Glover 2024, Ecol Evol 14:e10914), i.e. ~1-3 uL pollen per flower by their volume method;
  1.0 mg taken as a central value.

Nectar correction by genus (NECTAR_GENUS_FACTOR, applied to real values, not -1):
  Salix: FRC's Salix rows are the means of Filipiak et al. 2022 (Ecology 103:e3705; data Koter 1987), whose nectar
  per flower is ~10x too high: nectar x sugar concentration / sugar = 6.9-10.3 (median 9.8) in 26 of 27 Koter rows,
  while the sugar per flower is consistent (catkin totals / flowers per catkin; Baude et al. 2015 dataset S. cinerea
  36 ug sugar per flower per day; Dotterl et al. 2014 PLoS ONE 9:e93421 S. caprea 0.010-0.012 uL nectar per flower
  at 38-49 % sugar). FRC's Salix floral unit is the flower (densities match flower counts). Sugar kept; nectar / 10
  -> ~34 % sugar instead of 2.6-3.6 %.

Inputs (config keys): frc_dir, pollen_scores_xlsx; work_dir/habitats/stacks_frc_base_report.csv (step 01)
Output (work_dir/habitats): production_frc.csv

Usage
    python build/habitats/02_species_production.py
"""

from __future__ import annotations

import importlib.util
import logging
from pathlib import Path

import pandas as pd

from almass_flower import config

FRC_IN = config.path("frc_dir")
SCORES = config.path("pollen_scores_xlsx")
SCORE_COLS = {"qual_honeybee": "Apis mellifera", "qual_osmia": "Osmia bicornis",
              "qual_bumblebee": "Bombus terrestris"}

# species_id -> {column: value in mg per floral unit}; replaces FRC's -1 only.
VALUE_OVERRIDE = {804: {"pollen_mg": 1.0}}

# Correction factor on FRC's nectar per floral unit, by genus (see the module docstring).
NECTAR_GENUS_FACTOR = {"Salix": 0.1}

log = logging.getLogger("production")


def step01():
    """The name resolver of step 01."""
    spec = importlib.util.spec_from_file_location("frc_base", Path(__file__).parent / "01_frc_base.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def pollen_scores() -> pd.DataFrame:
    """Pollen preference scores keyed by FRC species ID."""
    s01 = step01()
    resolve, _, _ = s01.id_resolver()
    look = pd.read_csv(FRC_IN / "species_lookup.csv", encoding="unicode_escape")
    primary = {int(i): s01.norm(n) for i, n in zip(look.SPECIES_ID, look.SPECIES_NAME)}
    f = pd.read_excel(SCORES, sheet_name="FINAL SCORE - bees")
    # The sheet ends with a summary block (score counts); keep real species rows only.
    f = f[f.Species.notna() & f["Apis mellifera"].between(0, 3)].copy()
    f["species_id"] = f.Species.map(resolve)
    f = f[f.species_id.notna()].astype({"species_id": int})
    f["primary"] = [s01.norm(n) == primary.get(i) for n, i in zip(f.Species, f.species_id)]
    f = f.sort_values("primary", ascending=False).drop_duplicates("species_id")
    return f.set_index("species_id")


def main() -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    config.require("frc_dir"); config.require("pollen_scores_xlsx")
    OUT = config.require("work_dir") / "habitats"
    rep = pd.read_csv(OUT / "stacks_frc_base_report.csv")
    sp = rep.groupby("species_id").name.first().reset_index()
    prod = pd.read_csv(FRC_IN / "production_per_floral_unit.csv", sep=";")
    prod = prod.drop_duplicates("PlantNo").set_index("PlantNo")

    scores = pollen_scores()
    rows = []
    for sid, name in zip(sp.species_id, sp.name):
        r = {"species_id": int(sid), "name": name}
        for col, out in (("Nectar_ug", "nectar_mg"), ("Sugar_ug", "sugar_mg"), ("Pollen_ug", "pollen_mg")):
            v = float(prod.at[sid, col]) if sid in prod.index else -1.0
            r[out] = v / 1000.0 if v != -1 else -1.0
            if r[out] == -1.0 and out in VALUE_OVERRIDE.get(int(sid), {}):
                r[out] = VALUE_OVERRIDE[int(sid)][out]
            genus = str(name).split("_")[0]
            if out == "nectar_mg" and r[out] != -1.0 and genus in NECTAR_GENUS_FACTOR:
                r[out] = r[out] * NECTAR_GENUS_FACTOR[genus]
        for out, col in SCORE_COLS.items():
            r[out] = float(scores.at[sid, col]) if sid in scores.index else -1.0
        r["score_species_name"] = scores.at[sid, "Species"] if sid in scores.index else ""
        r["frc_production_row"] = sid in prod.index
        rows.append(r)
    d = pd.DataFrame(rows).sort_values("species_id")
    d.to_csv(OUT / "production_frc.csv", index=False)
    q = d[["nectar_mg", "sugar_mg", "pollen_mg"]]
    log.info("wrote production_frc.csv: %d species; no FRC production row: %d; "
             "all three -1: %d; some -1: %d", len(d), int((~d.frc_production_row).sum()),
             int((q == -1).all(axis=1).sum()), int((q == -1).any(axis=1).sum()))
    log.info("pollen preference score found for %d of %d species", int((d.qual_honeybee >= 0).sum()), len(d))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
