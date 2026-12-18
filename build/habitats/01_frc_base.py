"""
Step 01: base Danish habitat composition from the Floral Resource Calculator (FRC), keyed by FRC species IDs.

Layout of the composition file (tab-separated, as read by ALMaSS and almass_flower.generator):
    <number of curves>
    <curve id> <number of species>
    <Name_with_underscores> <species id> <density> <pollen/unit> <nectar/unit> <sugar/unit>
        <pollen/m2> <nectar/m2> <sugar/m2> <start DD> <end DD> <peak start> <peak end>
density = floral units per m2 of habitat (FRC density x cover / 100); per-unit quantities in mg (FRC ug / 1000);
per-m2 = density x per-unit. -1 marks a missing value and propagates to the per-m2 columns. Only species id and
density are used by the generator; the other columns are for reference.

What this step does:
  * Curves rebuilt from FRC Continental habitat compositions (cover x FRC floral-unit density at 100 % cover):
    1 and 2 -> CON_E3, 5 -> CON_G4, 9 -> CON_D1; man-made habitats 17 (road verges), 20 (woodlots), 22, 23, 24
    (fallows 1-2, 3-5, 6-10 yr), 27 (field margins), 61 (flower mix year 1).
  * All other curves of the ALMaSS Danish composition file (config key almass_habitat_stacks) are copied unchanged
    except that species IDs become FRC IDs.
  * Species IDs: FRC IDs, resolved by name through species_lookup.csv, then the production and density files, with
    known spelling variants mapped. Species with no FRC ID anywhere are dropped (listed in the dropped file).
    Two synonyms are mapped to the accepted name that carries FRC's data and the phenology models:
    Argentina anserina -> Potentilla anserina (635), Chamaenerion angustifolium -> Epilobium angustifolium (89).
  * Orchard (curve 41): Malus domestica at FRC density x 100 % cover (681 floral units/m2).
  * Garden (curve 34): the ALMaSS file has no garden curve; it is taken from the 2024 ORGP composition file
    (config key orgp_habitat_stacks, curve 34 = GARDEN_UKpub, 102 species): its floral densities per m2 are kept
    and per-floral-unit resources come from FRC. Step 13 rebuilds curve 34; its species stay in the production
    table (step 02 lists every species of this step).
  * Clover grass (curve 42): the red clover row of the ALMaSS file plus white clover at 30,000 florets/m2 per
    season: 20-35 heads/m2 averaged over the season in Danish leys cut 4 times (Cong et al. 2020) x 170/7 head
    lifespans x 44 florets/head (Ahmad & Uniyal 2016). Step 13 rebuilds curve 42.
  * Permanent pasture (curve 73): open floral survey data of grazed permanent pasture on SW England farms
    (Timberlake et al. 2019, J Appl Ecol, Zenodo 4982694; 2016 and 2017). Per species, open flowers per m2 x the
    paper's sugar per flower per day, averaged per month over transects and summed over the season (mean of the
    two years) = season sugar per m2; FRC floral-unit density = that sugar / FRC sugar per floral unit, so FRC
    per-unit pollen, nectar and quality apply unchanged. Species without FRC sugar are left out. The counts
    already include grazing and cutting.
  * Energy-crop willow (curve 74): Salix caprea (FRC 265, also the proxy for the SRC willow clones, which FRC
    lacks) at FRC density x 0.39 x 0.61: 0.39 = mean flowering over a 3-year coppice cycle (0 in the year after
    harvest, 0.16 in year 2 from the catkin score 0.7/4.4 in year 2/3, 1 in year 3; Reddersen 2001), 0.61 =
    willow share of the Danish energy-crop area in 2024 (poplar is wind-pollinated and left out).
  * Bush fruit (curve 44): 2024 Danish bush-fruit area is 42 % strawberry and 21 % currants/gooseberry.
    Strawberry (Fragaria x ananassa, FRC 804) and Ribes nigrum (FRC 245, for all Ribes), each at a yield-derived
    flower density x its area share: strawberry ~90 flowers/m2 (8 t/ha / 12 g berry / 0.75 flowers giving a
    berry), blackcurrant ~1,000 flowers/m2 (5 t/ha / 1 g berry / 0.5 fruit set). Strawberry takes the phenology
    model of Fragaria vesca (PHENOLOGY_PROXY in almass_flower.generator); its pollen is set in step 02.
  * Start/end DD columns are informational: rebuilt rows copy the species' value from the ALMaSS file by name,
    else -1.

Inputs (config keys): frc_dir, almass_habitat_stacks, orgp_habitat_stacks, timberlake_xlsx
Outputs (work_dir/habitats): stacks_frc_base.csv, stacks_frc_base_report.csv (one row per species row),
    stacks_frc_base_dropped.csv

Usage
    python build/habitats/01_frc_base.py
"""

from __future__ import annotations

import logging
import re
from pathlib import Path

import pandas as pd

from almass_flower import config

FRC_IN = config.path("frc_dir")
CURRENT = config.path("almass_habitat_stacks")
GARDEN_SRC = config.path("orgp_habitat_stacks")
TIMBERLAKE = config.path("timberlake_xlsx")

REBUILD = {1: "BIOEUNIS/BIOEUNIS_CON/CON_E3", 2: "BIOEUNIS/BIOEUNIS_CON/CON_E3",
           5: "BIOEUNIS/BIOEUNIS_CON/CON_G4", 9: "BIOEUNIS/BIOEUNIS_CON/CON_D1",
           17: "Man_made_non_cropped/RVMEDIUM_PL", 20: "Man_made_non_cropped/WOODLOTS_PL",
           22: "Man_made_non_cropped/FALLOWS1_2YRS_PL", 23: "Man_made_non_cropped/FALLOWS3_5YRS_PL",
           24: "Man_made_non_cropped/FALLOWS6_10YRS_PL", 27: "Man_made_non_cropped/FM6_10HA_PL",
           61: "FLOWER_MIX_YR1"}
PEAK = (0.275, 0.725)
ORCHARD = (41, "Malus domestica", 100.0)        # curve, species, cover (%)
GARDEN = 34
CLOVER_GRASS = (42, "Trifolium repens", 30000.0)  # curve, species added, floral units/m2
PERM_PASTURE = 73
ENERGY_WILLOW = (74, "Salix caprea", 0.39 * 0.61)  # curve, species, fraction of FRC (100 % cover) density
BUSH_FRUIT = (44, [("Fragaria ananassa", 90.0 * 0.42), ("Ribes nigrum", 1000.0 * 0.21)])  # floral units/m2

# Spelling variants in the ALMaSS file that are the same species under an FRC ID.
VARIANTS = {"hypochoeris radicata": "hypochaeris radicata", "jupiperus communis": "juniperus communis",
            "rubus ideaus": "rubus idaeus", "sorbus acuparia": "sorbus aucuparia",
            "vacciunium vitis-idea": "vaccinium vitis-idaea",
            "leontodon autumnalis": "scorzoneroides autumnalis",
            "rhododendron tomentosum": "ledum palustre", "cirsium acaulon": "cirsium acaule",
            "salix cinerea subsp. cinerea": "salix cinerea",
            "taraxacum sect. taraxacum": "taraxacum officinale",
            # garden curve: "x" lost in an old encoding; sensu lato
            "aubrieta ? hybrida": "aubrieta × hybrida", "fragaria ?? ananassa": "fragaria ananassa",
            "delphinium cuneatum s.l.": "delphinium cuneatum",
            # Synonyms whose own FRC ID has no production/density data, while the
            # accepted name carries the data and the phenology models.
            "argentina anserina": "potentilla anserina",
            "chamaenerion angustifolium": "epilobium angustifolium"}

log = logging.getLogger("stacks")


def out_dir() -> Path:
    d = config.require("work_dir") / "habitats"
    d.mkdir(parents=True, exist_ok=True)
    return d


def norm(s: str) -> str:
    s = str(s).replace("_", " ").strip().lower()
    return re.sub(r"\s+", " ", s)


def strip_rank(s: str) -> str:
    return re.sub(r"\s+(aggr\.|agg\.|sect\..*|subsp\..*|ssp\..*)$", "", s).strip()


def id_resolver():
    look = pd.read_csv(FRC_IN / "species_lookup.csv", encoding="unicode_escape")
    prod = pd.read_csv(FRC_IN / "production_per_floral_unit.csv", sep=";")
    dens = pd.read_csv(FRC_IN / "floral_unit_density.csv", sep=";")
    ids: dict[str, int] = {}
    for names, nums in ((look.SPECIES_NAME, look.SPECIES_ID), (prod.Plant, prod.PlantNo),
                        (dens.Plant, dens.PlantNo)):
        for n, i in zip(names, nums):
            for k in {norm(n), strip_rank(norm(n))}:
                ids.setdefault(k, int(i))
    # "A = B" and "A/B" style names in the production file: register each part.
    for n, i in zip(prod.Plant, prod.PlantNo):
        for part in re.split(r"\s*=\s*|/|\s*\(=\s*|\)", str(n)):
            if part.strip():
                ids.setdefault(norm(part), int(i))

    def resolve(name: str) -> int | None:
        n = norm(name)
        # Mapped variants first: a synonym may have its own (data-less) FRC ID.
        for k in (VARIANTS.get(n), n, VARIANTS.get(strip_rank(n)), strip_rank(n)):
            if k and k in ids:
                return ids[k]
        return None
    return resolve, prod.drop_duplicates("PlantNo").set_index("PlantNo"), \
        dens.drop_duplicates("PlantNo").set_index("PlantNo")


def timberlake_pasture_sugar(path: Path) -> dict[str, float]:
    """Season nectar sugar (mg/m2) per species in grazed permanent pasture, Timberlake et al. 2019.
    Per survey date: open flowers/m2 per species summed over transects / number of transects; per
    month: mean over that month's dates x 30.4 days x sugar per flower per day; summed over months;
    mean of 2016 and 2017."""
    import openpyxl
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    sug = {str(r[0]).strip(): float(r[4] or 0) for r in
           wb["All species nectar values"].iter_rows(min_row=3, values_only=True) if r[0]}  # ug/flower/day
    years = []
    for yr in ("2016", "2017"):
        trans, fl = {}, {}
        for r in wb[f"{yr} floral count data"].iter_rows(min_row=3, values_only=True):
            if not hasattr(r[0], "date") or not r[3] or not str(r[3]).startswith("Pasture"):
                continue
            d = r[0].date()
            trans.setdefault(d, set()).add(r[2])
            sp = str(r[9] or "").strip()
            try:
                v = float(r[24] or 0)          # mean flowers per m2
            except ValueError:
                v = 0.0
            fl.setdefault(d, {}).setdefault(sp, 0.0)
            fl[d][sp] += v
        ndates = {}
        for d in trans:
            ndates[d.month] = ndates.get(d.month, 0) + 1
        tot: dict[str, float] = {}
        for d, sps in fl.items():
            for sp, v in sps.items():
                if sp in sug and sug[sp] > 0:
                    tot[sp] = tot.get(sp, 0.0) + v / len(trans[d]) / ndates[d.month] * 30.4 * sug[sp] / 1000.0
        years.append(tot)
    names = set().union(*years)
    return {n: sum(y.get(n, 0.0) for y in years) / len(years) for n in names}


def read_current(path: Path) -> list[tuple[int, list[list[str]]]]:
    """ALMaSS composition file (13 whitespace-separated columns per species row)."""
    tok = path.read_text().split()
    i, stacks = 1, []
    for _ in range(int(tok[0])):
        hid, n = int(tok[i]), int(tok[i + 1])
        i += 2
        rows = [tok[i + 13 * j: i + 13 * (j + 1)] for j in range(n)]
        i += 13 * n
        stacks.append((hid, rows))
    assert i == len(tok), "unexpected trailing tokens in the ALMaSS composition file"
    return stacks


def read_old_format(path: Path) -> dict[int, list[list[str]]]:
    """Older 14-column composition layout (ORGP file): name, flag ("Fl"/"Catkin"), id, flower_num, ..."""
    L = [ln.rstrip("\n").split("\t") for ln in path.read_text().splitlines() if ln.strip()]
    i, out = 1, {}
    for _ in range(int(L[0][0])):
        h, k = int(L[i][0]), int(L[i][1])
        out[h] = [[c.strip() for c in r] for r in L[i + 1:i + 1 + k]]
        i += 1 + k
    return out


def fmt(v: float) -> str:
    return repr(float(v)) if float(v) != int(v) or abs(v) >= 1e15 else f"{float(v):.1f}"


def main() -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    for key in ("frc_dir", "almass_habitat_stacks", "orgp_habitat_stacks", "timberlake_xlsx"):
        config.require(key)
    OUT = out_dir()
    resolve, prod, dens = id_resolver()
    current = read_current(CURRENT)

    # Start/end DD by species name, for the informational columns of rebuilt rows.
    old_dd: dict[str, tuple[str, str]] = {}
    for _, rows in current:
        for r in rows:
            k = norm(r[0])
            if k not in old_dd or old_dd[k][0] == "-1.0":
                old_dd[k] = (r[9], r[10])

    def frc_row(hid, plant, sid, dm, source, extra):
        """One output row with FRC per-floral-unit resources and density dm."""
        q = []
        for col in ("Pollen_ug", "Nectar_ug", "Sugar_ug"):
            v = float(prod[col].get(sid, -1.0)) if sid in prod.index else -1.0
            q.append(v / 1000.0 if v != -1 else -1.0)
        m2 = [dm * v if (dm != -1 and v != -1) else -1.0 for v in q]
        sdd, edd = old_dd.get(norm(plant), ("-1.0", "-1.0"))
        name = str(plant).strip().replace(" ", "_")
        report.append({"stack": hid, "source": source, "name": name, "species_id": sid,
                       "density": dm, "pollen_mg": q[0], "nectar_mg": q[1], "sugar_mg": q[2], **extra})
        return [name, str(sid), fmt(dm)] + [fmt(v) for v in q + m2] + [sdd, edd, fmt(PEAK[0]), fmt(PEAK[1])]

    out_stacks, report, dropped = [], [], []
    # Garden: not in the ALMaSS file; taken from the 2024 ORGP composition.
    if GARDEN not in [h for h, _ in current]:
        garden = read_old_format(GARDEN_SRC)[GARDEN]
        current = sorted(current + [(GARDEN, garden)], key=lambda x: x[0])
    for hid, rows in current:
        new_rows = []
        if hid == GARDEN:
            for r in rows:
                sid = resolve(r[0])
                if sid is None:
                    dropped.append({"stack": hid, "name": r[0], "source": "GARDEN_UKpub (2024)"})
                    continue
                dm = float(r[3]) if float(r[3]) > 0 else -1.0
                new_rows.append(frc_row(hid, r[0], sid, dm, "GARDEN_UKpub (2024) densities + FRC resources",
                                        {"old_id": int(r[2])}))
        elif hid == CLOVER_GRASS[0]:
            for r in rows:          # existing rows (red clover) unchanged, as for copied curves
                sid = resolve(r[0])
                if sid is None:
                    dropped.append({"stack": hid, "name": r[0], "source": "ALMaSS file"})
                    continue
                new_rows.append([r[0], str(sid)] + r[2:])
                report.append({"stack": hid, "source": "ALMaSS file (unchanged values)",
                               "name": r[0], "species_id": sid, "old_id": int(r[1]),
                               "density": float(r[2]), "pollen_mg": float(r[3]),
                               "nectar_mg": float(r[4]), "sugar_mg": float(r[5])})
            sid = resolve(CLOVER_GRASS[1])
            new_rows.append(frc_row(hid, CLOVER_GRASS[1], sid, CLOVER_GRASS[2],
                                    "CLOVER_GRASS: white clover added (Cong et al. 2020)", {}))
        elif hid == BUSH_FRUIT[0]:
            for plant, dm in BUSH_FRUIT[1]:
                sid = resolve(plant)
                new_rows.append(frc_row(hid, plant, sid, dm, "BUSH_FRUIT_DK: yield-derived density x 2024 area share",
                                        {}))
        elif hid == ORCHARD[0]:
            sid = resolve(ORCHARD[1])
            d = float(dens.Density.get(sid, -1.0))
            dm = d * ORCHARD[2] / 100.0 if d > 0 else -1.0
            new_rows.append(frc_row(hid, ORCHARD[1], sid, dm, "ORCHARD_APPLE: FRC density x 100% cover",
                                    {"cover": ORCHARD[2], "frc_density": d}))
        elif hid in REBUILD:
            h = pd.read_csv(FRC_IN / "habitats" / f"{REBUILD[hid]}.csv", sep=";")
            for plant, cover in zip(h.Plant, h.AverageCover):
                sid = resolve(plant)
                if sid is None:
                    dropped.append({"stack": hid, "name": plant, "source": REBUILD[hid]})
                    continue
                d = float(dens.Density.get(sid, -1.0))
                dm = d * float(cover) / 100.0 if d > 0 else -1.0
                new_rows.append(frc_row(hid, plant, sid, dm, REBUILD[hid],
                                        {"cover": cover, "frc_density": d}))
        else:
            for r in rows:
                sid = resolve(r[0])
                if sid is None:
                    dropped.append({"stack": hid, "name": r[0], "source": "ALMaSS file"})
                    continue
                new_rows.append([r[0], str(sid)] + r[2:])
                report.append({"stack": hid, "source": "ALMaSS file (unchanged values)",
                               "name": r[0], "species_id": sid, "old_id": int(r[1]),
                               "density": float(r[2]), "pollen_mg": float(r[3]),
                               "nectar_mg": float(r[4]), "sugar_mg": float(r[5])})
        out_stacks.append((hid, new_rows))

    # Curves that are not in the ALMaSS file.
    have = {h for h, _ in out_stacks}
    if PERM_PASTURE not in have:
        rows = []
        for plant, sugar_m2 in sorted(timberlake_pasture_sugar(TIMBERLAKE).items(), key=lambda x: -x[1]):
            sid = resolve(plant)
            frc_sugar = float(prod["Sugar_ug"].get(sid, -1.0)) / 1000.0 if sid is not None and sid in prod.index else -1.0
            if sid is None or frc_sugar <= 0 or sugar_m2 <= 0:
                why = "no flowers counted in pasture" if sugar_m2 <= 0 else "no FRC sugar"
                dropped.append({"stack": PERM_PASTURE, "name": plant, "source": f"Timberlake 2019 ({why})"})
                continue
            rows.append(frc_row(PERM_PASTURE, plant, sid, sugar_m2 / frc_sugar,
                                "PERM_PASTURE_DK: Timberlake 2019 pasture sugar / FRC sugar per unit",
                                {"timberlake_sugar_mg_m2": sugar_m2}))
        out_stacks.append((PERM_PASTURE, rows))
    if ENERGY_WILLOW[0] not in have:
        sid = resolve(ENERGY_WILLOW[1])
        d = float(dens.Density.get(sid, -1.0))
        out_stacks.append((ENERGY_WILLOW[0], [frc_row(ENERGY_WILLOW[0], ENERGY_WILLOW[1], sid,
                           d * ENERGY_WILLOW[2] if d > 0 else -1.0,
                           "ENERGY_WILLOW_DK: Salix caprea FRC density x 0.39 (coppice cycle) x 0.61 (willow share)",
                           {"frc_density": d})]))
    out_stacks.sort(key=lambda x: x[0])

    lines = [str(len(out_stacks))]
    for hid, rows in out_stacks:
        lines.append(f"{hid}\t{len(rows)}")
        lines += ["\t".join(r) for r in rows]
    path = OUT / "stacks_frc_base.csv"
    path.write_text("\n".join(lines) + "\n")
    rep = pd.DataFrame(report)
    rep.to_csv(OUT / "stacks_frc_base_report.csv", index=False)
    dr = pd.DataFrame(dropped)
    dr.to_csv(OUT / "stacks_frc_base_dropped.csv", index=False)

    # Round trip: the file must parse back to the same curves.
    back = read_current(path)
    assert [h for h, _ in back] == [h for h, _ in out_stacks]
    assert sum(len(r) for _, r in back) == len(rep)
    reb = rep[rep["stack"].isin(set(REBUILD) | {GARDEN, ORCHARD[0], BUSH_FRUIT[0], PERM_PASTURE, ENERGY_WILLOW[0]})]
    log.info("wrote %s: %d curves, %d species rows (%d rebuilt from FRC in %d curves, "
             "%d unchanged); dropped %d rows / %d names",
             path, len(out_stacks), len(rep), len(reb), len(REBUILD),
             len(rep) - len(reb), len(dr), dr.name.nunique() if len(dr) else 0)
    log.info("rebuilt rows with density -1: %d, any quantity -1: %d",
             int((reb.density == -1).sum()),
             int(((reb[["pollen_mg", "nectar_mg", "sugar_mg"]] == -1).any(axis=1)).sum()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
