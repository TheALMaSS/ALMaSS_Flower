# Data files

All quantities per floral unit are in mg; floral units are florets, capitula or flowers as defined per species by
the Floral Resource Calculator (FRC). Missing values are -1.

## data/habitats/habitat_stacks_DK.csv

Species composition of the 99 Danish habitat curves (tab-separated, no header).

```
<number of curves>
<curve id> <number of species>
<species name> <species id> <floral units per m² of habitat> <pollen/unit> <nectar/unit> <sugar/unit>
    <pollen/m²> <nectar/m²> <sugar/m²> <start DD> <end DD> <peak start> <peak end>
```

Species ids are FRC species ids. The generator reads the name, id and floral units; the per-m² columns are the
products of the floral units and the per-unit amounts, for reading; the last four columns are not used. Four curves
have no species (no flowers). The curves and the habitat types they serve are described in the paper (Table 3) and in
Supplement S2.

## data/production/species_production.csv

One row per species: `species_id`, `name`, `nectar_mg`, `sugar_mg`, `pollen_mg` (per floral unit and season),
`qual_honeybee`, `qual_osmia`, `qual_bumblebee` (pollen preference score 0-3: recorded visits, protein:lipid ratio in
the bee's preferred range, K:Na below the mean of the plants the bee visits; -1 = no score), `score_species_name`
(species whose score is used), `frc_production_row` (amounts from the FRC production table), `phenology_model_of`
(species whose phenology model gives this species' flowering window; -1 = its own).

## data/longevity/flower_longevity.csv

Days a flower stays open, per species that gives nectar or pollen (`kind` = habitat) and per flowering crop
(`kind` = crop, ids 10001-10017): `longevity_days`, the `level` it was taken at (species median of the database
records, else genus, family or overall median, or the species carrying a garden taxon's phenology), `n_records`,
`sources`, and the `genus` and `family` used. Licence: CC BY 4.0; cite Filipiak et al. 2022 (`data/longevity/LICENSE.md`).

## data/phenology/window_rules.csv

Per-species corrections of the modelled flowering windows, applied after the phenology models: `start_fixed` (day of
year), `start_offset` (days), `duration` (days), `end_shift` (days), `min_days` (minimum window length, widened around
the centre), `min_days_spring_only` (1 = only in years whose window starts before day 152), `note`. Empty = not used. A
rule keyed by the species itself wins over one keyed by the species whose model it uses.

## data/crops/DK_crop_pn_curves.csv, DK_crop_pn_mapping.csv

ALMaSS input files for crop flowers. The curves file gives per crop curve the per-flower nectar, sugar and pollen, the
pollen quality for the three bees, the season total of flowers per m², the development degree-days at BBCH 60, 65 and
69 and the flower longevity; the mapping file assigns each Danish crop type a crop curve or a habitat curve. The
comment lines at the top of each file give the values and their sources.
