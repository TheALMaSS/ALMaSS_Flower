# build/: making the model inputs from third-party sources

These scripts make the files in `data/` (and the ALMaSS weather files) from the third-party sources listed in
[SOURCES.md](SOURCES.md). The sources are not in the repository; their paths are set in `config.yaml`
([CONFIG_KEYS.md](CONFIG_KEYS.md)). Run every script from the repository root with the root on `PYTHONPATH`:

```
export PYTHONPATH=$PWD
python build/habitats/01_frc_base.py
```

Intermediate files go to `<work_dir>/habitats/`, `<work_dir>/window_rules/`, `<work_dir>/longevity/`; the final
files go to `<output_dir>/` under the same relative paths as in `data/`, so a rebuild is checked with

```
for f in habitats/habitat_stacks_DK.csv production/species_production.csv longevity/flower_longevity.csv \
         phenology/window_rules.csv; do cmp data/$f <output_dir>/$f && echo "$f identical"; done
```

## Habitat composition and production table (`build/habitats/`)

The composition (`data/habitats/habitat_stacks_DK.csv`, floral units per m² of each species in each of the 99
habitat curves) and the production table (`data/production/species_production.csv`, nectar, sugar and pollen per
floral unit and pollen preference scores per species) are built together, in this order:

| Step | Does | Reads (config keys; earlier steps) | Writes |
|---|---|---|---|
| `01_frc_base.py` | base composition: FRC habitat compositions (cover x FRC density) for curves 1, 2, 5, 9, 17, 20, 22-24, 27, 61; the other ALMaSS curves copied with FRC species ids; garden 34, orchard 41, clover grass 42, bush fruit 44, permanent pasture 73 (Timberlake et al. 2019), energy willow 74 | `frc_dir`, `almass_habitat_stacks`, `orgp_habitat_stacks`, `timberlake_xlsx` | `stacks_frc_base.csv`, `_report.csv`, `_dropped.csv` |
| `02_species_production.py` | per-unit nectar, sugar, pollen (FRC) of every species of step 01; pollen preference scores; strawberry pollen; Salix nectar / 10 | `frc_dir`, `pollen_scores_xlsx`; 01 | `production_frc.csv` |
| `03_danish_fallow.py` | Danish fallow curve 75 (six species rows of the fallow curves 22, 23) | 01 | `stacks_danish_fallow.csv` |
| `04_grass_wasteland.py` | background grass 76 and wasteland 23 from sugar shares and season totals | 02, 03 | `stacks_grass_wasteland.csv` |
| `05_production_corrections.py` | pollen 0 for wind-pollinated taxa; missing pollen from the UK pollen dataset; dandelion pollen; Salix repens | `frc_dir`, `uk_pollen`; 02 | `production_corrected.csv`, `production_corrections.csv` |
| `06_wasteland_lamium_amenity_grass.py` | Lamium album in wasteland 23; amenity grass 83 | 04, 05 | `stacks_lamium_amenity.csv`, `production_rewritten.csv` |
| `07_monocarpic_biennials.py` | monocarpic biennials x 1/3 in the cover-based curves 17, 20, 27 | 06 | `stacks_monocarpic.csv` |
| `08_novana_plants.py` | NOVANA plant records from the Naturdatabasen Darwin Core archive | `naturdata_dwca` | `novana_plants.csv.gz` |
| `09_novana_curves.py` | NOVANA pin-point plots by their own recorded habitat type -> floral units of curves 77-81; cover where present per species | `frc_dir`, `naturdata_plots`; 08 | `novana_curves.csv`, `novana_cover_present.csv`, `novana_plots.csv` |
| `10_riverside_curve.py` | riverside curve 29 from the NOVANA 6430 stream-bank monitoring (DCE SR260 Fig. 5.12) x NOVANA cover | `frc_dir`, `sr260_fig512`; 06, 09 | `riverside_curve.csv` |
| `11_reference_windows.py` | modelled flowering windows of the composition's species on DK_ID111 weather 2016-2025, no window rules | `era5_pre_dir`; 06, 07; phenology models | `reference_windows.csv` |
| `12_garden_park.py` | garden and park taxa: Baldock et al. 2019 counts x Tew et al. 2021 sugar; FRC species or named pseudo-species with a phenology carrier | `tew_baldock_dir`, `frc_dir`; 11 | `garden_park_taxa.csv`, `garden_park_comp.json` |
| `13_danish_habitats.py` | forest 3-5, hedge 32, woody 94-98, garden 34, park 35 and 84-93, riverside 29, permanent set-aside 24, NOVANA 77-82, leys 42 and 99; writes the composition file and the production table | `frc_dir`, `efsa_flowering_survey`; 06, 07, 09, 10, 12 | `<output_dir>/habitats/habitat_stacks_DK.csv`; `production_habitats.csv`, `habitats_report.csv`, `habitats_gaps.csv` |
| `14_grass_pollen.py` | pollen 0 for Lolium perenne and Holcus lanatus (grasses whose genus is not in the FRC lookup) | 13 | `<output_dir>/production/species_production.csv` |
| `15_composition_report.py` | composition report, one row per curve and species (source of the curve, floral units, per-unit amounts, FRC cover and density); used by the paper tables and as the species set of the phenology model fit | 01, 07, 13 | `composition_report.csv` |

`extensive_pasture_shares.py` (not a chain step) computes the shares of the extensive-pasture curve 82 that step 13
uses as constants (low-yield permanent grass of LPIS 2024 within each protected nature type): keys `lpis_fields`,
`protected_nature`; needs geopandas.

Which curve each landscape polygon uses (forest by leaf type, woody habitat types, green-share bins of dense
built-up land, crop mapping) is set by the landscape pipeline and `data/crops/DK_crop_pn_mapping.csv`, not here.

Each script's docstring gives the method and the literature values it uses. Step 01 copies the curves of the ALMaSS
file it does not rebuild and steps 03-07 and 13 change only the
curves they name; the composition file is re-written in step 13 (curves sorted, species by decreasing floral units;
the per-unit columns are for reference, the generator reads species id and floral units).

## Flower longevity (`build/longevity/`)

`build_longevity.py`: single-flower longevity per species and crop from the Filipiak et al. 2022 database (species
median, else genus, family or overall median; family via the FRC lookup, the database or the GBIF backbone API).
Reads `filipiak_db`, `frc_dir`, the production table of habitats step 13 (`production_habitats.csv`, before step 14:
Lolium perenne and Holcus lanatus still give pollen there and so have a row) and the composition of step 13.
Writes `<output_dir>/longevity/flower_longevity.csv` (licence CC BY 4.0, as the database). The crop rows give
the `longevity` column of `data/crops/DK_crop_pn_curves.csv`.

## Flowering-window rules (`build/window_rules/`)

| Step | Does | Reads | Writes |
|---|---|---|---|
| `01_inat_flowering.py` | DOY percentiles of Danish iNaturalist flowering observations per modelled species (live API) | model registry; habitats 01 | `inat_dk_flowering.csv` |
| `02_model_vs_inat.py` | median modelled start/end (habitats step 11) against iNat p10/p90/p95, species with >= 30 observations | habitats 11; 01 | `model_vs_inat.csv` |
| `03_window_rules.py` | per-species corrections: iNat durations, fixed starts, citizen-science shifts, Ribes offsets, minimum spring windows of woody species | 01, 02; composition and production (habitats 13-14) | `<output_dir>/phenology/window_rules.csv` |

## Crop flower curves (`data/crops/`, no script)

`DK_crop_pn_curves.csv` and `DK_crop_pn_mapping.csv` are hand-set parameter tables: the values and their sources are
in the header comments of the files. The degree-day columns `dd_bbch60/65/69` were fitted to C2D2 crop phenology
observations and ERA5-Land with the ALMaSS script `VegGrowth/tests/bbch_flowering_fit.py` (ALMaSS repository); the
`longevity` column is the crop rows of `build/longevity`.

## Weather files (`build/weather/`)

`fetch_almass_weather.py` writes one ALMaSS weather file `<landscape>_era5.pre` (format version 3, 15 columns, hourly,
365-day years, true solar time) per landscape from ERA5-Land point time series at the land centre of the landscape
(nearest ERA5-Land cell with data; ERA5 single levels at 0.25 deg for landscapes without an ERA5-Land cell nearby).
`almass_flower/era5_timeseries.py` is the Copernicus Climate Data Store point fetcher it uses. Needs the `cdsapi` and
`pyarrow` packages and a CDS account: put your own `url` and `key` in `~/.cdsapirc` (never in the repository).
Config keys: `landscape_dir` (polygon files `<landscape>_polyref.txt` and maps `<landscape>.lsb.gz`), `era5_pre_dir`
(output), `era5_cache` (downloaded cells). The Danish landscapes (2016-2025):

```
python build/weather/fetch_almass_weather.py --start 2016 --end 2025 --workers 16
# small islands without an ERA5-Land cell within reach: ERA5 single levels
python build/weather/fetch_almass_weather.py --start 2016 --end 2025 --ring-km 60 --sl-beyond-km 30 \
    --only DK_ID476 DK_ID477 DK_ID491 DK_ID492 DK_ID525 DK_ID526 DK_ID543 DK_ID544 DK_ID545
python build/weather/fetch_almass_weather.py --start 2016 --end 2025 --verify
```

The output folder gets `weather_manifest.csv` (weather point, ERA5 cell, distance, solar-time offset per landscape).

## Reproduction

A full rebuild from the sources (habitats 01-15, longevity, window rules 02-03) gives files byte-identical to
`data/habitats/habitat_stacks_DK.csv`, `data/production/species_production.csv`,
`data/longevity/flower_longevity.csv` and `data/phenology/window_rules.csv`, with two conditions:

* Window rules: step 01 queries the live iNaturalist API. With the iNaturalist table used for `data/` (10,323
  flowering observations) the rules are identical; a new query returns the observations added since (10,741 in
  November 2026) and gave 109 instead of 108 rules (4 added, 3 dropped, 3 durations changed).
* Longevity: the family of genera missing from the FRC lookup and the database comes from the GBIF API (needs
  internet).

The composition report of step 15 equals the report used for the paper in every value; it differs only in the
wording of the `source` text of 57 curves and in line ends (LF instead of CRLF).

Not rebuilt by a script: `data/crops/` (hand-set). The weather script reproduced the published DK_ID300 file
byte for byte from the cached ERA5-Land cell; the published Danish files were made in several runs (main run, then
the islands, see above); a from-scratch run of all landscapes has not been compared file by file.
