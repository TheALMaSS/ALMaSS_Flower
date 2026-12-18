# ALMaSS_Flower

Flower resource model for [ALMaSS](https://github.com/TheALMaSS/ALMaSS_pub), the agent-based Animal, Landscape and
Man Simulation System. It gives, for every habitat and every day of a landscape's weather, the nectar, nectar sugar
and pollen per m², the pollen quality for three bees (honeybee, *Osmia bicornis*, *Bombus terrestris*) and the number
of open floral units per m². Flowering starts and ends follow per-species phenology models driven by daily weather;
amounts follow habitat species compositions and per-flower production values. Crops flower inside ALMaSS from the crop
flower curves in `data/crops/`.

## Contents

| Folder | |
|---|---|
| `almass_flower/` | Python package: the habitat table generator (`generator.py`), table checks (`checks.py`) and path configuration (`config.py`) |
| `phenology/` | flowering start and end models: fitting pipeline (`scripts/`) and the fitted models (`models/`) |
| `data/` | model inputs: habitat compositions, per-species production, flower longevity, flowering-window rules, crop flower curves and mapping |
| `build/` | scripts that build the inputs in `data/` and the ALMaSS weather files from their sources |
| `workflows/` | habitat tables for all Danish landscapes; sensitivity analysis |
| `papers/preprint/` | scripts behind the preprint (ALMaSS runs, analyses, figures) |
| `tests/` | tests of the generator |
| `docs/` | model description and data files |

## Installation

```
conda env create -f environment.yml
conda activate almass_flower
```

The fitted phenology models are pickled with scikit-learn 1.8.0; use that version.

## Quick start: one habitat table

```
python -m almass_flower.generator --era5 DK_ID300_era5.pre --out flower_resource_DK_ID300.csv
```

`--era5` is an ALMaSS weather file (ERA5-Land, hourly, 15-column format; see `build/weather/`). All other inputs
default to the files in `data/` and `phenology/models/`. In ALMaSS, set `MAP_FLOWER_RESOURCE_FILE` to the table and
`MAP_CROP_FLOWER_CURVES_FILE` / `MAP_CROP_FLOWER_MAPPING_FILE` to the files in `data/crops/`.

Check a folder of tables: `python -m almass_flower.checks --tables <folder>`.

## Configuration

Paths outside the repository (weather files, landscapes, source data, outputs) are read from `config.yaml` in the
repository root: copy `config.example.yaml` and set the keys a script needs. The table generator needs none.

## Data and licences

Code: BSD 3-Clause (`LICENSE`). Data in `data/` and the fitted models in `phenology/models/`: CC BY 4.0, except
`data/crops/DK_crop_pn_curves.csv`, which is CC BY-SA 4.0 because its BBCH thresholds are fitted to the C2D2 crop
development database; the sources to cite are listed in `data/LICENSE.md`. The source datasets the
build scripts read are not included; `DATA_SOURCES.md` lists each one, where to get it and its licence. ERA5-Land
weather is not included. Habitat tables for the 653 Danish landscapes are published with the landscapes on Zenodo.

## Citation

Duan X. The ALMaSS flower resource model (v1.0): daily nectar, sugar, pollen and pollen quality for habitats and
crops, driven by weather and farm management (preprint in preparation). See `CITATION.cff`.
