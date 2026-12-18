# Data sources

## Data in this repository

| File | Built by | From | Licence |
|---|---|---|---|
| `data/habitats/habitat_stacks_DK.csv` | `build/habitats/` (steps 01-13) | Floral Resource Calculator habitat compositions (Better-B), the earlier ALMaSS Danish compositions, NOVANA plots (Naturdatabasen), garden and park counts (Baldock et al. 2019; Tew et al. 2021), Timberlake et al. 2019, Danish forest statistics and other published values | CC BY 4.0 (`data/LICENSE.md`); cite the Floral Resource Calculator (Ziółkowska et al., submitted; FRC Tool v1.0.1, https://doi.org/10.5281/zenodo.22643446) and the sources below |
| `data/production/species_production.csv` | `build/habitats/` (steps 02, 05, 06, 13, 14) | Floral Resource Calculator production values (Filipiak et al. 2022), Better-B pollen preference scores, Baude et al. 2025 pollen values, Tew et al. 2021 | CC BY 4.0 (`data/LICENSE.md`); cite the Floral Resource Calculator (Ziółkowska et al., submitted; FRC Tool v1.0.1, https://doi.org/10.5281/zenodo.22643446) and the sources below |
| `data/longevity/flower_longevity.csv` | `build/longevity/` | flower longevity column of the Filipiak et al. 2022 database | CC BY 4.0; cite Filipiak et al. 2022 (`data/longevity/LICENSE.md`) |
| `data/phenology/window_rules.csv` | `build/window_rules/` | the phenology models of this repository compared with Danish iNaturalist flowering records | CC BY 4.0 |
| `data/crops/DK_crop_pn_curves.csv` | set by hand; BBCH thresholds fitted to C2D2 | values cited in the comment lines of the file; BBCH 60/65/69 degree-days fitted to the C2D2 crop development database (https://doi.org/10.5281/zenodo.8393135) and ERA5-Land | CC BY-SA 4.0, as C2D2 |
| `data/crops/DK_crop_pn_mapping.csv` | set by hand | values cited in the comment lines of the file | CC BY 4.0 |
| `phenology/models/` | `phenology/scripts/` (step 13) | fitted on the FRC flowering observations and ERA5-Land weather | CC BY 4.0 |

## Data not in this repository

The scripts read third-party data from the paths in `config.yaml` (`config.example.yaml` lists every key). Each
folder lists the sources it needs, what they are, where to get them and their licences:

- `phenology/SOURCES.md`: flowering observations and fitted models of the Floral Resource Calculator, ERA5-Land hourly
  weather.
- `build/SOURCES.md`: Floral Resource Calculator input data, ALMaSS composition files, Timberlake et al. 2019, pollen
  preference scores, Baude et al. 2025, Naturdatabasen (NOVANA), DCE report 260, Tew et al. 2021 / Baldock et al.
  2019, the Danish flowering survey, LPIS fields, protected nature types, Filipiak et al. 2022, iNaturalist and GBIF
  APIs, ERA5-Land and ERA5.
- `papers/preprint/SOURCES.md`: ALMaSS code and Danish inputs, the Danish landscapes 2026.02.

ERA5-Land weather (Copernicus Climate Change Service) is used under the Copernicus licence; the ALMaSS weather files
and the habitat tables of the 653 Danish landscapes are published with the landscapes on Zenodo.
