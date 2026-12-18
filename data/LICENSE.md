# Licence of the data and the fitted models

The code of this repository is under the BSD 3-Clause licence (`LICENSE`). All data files in `data/`, the fitted
phenology models in `phenology/models/` (with `phenology_registry.csv`) and the result summaries of the preprint in
`papers/preprint/results/` are under the Creative Commons Attribution
4.0 International licence (CC BY 4.0, https://creativecommons.org/licenses/by/4.0/): you may share and adapt them
for any purpose, provided you give credit.

One exception: `data/crops/DK_crop_pn_curves.csv` is under the Creative Commons Attribution-ShareAlike 4.0
International licence (CC BY-SA 4.0, https://creativecommons.org/licenses/by-sa/4.0/), because its BBCH flowering
thresholds (`dd_bbch60`, `dd_bbch65`, `dd_bbch69`) are fitted to the C2D2 crop development database, which is under
CC BY-SA 4.0. Adaptations of this file must be shared under the same licence.

Credit: cite this repository (`CITATION.cff`) and, for the files built from them, these sources:

| Files | Also cite |
|---|---|
| `data/habitats/habitat_stacks_DK.csv`, `data/production/species_production.csv` | the Floral Resource Calculator (below), whose habitat compositions and production values they are built from |
| `data/production/species_production.csv`, columns `qual_*` | the pollen preference scores of N. Capela: Capela N. (2025) Resource quality and forage selection, Better-B Deliverable D1.3; data: figshare, https://doi.org/10.6084/m9.figshare.29154506.v1 |
| `data/longevity/flower_longevity.csv` | Filipiak et al. (2022), see `data/longevity/LICENSE.md` |
| `data/crops/DK_crop_pn_curves.csv`, columns `dd_bbch60`, `dd_bbch65`, `dd_bbch69` (CC BY-SA 4.0) | fitted to the CropLife Europe Crop Development Database (C2D2) v2.0.0, https://doi.org/10.5281/zenodo.8393135 (CC BY-SA 4.0); Hughes G.O. et al. (2024) Integrated Environmental Assessment and Management 20(4): 1060-1074, https://doi.org/10.1002/ieam.4870; also ERA5-Land (Copernicus) |

Floral Resource Calculator: Ziółkowska E., Jachuła J., Filipiak Z. M., Walczyńska A., Sowa G., Mikołajczyk Ł., Filipiak M.
(2026) From plants to landscapes: a daily-resolution framework for modelling floral resource dynamics under land-use
and climate change, bioRxiv, https://doi.org/10.64898/2026.12.18.775263; and the tool with its input databases:
Ziółkowska E. (2026) Floral Resource Calculator (FRC Tool) v1.0.1, Zenodo, https://doi.org/10.5281/zenodo.22643446
(MIT licence). The files here were built
from a copy of the FRC input data of 3 September 2026, which matches v1.0.1 except that *Sambucus nigra* has no nectar
value and *Achillea millefolium* keeps an earlier floral unit with the same amounts per area.

The FRC-derived values and the pollen preference scores are distributed under CC BY 4.0 with the permission of
E. Ziółkowska and N. Capela. The other sources of each file are listed in `DATA_SOURCES.md`.

The flower habitat tables made from these files for the 653 Danish landscapes are distributed with the landscape
models ("ALMaSS landscape models of Denmark, version 2026.02", Zenodo), also under CC BY 4.0.
