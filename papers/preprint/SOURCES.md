# Third-party code and data needed to reproduce the preprint

None of these is in this folder. Check the provider's terms before redistributing.

| Name | What | Where | Licence |
|---|---|---|---|
| ALMaSS | Simulation code, commit `7f219990f` (runs: `2b8d86e21`) | https://github.com/TheALMaSS/ALMaSS_pub | see the repository |
| ALMaSS working directory | `DK/` (crop management plans, rotations of the 2026.02 farm classification, growth curves, crop flower curves and mapping) and probe files `*.prb`; as in the internal commit `6f4ebb6` | https://github.com/TheALMaSS/ALMaSS_working_dir | CC BY 4.0 |
| Danish ALMaSS landscapes, version 2026.02 | 653 landscapes (map, polygon and farm files, elevation/slope/aspect), weather files `<ID>_era5.pre`, habitat flower tables `flower_resource_<ID>.csv` and windows files (tables made with `almass_flower.generator`) | Zenodo, https://doi.org/10.5281/zenodo.24845879 | CC BY 4.0 |
| ERA5-Land | Hourly weather behind the `.pre` files (Muñoz-Sabater et al. 2021) | Copernicus Climate Change Service, Climate Data Store | Copernicus licence (attribution) |
| Habitat composition report | `composition_report.csv` (per curve and species: source, floral-unit density, per-flower amounts) | made by the habitat-stack build (`build/habitats/`) from the Floral Resource Calculator data (Ziółkowska et al., submitted; FRC Tool v1.0.1, https://doi.org/10.5281/zenodo.22643446), NOVANA vegetation records (Naturdatabasen, GBIF dataset 67fabcac-a638-40a6-9bea-aeca8aced9f1) and published garden and grassland surveys | FRC: MIT (Zenodo record); NOVANA: CC BY 4.0; surveys: as published |
| Phenology model tables | `start_species_table.csv`, `end_species_table.csv`, `start_best_models.csv`, `end_best_models.csv`, `end_fallback_params.csv`, `frc_dk_termination.csv` | phenology pipeline of this repository (`phenology/`), run on the FRC flowering records and ERA5-Land | records: providers' terms |
| Danish iNaturalist flowering records | `inat_dk_flowering.csv` (per species: number of Danish records annotated as flowering, 10th/50th/90th percentile day of year) | iNaturalist API, made by `build/window_rules/01_inat_flowering.py` | observations CC0, CC BY or CC BY-NC (per observer) |
| Software | Python packages numpy, pandas, scipy, scikit-learn, joblib, matplotlib (torch for the LSTM phenology models); cmake and a C++ compiler with OpenMP | public package repositories | open-source licences |
