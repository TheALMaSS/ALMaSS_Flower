# Config keys used by build/ and workflows/

Set them in `config.yaml` (see `config.example.yaml`); scripts read them with `almass_flower.config`. Only the keys
of the scripts you run are needed.

Keys introduced here:

| Key | Meaning | Used by |
|---|---|---|
| `frc_dir` | Floral Resource Calculator input-data folder (`Data/Input_data`: `species_lookup.csv`, `production_per_floral_unit.csv`, `floral_unit_density.csv`, `habitats/`) | habitats 01, 02, 05, 09, 10, 12, 13; longevity |
| `almass_habitat_stacks` | ALMaSS Danish habitat composition file `habitat_stacks.csv` (13-column layout) whose non-FRC curves step 01 copies | habitats 01 |
| `orgp_habitat_stacks` | ORGP 2024 ALMaSS composition file `habitat_stacks.csv` (14-column layout) holding the garden curve 34 (GARDEN_UKpub) | habitats 01 |
| `timberlake_xlsx` | Timberlake et al. 2019 flowering phenology workbook (`Timberlake_et_al_2019_Flowering_phenology_data.xlsx`) | habitats 01 |
| `pollen_scores_xlsx` | pollen preference score workbook (`SupplementaryMaterial_2_Pollen_preference_score_UPDATE.xlsx`, sheet "FINAL SCORE - bees") | habitats 02 |
| `uk_pollen` | UK pollen production dataset file `agriland_pollen_perspecies.txt` (Baude et al. 2025) | habitats 05 |
| `naturdata_dwca` | Naturdatabasen Darwin Core archive from GBIF (zip with `occurrence.txt`) | habitats 08 |
| `naturdata_plots` | Naturdata export of the NOVANA sample plots with their habitat type (CSV or xlsx; columns `AktID`, `Habitatnaturtype_kode`, `Habitatnaturtype_navn`) | habitats 09 |
| `sr260_fig512` | small CSV of DCE Scientific Report 260 Fig. 5.12 (columns `danish`, `species`, `abundance`, `group`), read from the figure by hand | habitats 10 |
| `tew_baldock_dir` | folder with the Tew et al. 2021 Dryad workbooks `Floral_abundance.xlsx`, `Nectar_sugar_per_taxon.xlsx`, `Site-level_Q2_Nine_land_uses.xlsx` | habitats 12 |
| `efsa_flowering_survey` | Danish EFSA 2019-20 flowering survey records with the ALMaSS polygon type of each record (`rpul_tole.csv`; columns `polygonID`, `vegetativeType`, `sampMatCode`, `abundanceClass`, `tole`) | habitats 13 |
| `lpis_fields` | Danish field map (LBST 'Marker') 2024, GeoPackage or shapefile with crop code `Afgkode` | habitats/extensive_pasture_shares.py |
| `protected_nature` | file geodatabase of the section-3 protected nature types (layer `BES_NATURTYPER`, column `Natyp_kode`) | habitats/extensive_pasture_shares.py |
| `filipiak_db` | Filipiak et al. 2022 phenology/pollen/nectar/sugar database CSV (Zenodo) | longevity |
| `era5_cache` | folder for the downloaded ERA5 point time series (one parquet file per grid cell, reused between runs) | weather |
| `r1_annual_by_source` | annual sugar and pollen supply by source on the paper landscapes (R1 runs; CSV with `Source`, `Sugar_mean`, `Pollen_mean`; made by the paper analysis) | workflows/sensitivity/supply_sensitivity.py |

Keys of `config.example.yaml` also used here: `era5_pre_dir` (weather files; habitats 11, workflows, weather output),
`landscape_dir` (polygon files; weather input, sensitivity), `output_dir` (final files: `habitats/`, `production/`,
`longevity/`, `phenology/`, `flower_tables/`, `sensitivity/`), `work_dir` (intermediate files: `habitats/`,
`window_rules/`, `longevity/`, `sensitivity/`).
