# External data used by the phenology pipeline

None of these data are in the repository. The scripts read them from the paths in `config.yaml` (see
`CONFIG_KEYS.md`).

| Name | What it is | Where to get it | Licence |
|---|---|---|---|
| FRC flowering observations: `Data_behind/gdd_bbch60_era5.parquet` | 5,469,102 start-of-flowering (BBCH 60) records (species, site, year, day, source), compiled for the Floral Resource Calculator (FRC) of the Better-B project from PEP725, DWD, CNC, UJ surveys and other sources | from the FRC authors (Better-B project); key `frc_data_root` | not stated. The original sources keep their own terms (PEP725 data, for example, are under the PEP725 data policy). To be confirmed with the FRC authors (the paper's Section 3.1 also has a TODO here) |
| FRC start–end pairs: `Data_behind/flowering_duration_gdd_era5.parquet` | 362,998 site-years with a start (BBCH 60) and an end (BBCH 69) record | as above | as above |
| FRC phenology models: `Floral_resource_calculator_voila/Data/Input_data/FRC_phenology_input_era5.csv` | FRC's fitted thermal-time parameters (SGDD, Tbase_start, EGDD_duration, Tbase_end, Tupper_end), published errors and reliability labels per species | as above | as above |
| FRC species lookup: `Floral_resource_calculator_voila/Data/Input_data/species_lookup.csv` | FRC species ID → name, genus, family | as above | as above |
| ERA5-Land hourly time series (`reanalysis-era5-land-timeseries`) | hourly 2 m temperature, dewpoint, precipitation, radiation, snow depth, soil temperature and moisture, and wind, for each 0.1° cell with an observation, 1950–2026 (Muñoz-Sabater et al. 2021, Earth Syst. Sci. Data 13: 4349–4383) | Copernicus Climate Data Store, https://cds.climate.copernicus.eu (free account; fetched by `02_fetch_weather.py`) | the licence on the CDS dataset page (Copernicus licence, attribution required) |
| ALMaSS weather files `<landscape>_era5.pre` | hourly ERA5-Land for Danish landscapes in the 15-column ALMaSS format (used by steps 11 and 15, and by the generator) | made by the repository's weather build (`build/`); derived from ERA5-Land | as ERA5-Land |
| Danish timing check `check_species_timing.csv` (step 15 only) | modelled and observed flowering windows per species on Danish landscapes | written by `python -m almass_flower.checks` | own output |
| Habitat composition report `composition_report.csv` (step 13 only; sets the species) | species of the Danish habitat compositions | written by `build/habitats/15_composition_report.py` | own output |
