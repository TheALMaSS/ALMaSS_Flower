# Config keys used by phenology/scripts

Keys of this pipeline (all listed in `config.example.yaml`):

```yaml
# --- Flowering phenology (phenology/scripts) ---
frc_data_root:                      # FRC (Floral Resource Calculator) data set root, holding Data_behind/ and Floral_resource_calculator_voila/Data/Input_data/
weather_era5land_hourly_dir:  # hourly ERA5-Land per 0.1-degree observation cell, <lon>_<lat>.parquet (written by 02_fetch_weather.py, ~200 GB)
weather_daily_dir:            # daily aggregates of the same cells (written by 03_build_features.py)
```

Existing keys that the phenology scripts also use:

| key | used by | meaning there |
|---|---|---|
| `work_dir` | all steps | intermediate files go to `<work_dir>/phenology/` (features, tables, LSTM predictions, refitted models) |
| `work_dir` (13) | 13 | default species set: `<work_dir>/habitats/composition_report.csv` (written by `build/habitats/15_composition_report.py`) |
| `era5_pre_dir` | 11, 15 | ALMaSS weather files: 11 reads `DK_ID300_era5.pre` (or `--pre`), 15 samples `*_era5.pre` (or `--pre-dir`) |

The CDS API credentials for step 02 are not config keys. `cdsapi` reads them from `~/.cdsapirc` or from the
environment variables `CDSAPI_URL` and `CDSAPI_KEY`.
