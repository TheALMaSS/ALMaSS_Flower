# Flowering phenology

This folder holds the flowering-phenology models of the flower resource model and the code that fitted them.
Each species has its own start-of-flowering (BBCH 60) model and end-of-flowering model, and both run on an ALMaSS
weather file. The method is described in Section 3 of the paper, and the evaluation in Sections 5.1 and 5.2.

- `models/`: the fitted models, one `<species_id>.joblib` per species (225 species), plus `phenology_registry.csv`,
  which lists the start and end method of each species and their main parameters.
- `scripts/`: the pipeline that built the models.

## How the generator uses the models

`almass_flower/generator.py` puts `phenology/scripts` on `sys.path`, imports `phen_models` and reads the weather
with `phen_models.Wx(<landscape>_era5.pre)`. It then loads `models/<species_id>.joblib` with joblib. Each file is a
dict with these keys: `start`, `end`, `start_method`, `end_method`, `cap_end_doy`, `species_id` and `species`. For
each weather year `y`:

```python
start = m["start"].predict(wx, y)                    # day of year
duration = m["end"].predict(wx, y, round(start))     # days
end = min(start + duration, m["cap_end_doy"])
```

The models are pickled against the module `phen_models`, so its name, its class names and their attributes must
not change. `phen_models` imports the feature code of steps 03, 04, 06 and 07 by file name. A model therefore
computes its inputs in simulation exactly as it did in training. Inference with an LSTM model needs `torch`.

## The method

All models are fitted per species, and observations are never pooled across species. The candidate methods are
scored on the same ten folds of each species' data.

- **Start**: thermal time (the FRC form, with the base temperature chosen per species), ridge regression on
  calendar-anchored weather features, an elastic net on seasonal weather metrics, and an LSTM on 21 daily weather
  series (mini-batches of 64). Each species with at least 5 start records gets the method with the lowest
  out-of-fold RMSE. Species with fewer records keep FRC's published thermal-time start model.
- **End**: every end method predicts the duration, and the end is the start plus the duration. The methods are a
  thermal floor (thermal time plus a minimum ageing rate, so flowering always ends), ridge regression on
  start-anchored weather, the seasonal elastic net, the LSTM on the 90 days after the start, and a regression on the
  mean temperature of the 30 days after the start ("bounded"). Regression predictions are clamped to
  [1, 1.2 × the longest observed duration]. A method that fails to end in any site-year is not eligible. Each
  species with at least 5 start–end pairs gets the eligible method with the lowest RMSE. The others (121 species)
  use the thermal floor with Tbase 10 °C, Dmax = 1.5 × their median duration, and k fitted from their own pairs.
- **Final models**: the chosen methods are refitted on all of each species' data. The per-species overrides, the
  end cap (DOY 365, and DOY 291 for *Lamium album*) and the reasons for both are written at the top of
  `13_fit_final_models.py`.

## Steps

Run the scripts from the repository root with the package installed (`pip install -e .`). Set the paths in
`config.yaml`. Intermediate files go to `<work_dir>/phenology/` (`features/`, `tables/`, `lstm_start/`,
`lstm_end/`, `models/`). Nothing is written inside the repository. The config keys are explained in
`CONFIG_KEYS.md`, and the external data in `SOURCES.md`.

| Step | Script | Does | Config keys |
|---|---|---|---|
| 1 | `01_species_tiers.py` | species in scope (247), record counts, FRC parameters, tier | frc_data_root, work_dir |
| 2 | `02_fetch_weather.py` | hourly ERA5-Land for every 0.1° cell with observations (CDS API, several hours; uses `almass_flower/era5_timeseries.py`) | frc_data_root, weather_era5land_hourly_dir, work_dir |
| 3 | `03_build_features.py` | daily weather store, and start-anchored features of every start–end pair | frc_data_root, weather_era5land_hourly_dir, weather_daily_dir, work_dir |
| 4 | `04_build_start_features.py` | calendar-anchored start features (species with ≥ 5 start records) | frc_data_root, weather_daily_dir, work_dir |
| 5 | `05_consolidate_weather.py` | one daily temperature table for the thermal models | frc_data_root, weather_daily_dir, work_dir |
| 6 | `06_build_seasonal_features.py` (then `--stage end`) | seasonal elastic-net features; `--stage end` also writes the pair table `end_pairs.parquet` | frc_data_root, weather_daily_dir, work_dir |
| 7 | `07_build_lstm_sequences.py` (then `--stage end`) | LSTM input sequences | weather_era5land_hourly_dir, work_dir |
| 8 | `08_lstm_cv.py --stage start\|end`, then `--collect` | out-of-fold LSTM predictions (heavy: Slurm template `submit_lstm_cv.sh`, GPU optional) | work_dir |
| 9 | `09_start_models.py` | scores every start method; `start_best_models.csv`, out-of-fold starts | work_dir |
| 10 | `10_end_models.py` | scores every end method, from the observed and from the predicted start | frc_data_root, work_dir |
| 11 | `11_end_fallback.py` | thermal-floor fallback for species with < 5 pairs; FRC end model on Danish weather | frc_data_root, era5_pre_dir, work_dir |
| 12 | `12_species_tables.py` | per-species scorecards and chosen methods (`start_species_table.csv`, `end_species_table.csv`) | work_dir |
| 13 | `13_fit_final_models.py --part core`, `--part lstm --stage start`, `--part lstm --stage end`, `--part assemble` | final all-data models and registry | frc_data_root, work_dir, output_dir |
| 14 | `14_termination_check.py --tier 3 --min-tested 1` | evaluation: share of site-years in which FRC's end model never ends | frc_data_root, work_dir |
| 15 | `15_alternative_models_dk.py --timing <check_species_timing.csv>` | the alternatives behind the per-species overrides, run on Danish weather | frc_data_root, era5_pre_dir, work_dir |

Notes:

- Steps 3 to 7 read the daily or hourly store that steps 2 and 3 write. Step 5 needs the output of step 4. Step 7
  needs the output of step 6.
- Step 13 takes its species from the habitat composition report of `build/habitats/15_composition_report.py` (option
  `--species-from`, default `<work_dir>/habitats/composition_report.csv`).
- Step 15 reads the timing check of the generated flower tables (`check_species_timing.csv` of
  `python -m almass_flower.checks`). It also reads a folder of ALMaSS weather files (`--pre-dir`, default
  `era5_pre_dir`).
- The tables behind Fig. 3a–c are `start_model_comparison.csv`, `start_best_models.csv`,
  `end_model_comparison.csv` and `end_best_models.csv`, `start_species_table.csv` and `end_species_table.csv`,
  and `frc_dk_termination.csv` and `end_fallback_params.csv`.
- `thermal_start.py`, `thermal_end.py`, `phen_models.py` and `phen_paths.py` are modules
  that the steps import.

## Refitting the models

1. Run steps 1 to 12 in order (step 8 on a cluster).
2. Run step 13: `--part core`, then `--part lstm --stage start` and `--part lstm --stage end` (resumable; use
   `--device cuda` for the large species), then `--part assemble`.
3. Copy `<work_dir>/phenology/models/*.joblib` and `phenology_registry.csv` into `phenology/models/` to use the new
   models in the generator.

Seeds are fixed, so a refit reproduces the shipped models up to differences in library versions and hardware (CPU
or GPU). The species set comes from the composition report given to step 13. If that report has changed since the
shipped fit, the refit can contain a few more or fewer species.
