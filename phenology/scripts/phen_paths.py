"""Where the phenology pipeline reads its inputs and writes its intermediate files.

External data come from the repository configuration (``config.yaml``, see ``almass_flower/config.py``):

    frc_data_root                the FRC (Floral Resource Calculator) data set: Data_behind/ and
                                 Floral_resource_calculator_voila/Data/Input_data/
    weather_era5land_hourly_dir  hourly ERA5-Land, one parquet per 0.1-degree cell (written by 02)
    weather_daily_dir            daily aggregates of the same cells (written by 03)
    work_dir                     intermediate files; this pipeline uses <work_dir>/phenology/

Unset keys give placeholder paths, so importing this module (as phen_models does, through the feature
builders) never fails; a step that reads an unset path stops with a message naming the key.
"""

from __future__ import annotations

from almass_flower import config

FRC = config.path("frc_data_root")
GDD_START = FRC / "Data_behind" / "gdd_bbch60_era5.parquet"                 # BBCH 60 records
GDD_DUR = FRC / "Data_behind" / "flowering_duration_gdd_era5.parquet"       # start-end pairs
FRC_INPUT = (FRC / "Floral_resource_calculator_voila" / "Data" / "Input_data"
             / "FRC_phenology_input_era5.csv")                                # FRC's fitted models
SPECIES_LOOKUP = FRC / "Floral_resource_calculator_voila" / "Data" / "Input_data" / "species_lookup.csv"
FRC_PRODUCTION = (FRC / "Floral_resource_calculator_voila" / "Data" / "Input_data"
                  / "production_per_floral_unit.csv")                         # species names used here

HOURLY = config.path("weather_era5land_hourly_dir")
DAILY = config.path("weather_daily_dir")

WORK = config.path("work_dir") / "phenology"
FEATURES = WORK / "features"          # feature tables, LSTM sequences, consolidated weather
TABLES = WORK / "tables"              # scores, selections, fitted parameters
LSTM_START = WORK / "lstm_start"      # out-of-fold LSTM start predictions
LSTM_END = WORK / "lstm_end"          # out-of-fold LSTM end predictions
FITTED = WORK / "models"              # refitted models (copy to phenology/models to use them)

TIERS_CSV = TABLES / "species_tiers.csv"
