# Paths and Slurm settings for the shell and Slurm scripts of the preprint.
# Copy to env.sh (same folder; env.sh is not part of the repository) and edit. submit.sh and setup_workspace.sh source
# it; Slurm jobs receive the variables through --export=ALL. The Python scripts that run on a desktop read the same
# folders from config.yaml (see CONFIG_KEYS.md): keep WS = runs_dir and RESULTS = results_dir.

# Slurm account and partition(s), given to sbatch by submit.sh
ACCOUNT="<account>"
PARTITION="<partition>"

# Run workspace: ALMaSS binaries, inputs, landscape links, run lists and the run folders (config key runs_dir)
WS="<path>/preprint_runs"
# Analysis results, one folder per step (config key results_dir)
RESULTS="<path>/preprint_results"

# ALMaSS source: a checkout of https://github.com/TheALMaSS/ALMaSS_pub at the commit given in README.md
# (build_almass.sbatch; config key almass_source_dir)
ALMASS_SRC="<path>/ALMaSS_pub"
# ALMaSS inputs: a checkout of https://github.com/TheALMaSS/ALMaSS_working_dir at the commit given in README.md: DK/ and
# the probe files *.prb (config key almass_inputs_dir)
ALMASS_INPUTS="<path>/ALMaSS_working_dir"

# Danish landscapes, landscape version 2026.02 (config keys landscape_dir, flower_tables_dir, era5_pre_dir)
LANDSCAPE_DIR="<path>/2026.02/part3"          # <ID>.lsb.gz, .lse, .lss, .lsa, <ID>_polyref.txt, <ID>_farmref.txt
FLOWER_TABLES_DIR="<path>/2026.02/flower"     # flower_resource_<ID>.csv and flower_resource_<ID>_windows.csv
ERA5_PRE_DIR="<path>/2026.02/weather"         # <ID>_era5.pre

# Composition report of the habitat curves, written by the habitat-stack build of phenology/ (config key
# habitat_stacks_report)
HABITAT_STACKS_REPORT="<work_dir>/habitats/composition_report.csv"
# Danish iNaturalist flowering percentiles per species, written by build/window_rules/01_inat_flowering.py (config key inat_dk_flowering)
INAT_DK_FLOWERING="<path>/inat_dk_flowering.csv"

# Command that makes the Python environment available in a job (numpy, pandas, scipy, scikit-learn, joblib,
# matplotlib; torch for the LSTM phenology models), e.g. "source ~/miniforge3/etc/profile.d/conda.sh; conda activate flower"
PY_ACTIVATE=""
# Command that makes cmake and a C++ compiler with OpenMP available for the ALMaSS build
BUILD_ACTIVATE=""

# Repository root and this folder (derived; no need to edit)
PREPRINT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$PREPRINT_DIR/../.." && pwd)"
export PYTHONPATH="$REPO${PYTHONPATH:+:$PYTHONPATH}"
export ACCOUNT PARTITION WS RESULTS ALMASS_SRC ALMASS_INPUTS LANDSCAPE_DIR FLOWER_TABLES_DIR ERA5_PRE_DIR \
       HABITAT_STACKS_REPORT INAT_DK_FLOWERING PY_ACTIVATE BUILD_ACTIVATE PREPRINT_DIR REPO
