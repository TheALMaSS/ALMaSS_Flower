#!/bin/bash
# Danish timing check of the phenology models (Section 6.3, Fig. 3d-f): modelled windows of
# DK_ID300 against Danish iNaturalist flowering percentiles, and the mean start of all 653 landscapes against latitude.
# Reads the generator's windows files next to the habitat tables. Run after tables.sbatch (national_habitat.csv).
#   ./submit.sh analysis/timing.sbatch
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH -J flower_timing
set -euo pipefail
${PY_ACTIVATE:+eval "$PY_ACTIVATE"}
python "$PREPRINT_DIR/analysis/timing_check_dk.py" "$FLOWER_TABLES_DIR" "$INAT_DK_FLOWERING" \
  "$RESULTS/national/national_habitat.csv" "$RESULTS/timing"
