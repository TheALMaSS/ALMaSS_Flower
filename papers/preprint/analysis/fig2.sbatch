#!/bin/bash
# Fig. 2 data (species -> habitat curve -> field, DK_ID300, weather year 2021; field panels from run FLW/S1_s1).
#   ./submit.sh analysis/fig2.sbatch
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 03:00:00
#SBATCH -J flower_fig2
set -euo pipefail
${PY_ACTIVATE:+eval "$PY_ACTIVATE"}
A=$PREPRINT_DIR/analysis
python "$A/make_fig2_data.py" "$WS/runs/FLW/S1_s1" "$FLOWER_TABLES_DIR/flower_resource_DK_ID300.csv" \
  "$ERA5_PRE_DIR/DK_ID300_era5.pre" "$RESULTS/fig2"
