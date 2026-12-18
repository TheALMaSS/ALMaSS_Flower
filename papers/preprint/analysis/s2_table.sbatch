#!/bin/bash
# Scenario S2 habitat table for DK_ID300 (one degree-day rule for all species), read by the S2 runs through
# $WS/LS/flower_resource_S2_DK_ID300.csv (ovr/SCEN/S2.cfg). Run before the FLW runs.
#   ./submit.sh analysis/s2_table.sbatch
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -J flower_s2_table
set -euo pipefail
${PY_ACTIVATE:+eval "$PY_ACTIVATE"}
mkdir -p "$WS/scenarios"
python "$PREPRINT_DIR/analysis/make_s2_table.py" --era5 "$ERA5_PRE_DIR/DK_ID300_era5.pre" \
  --out "$WS/scenarios/flower_resource_S2_DK_ID300.csv" --windows-out "$WS/scenarios/s2_windows_DK_ID300.csv"
ls -la "$WS/scenarios"
