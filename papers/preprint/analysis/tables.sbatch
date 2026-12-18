#!/bin/bash
# Products of the landscape files and habitat tables (no runs needed): habitat curve table (Table 5) and national
# habitat supply (Fig. 5). Run after setup_workspace.sh.
#   ./submit.sh analysis/tables.sbatch
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -t 04:00:00
#SBATCH -J flower_tables
set -euo pipefail
${PY_ACTIVATE:+eval "$PY_ACTIVATE"}
A=$PREPRINT_DIR/analysis; N=${SLURM_CPUS_PER_TASK:-16}
mkdir -p "$RESULTS"/{curves,national}
python "$A/table_curves.py" "$HABITAT_STACKS_REPORT" "$REPO/data/production/species_production.csv" \
  "$FLOWER_TABLES_DIR/flower_resource_DK_ID300.csv" "$LANDSCAPE_DIR" "$RESULTS/curves" > /dev/null
python "$A/national_habitat.py" --tables "$FLOWER_TABLES_DIR" --part3 "$LANDSCAPE_DIR" --out "$RESULTS/national" --procs "$N"
echo done
