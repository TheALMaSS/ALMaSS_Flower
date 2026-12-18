#!/bin/bash
# Supply analyses of the runs: R1 (31 stratified landscapes; Sections 7.2-7.4, Fig. 4, Tables 9-10) and FLW (DK_ID300,
# scenarios S1-S4; Section 7.5, Table 11, Fig. 6).
# Run after the landscape_only.txt runs.
#   ./submit.sh analysis/stage1.sbatch
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 06:00:00
#SBATCH -J flower_stage1
set -euo pipefail
${PY_ACTIVATE:+eval "$PY_ACTIVATE"}
A=$PREPRINT_DIR/analysis; N=${SLURM_CPUS_PER_TASK:-16}
python "$A/r1_aggregate.py" --work "$WS" --out "$RESULTS/r1" --set R1 --procs "$N"
python "$A/r1_summarise.py" --agg "$RESULTS/r1" --out "$RESULTS/r1_summary"
python "$A/flw_compare.py" "$WS" "$RESULTS/r1/landscape_area.csv" DK_ID300 "$RESULTS/flw"
echo done
