#!/bin/bash
# Open floral units per m2 of land in the five example landscapes (Section 7.3), from the flower_number.txt
# runs (per-polygon flower output) and the habitat tables.
#   ./submit.sh analysis/flower_number.sbatch
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -t 03:00:00
#SBATCH -J flower_flower_number
set -euo pipefail
${PY_ACTIVATE:+eval "$PY_ACTIVATE"}
python "$PREPRINT_DIR/analysis/flower_number.py" "$WS" "$RESULTS/flower_number" DK_ID300 DK_ID479 DK_ID018 DK_ID296 DK_ID648
