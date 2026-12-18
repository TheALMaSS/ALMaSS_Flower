#!/usr/bin/env bash
# Slurm template: habitat flower resource tables for all Danish landscapes (array job), then the check (a second job
# that starts when the array has finished). Replace <ACCOUNT> and <PARTITION>, set up the Python environment below,
# and submit from the repository root:
#   jid=$(sbatch --parsable workflows/denmark/denmark.sbatch)
#   sbatch --dependency=afterok:$jid --cpus-per-task=16 --mem=64G --time=03:00:00 \
#          --account=<ACCOUNT> --partition=<PARTITION> --wrap "workflows/denmark/run_denmark.sh --check-only"
# With 653 landscapes and 33 array tasks each task makes about 20 tables (about 35 s each).
#SBATCH --job-name=flower_dk
#SBATCH --account=<ACCOUNT>
#SBATCH --partition=<PARTITION>
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --array=0-32
#SBATCH --output=flower_dk_%A_%a.out
set -euo pipefail
# environment, e.g.: source ~/miniforge3/etc/profile.d/conda.sh; conda activate almass_flower
workflows/denmark/run_denmark.sh --task "$SLURM_ARRAY_TASK_ID" --tasks "$SLURM_ARRAY_TASK_COUNT"
