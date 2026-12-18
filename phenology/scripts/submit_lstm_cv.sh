#!/bin/bash
# Slurm template: out-of-fold LSTM models (08_lstm_cv.py) on CPU nodes.
# Takes the SMALLEST units first and leaves units above --max-work to GPU jobs; units are
# shared through claim files, so any number of CPU and GPU jobs can run at once and every
# run is resumable. Run from the repository root:
#   sbatch --account=<ACCOUNT> phenology/scripts/submit_lstm_cv.sh                  # start
#   sbatch --account=<ACCOUNT> --export=ALL,STAGE=end phenology/scripts/submit_lstm_cv.sh
# A GPU job on the same pool (largest units first):
#   python phenology/scripts/08_lstm_cv.py --stage start --device cuda --order desc --workers 2
# When every unit is done: python phenology/scripts/08_lstm_cv.py --stage <stage> --collect
# Needs a Python environment with the repository installed (pip install -e .) and torch.
#SBATCH --job-name=lstm_cv
#SBATCH --partition=normal
#SBATCH --array=0-3
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=lstm_cv_%A_%a.log

export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
# 2e7 sequence-steps per epoch is about 1.75 h for one CPU core; larger units go to GPU jobs.
python phenology/scripts/08_lstm_cv.py --stage "${STAGE:-start}" --order asc --max-work 2e7 \
    --workers "$SLURM_CPUS_PER_TASK"
