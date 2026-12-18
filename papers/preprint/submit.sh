#!/bin/bash
# Submit one of the Slurm scripts of this folder with the account, partition, log folder and paths of env.sh.
#   ./submit.sh SCRIPT [sbatch options ...]
# Variables a script needs (e.g. LIST for run_almass.sbatch) are given in the environment:
#   LIST=lists/landscape_only.txt ./submit.sh runs/run_almass.sbatch --array=1-247 --cpus-per-task=16
# Logs go to $WS/logs/<job name>_<job id>.out.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[ -f "$HERE/env.sh" ] || { echo "copy env.example.sh to env.sh and edit it" >&2; exit 1; }
source "$HERE/env.sh"
script=$1; shift
mkdir -p "$WS/logs"
sbatch --account="$ACCOUNT" --partition="$PARTITION" --output="$WS/logs/%x_%j.out" --export=ALL "$@" "$HERE/$script"
