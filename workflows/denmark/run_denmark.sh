#!/usr/bin/env bash
# Habitat flower resource tables for all Danish landscapes: one run of almass_flower.generator per ALMaSS weather file
# <landscape>_era5.pre, writing flower_resource_<landscape>.csv and flower_resource_<landscape>_windows.csv. All
# other inputs are the repository defaults (data/, phenology/models). Resumable: a landscape whose table exists is
# skipped; each table is written to a .tmp file first. Run from the repository root.
#
# Usage
#   workflows/denmark/run_denmark.sh [--weather-dir DIR] [--out-dir DIR] [--task I --tasks N] [--check | --check-only]
#                                    [-- GENERATOR ARGS]
#     --weather-dir  folder of <landscape>_era5.pre (default: config key era5_pre_dir)
#     --out-dir      folder for the tables (default: <output_dir>/flower_tables)
#     --task/--tasks process only the landscapes with index % N == I (for Slurm arrays; default all)
#     --check        afterwards run python -m almass_flower.checks on the out-dir (use when all tasks are done)
#     --check-only   only the check
#     after --        extra arguments for almass_flower.generator (e.g. --shape 1.93 2.99, --window-rules FILE)
set -euo pipefail
cd "$(dirname "$0")/../.."
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

cfg() { python -c "from almass_flower import config; print(config.require('$1'))"; }
WX="" OUT="" TASK=0 TASKS=1 CHECK=0 TABLES=1 EXTRA=()
while [ $# -gt 0 ]; do
  case "$1" in
    --weather-dir) WX=$2; shift 2 ;;
    --out-dir) OUT=$2; shift 2 ;;
    --task) TASK=$2; shift 2 ;;
    --tasks) TASKS=$2; shift 2 ;;
    --check) CHECK=1; shift ;;
    --check-only) CHECK=1; TABLES=0; shift ;;
    --) shift; EXTRA=("$@"); break ;;
    *) echo "unknown argument $1" >&2; exit 2 ;;
  esac
done
[ -n "$WX" ] || WX=$(cfg era5_pre_dir)
[ -n "$OUT" ] || OUT=$(cfg output_dir)/flower_tables
mkdir -p "$OUT"

ALL=()
[ "$TABLES" = 0 ] || mapfile -t ALL < <(ls "$WX"/*_era5.pre | sort)
[ "$TABLES" = 0 ] || echo "weather files: ${#ALL[@]} in $WX; task $TASK of $TASKS; tables -> $OUT"
for ((i = 0; i < ${#ALL[@]}; i++)); do
  (( i % TASKS == TASK )) || continue
  pre=${ALL[$i]}; id=$(basename "$pre" _era5.pre)
  tab=$OUT/flower_resource_${id}.csv; win=$OUT/flower_resource_${id}_windows.csv
  if [ -s "$tab" ] && [ -s "$win" ]; then continue; fi
  python -m almass_flower.generator --era5 "$pre" --out "$OUT/flower_resource_${id}.tmp.csv" \
      --windows-out "$OUT/flower_resource_${id}_windows.tmp.csv" ${EXTRA[@]+"${EXTRA[@]}"}
  mv "$OUT/flower_resource_${id}_windows.tmp.csv" "$win"
  mv "$OUT/flower_resource_${id}.tmp.csv" "$tab"
  echo "done $id"
done

if [ "$CHECK" = 1 ]; then
  python -m almass_flower.checks --tables "$OUT"
fi
