#!/bin/bash
# One ALMaSS run per array task. LIST (relative to $WS) holds one run per line:
#   run_dir landscape seed years guard override(-|file)
# All runs are without animals and use the flower-output binary ($WS/build_flower). The run folder is
# $WS/runs/<run_dir>; its run.cfg is template.cfg with the line's values plus the override file.
# A run whose exit.txt is 0 is skipped, so a list can be resubmitted.
#   LIST=lists/landscape_only.txt ./submit.sh runs/run_almass.sbatch --array=1-97 --cpus-per-task=16
#   LIST=lists/flower_number.txt  ./submit.sh runs/run_almass.sbatch --array=1-5 --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -t 1-00:00:00
#SBATCH -J flower_run
W=$WS
read -r RUN ID SEED YEARS GUARD OVR <<< "$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$W/$LIST")"
D=$W/runs/$RUN; mkdir -p "$D"; cd "$D" || exit 1
[ "$(cat exit.txt 2>/dev/null)" = 0 ] && exit 0
ln -sfn "$W/inputs/DK" DK; ln -sfn "$W/LS" LS
for f in "$W"/inputs/*.prb; do ln -sfn "$f" .; done
sed -e "s|@ID@|$ID|g" -e "s|@SEED@|$SEED|" -e "s|@YEARS@|$YEARS|" -e "s|@GUARD@|$GUARD|" "$W/template.cfg" > run.cfg
[ "$OVR" != "-" ] && { echo "# overrides from $OVR"; cat "$W/$OVR"; } >> run.cfg
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_PROC_BIND=close
start=$(date +%s)
"$W/build_flower/almass_cmd" run.cfg ErrorFile.txt > run.log 2>&1
rc=$?; echo $rc > exit.txt
echo "$RUN $ID seed $SEED threads $SLURM_CPUS_PER_TASK exit $rc seconds $(( $(date +%s) - start )) node $(hostname)" \
  >> "$W/runs/status.txt"
exit $rc
