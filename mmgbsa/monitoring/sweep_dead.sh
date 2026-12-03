#!/bin/bash
BASE="/mnt/c/Users/ATUL SUNDAR/hanta_vina_project/mmgbsa_run"
cd "$BASE"

declare -A ALIVE
for p in $(pgrep -f "sander -O"); do
  cwd=$(readlink -f /proc/$p/cwd 2>/dev/null)
  ALIVE[$(basename "$cwd")]=1
done

while IFS=, read -r ligand smiles net_charge pose_file; do
  d="$BASE/$ligand"
  [ -f "$d/FINAL_RESULTS_MMPBSA.dat" ] && continue
  if [ -n "${ALIVE[$ligand]}" ]; then
    continue
  fi
  # not complete, no live process -- check if it's waiting to be dispatched (no dir yet)
  # or genuinely stuck mid-pipeline
  if [ ! -d "$d" ]; then
    echo "$ligand: NOT_YET_STARTED (ok, still queued)"
    continue
  fi
  if [ -f "$d/min.out" ] || [ -f "$d/md.out" ]; then
    newest=$(find "$d" -type f -printf '%T@ %p\n' 2>/dev/null | sort -rn | head -1)
    echo "$ligand: NO_LIVE_PROCESS_BUT_STARTED -- newest file: $newest"
  else
    echo "$ligand: NOT_YET_STARTED (ok, still queued, dir exists from earlier attempt)"
  fi
done < <(tail -n +2 job_queue.csv)
