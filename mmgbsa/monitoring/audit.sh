#!/bin/bash
BASE="/mnt/c/Users/ATUL SUNDAR/hanta_vina_project/mmgbsa_run"
cd "$BASE"
while IFS=, read -r ligand smiles net_charge pose_file; do
  d="$BASE/$ligand"
  if [ ! -d "$d" ]; then
    echo "$ligand: NOT_STARTED"
    continue
  fi
  if [ -f "$d/FINAL_RESULTS_MMPBSA.dat" ]; then
    echo "$ligand: COMPLETE"
    continue
  fi
  if [ -f "$d/mmpbsa.log" ]; then
    echo "$ligand: MMPBSA_RUNNING_OR_FAILED (check mmpbsa.log)"
    continue
  fi
  if [ -f "$d/md.out" ] && grep -q "A V E R A G E S" "$d/md.out" 2>/dev/null; then
    echo "$ligand: MD_DONE_AWAITING_SCORE"
    continue
  fi
  if [ -f "$d/md.out" ]; then
    laststep=$(grep -o "NSTEP =.*[0-9]" "$d/md.out" | tail -1)
    if grep -q "cannot be accomplished\|FATAL ERROR\|ERROR:" "$d/md.out" 2>/dev/null; then
      echo "$ligand: MD_CRASHED ($laststep) -- $(grep -m1 'cannot be accomplished\|FATAL ERROR\|ERROR:' "$d/md.out")"
    else
      echo "$ligand: MD_RUNNING ($laststep)"
    fi
    continue
  fi
  if [ -f "$d/min.out" ]; then
    echo "$ligand: MINIMIZING_OR_MIN_FAILED"
    continue
  fi
  if [ -f "$d/tleap_complex.log" ]; then
    if grep -q "Errors = 0" "$d/tleap_complex.log" 2>/dev/null; then
      echo "$ligand: TLEAP_OK_BUT_NO_MIN (unexpected)"
    else
      echo "$ligand: TLEAP_FAILED"
    fi
    continue
  fi
  if [ -f "$d/antechamber.log" ]; then
    echo "$ligand: ANTECHAMBER_STAGE (check log, likely failed before tleap)"
    continue
  fi
  if [ -f "$d/fix_ligand.log" ]; then
    if grep -q "Traceback" "$d/fix_ligand.log" 2>/dev/null; then
      echo "$ligand: FAILED_AT_FIX_LIGAND"
    else
      echo "$ligand: FIX_LIGAND_OK_BUT_STUCK (unexpected)"
    fi
    continue
  fi
  echo "$ligand: DIR_EXISTS_BUT_NO_LOGS"
done < <(tail -n +2 job_queue.csv)
