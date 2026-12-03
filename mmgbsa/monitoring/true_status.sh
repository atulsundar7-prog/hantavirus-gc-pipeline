#!/bin/bash
BASE="/mnt/c/Users/ATUL SUNDAR/hanta_vina_project/mmgbsa_run"
cd "$BASE"
while IFS=, read -r ligand smiles net_charge pose_file; do
  d="$BASE/$ligand"
  if [ -f "$d/FINAL_RESULTS_MMPBSA.dat" ]; then
    echo "$ligand: COMPLETE"
    continue
  fi
  # freshest file in the ligand dir tells us if/when it was last touched
  latest=$(find "$d" -type f -newer /tmp/marker_jul12 2>/dev/null | head -1)
  if [ -z "$latest" ]; then
    echo "$ligand: STALE_NEEDS_RETRY (no files touched since Jul 12 EOD)"
    continue
  fi
  if pgrep -f "sander.*" >/dev/null 2>&1 && find "$d" -name "md.out" -newermt "-30 minutes" 2>/dev/null | grep -q .; then
    echo "$ligand: LIKELY_ACTIVE (md.out touched recently)"
    continue
  fi
  if [ -f "$d/min.rst" ] && [ ! -f "$d/md.out" ]; then
    echo "$ligand: MIN_DONE_MD_NOT_STARTED_YET_OR_STALLED"
    continue
  fi
  echo "$ligand: UNCLEAR (manual check needed)"
done < <(tail -n +2 job_queue.csv)
