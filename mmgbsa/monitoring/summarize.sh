#!/bin/bash
BASE="/mnt/c/Users/ATUL SUNDAR/hanta_vina_project/mmgbsa_run"
for f in "$BASE"/*/FINAL_RESULTS_MMPBSA.dat; do
  lig=$(basename "$(dirname "$f")")
  echo "=== $lig ==="
  grep -A3 "^DELTA TOTAL" "$f" 2>/dev/null || grep -A2 "DELTA G" "$f" 2>/dev/null
done
