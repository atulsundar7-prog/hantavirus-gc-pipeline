#!/bin/bash
BASE="/mnt/c/Users/ATUL SUNDAR/hanta_vina_project/mmgbsa_run"
echo "time: $(date)"
echo "=== completed count ==="
find "$BASE" -maxdepth 2 -name "FINAL_RESULTS_MMPBSA.dat" | wc -l
echo "=== completed ligands ==="
find "$BASE" -maxdepth 2 -name "FINAL_RESULTS_MMPBSA.dat" -printf "%h\n" | xargs -n1 basename
echo "=== currently running (by dir) ==="
for p in $(pgrep -f "sander -O"); do
  cwd=$(readlink -f /proc/$p/cwd 2>/dev/null)
  echo "$(basename "$cwd")"
done
echo "=== driver log line count ==="
wc -l "$BASE/batch_logs/_driver.log"
