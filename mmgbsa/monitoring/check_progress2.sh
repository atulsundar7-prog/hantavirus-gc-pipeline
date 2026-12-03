#!/bin/bash
cd "/mnt/c/Users/ATUL SUNDAR/hanta_vina_project/mmgbsa_run"
for lig in MR-v1 MR-v6 SAR-v1 SAR-v10; do
  step=$(grep -oP '(?<=NSTEP =)\s*\d+' "$lig/md.out" 2>/dev/null | tail -1)
  echo "$lig: last NSTEP block ->"
  grep -B1 "TEMP(K)" "$lig/md.out" 2>/dev/null | tail -6
  echo "---"
done
