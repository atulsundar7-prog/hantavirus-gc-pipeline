#!/bin/bash
cd "/mnt/c/Users/ATUL SUNDAR/hanta_vina_project/mmgbsa_run"
for lig in MR-v1 MR-v6 SAR-v1 SAR-v10; do
  echo "=== $lig ==="
  tail -4 "$lig/md.out" 2>&1
done
