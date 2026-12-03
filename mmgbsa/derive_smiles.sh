#!/bin/bash
source ~/miniforge3/bin/activate mmgbsa
cd "/mnt/c/Users/ATUL SUNDAR/hanta_vina_project"
for f in SAR-v14 SAR-v15 MR-v5 MR-v6 MR-v7 MR-v8 MR-v9 MR-v10 MR-v11 MR-v15; do
  smi=$(obabel "${f}.pdb" -osmi 2>/dev/null | awk '{print $1}')
  echo "$f,$smi"
done
