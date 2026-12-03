#!/bin/bash
source ~/miniforge3/bin/activate mmgbsa
cd "/mnt/c/Users/ATUL SUNDAR/hanta_vina_project"

declare -A SMI
SMI[MR-v11]="c1cc(ccc1Cl)CN(S(=O)(=O)c1ccc(nc1)O)c1nc[nH]c1"
SMI[SAR-v11]="[C@@H](c1cc(Cl)cc2[nH]ncc12)(C(=O)N)Nc1ccc2c(c1)CNC2"
SMI[SAR-v20]="[C@@H](c1cc(Cl)cc2[nH]ncc12)(C(=O)N[C@H](N)Cl)Nc1ccc2c(c1)CNC2"
SMI[SAR-v12]="[C@@H](c1cc(Cl)cc2[nH]ncc12)(C(=O)[NH+]=C(C)C)Nc1ccc2c(c1)CN(C2)F"
SMI[MR-v18]="N1(c2c(N[C@@H](C1)S(=O)(=O)c1cnc(cc1)Cl)c[nH]c2)c1ccc(cc1)Cl"

declare -A POSE
POSE[MR-v11]="ensemble_runs/representatives/MR-v11_cluster0_pose1.pdb"
POSE[SAR-v11]="ensemble_runs/representatives/SAR-v11_cluster0_pose4.pdb"
POSE[SAR-v20]="ensemble_runs/representatives/SAR-v20_cluster1_pose10.pdb"
POSE[SAR-v12]="ensemble_runs/representatives/SAR-v12_cluster0_pose3.pdb"
POSE[MR-v18]="ensemble_runs/representatives/MR-v18_cluster0_pose1.pdb"

for lig in "${!SMI[@]}"; do
  echo "=== $lig ==="
  python mmgbsa_run/fix_ligand.py "${POSE[$lig]}" "${SMI[$lig]}" "/tmp/${lig}_test.mol2" "LIG" 2>&1
done
