#!/bin/bash
# Run the full MM-GBSA pipeline for one ligand.
# Usage: run_ligand.sh <ligand_name> <smiles> <pose_pdb_path> <md_steps> <net_charge>
set -e
source ~/miniforge3/bin/activate mmgbsa

LIGAND="$1"
SMILES="$2"
POSE_PDB="$3"
MD_STEPS="${4:-10000}"
NET_CHARGE="${5:-0}"

PROJ="/mnt/c/Users/ATUL SUNDAR/hanta_vina_project"
case "$POSE_PDB" in
    /*) : ;;
    *) POSE_PDB="$PROJ/$POSE_PDB" ;;
esac
RUN_DIR="$PROJ/mmgbsa_run/$LIGAND"
mkdir -p "$RUN_DIR"
cd "$RUN_DIR"

echo "[$LIGAND] fixing ligand bond orders/hydrogens from SMILES"
python "$PROJ/mmgbsa_run/fix_ligand.py" "$POSE_PDB" "$SMILES" "${LIGAND}_fixed.mol2" "LIG" > fix_ligand.log 2>&1

echo "[$LIGAND] antechamber (GAFF2 / AM1-BCC)"
antechamber -i "${LIGAND}_fixed.sdf" -fi sdf -o "${LIGAND}.mol2" -fo mol2 -c bcc -at gaff2 -rn LIG -nc "$NET_CHARGE" -pf y > antechamber.log 2>&1

echo "[$LIGAND] parmchk2"
parmchk2 -i "${LIGAND}.mol2" -f mol2 -o "${LIGAND}.frcmod" -s gaff2 > parmchk2.log 2>&1

echo "[$LIGAND] tleap: build complex/receptor/ligand topologies"
cat > tleap_complex.in <<EOF
source leaprc.protein.ff14SB
source leaprc.gaff2

loadamberparams ${LIGAND}.frcmod
LIG = loadmol2 ${LIGAND}.mol2

protein = loadpdb "$PROJ/mmgbsa_run/protein/5LJY_chainA_clean_noconect.pdb"
bond protein.74.SG protein.91.SG
bond protein.86.SG protein.197.SG
bond protein.94.SG protein.216.SG
bond protein.120.SG protein.129.SG
bond protein.137.SG protein.146.SG
bond protein.175.SG protein.179.SG
bond protein.282.SG protein.312.SG
bond protein.305.SG protein.357.SG
bond protein.322.SG protein.327.SG
bond protein.358.SG protein.363.SG

complex = combine {protein LIG}

set default PBRadii mbondi3

saveamberparm complex complex.prmtop complex.inpcrd
saveamberparm protein receptor.prmtop receptor.inpcrd
saveamberparm LIG ligand.prmtop ligand.inpcrd
savepdb complex complex.pdb

quit
EOF
tleap -f tleap_complex.in > tleap_complex.log 2>&1

echo "[$LIGAND] sander minimization"
cat > min.in <<EOF
$LIGAND complex minimization, GB implicit solvent
&cntrl
 imin=1, maxcyc=2000, ncyc=1000,
 cut=20.0, igb=8, saltcon=0.15,
 ntb=0, ntpr=100,
/
EOF
sander -O -i min.in -o min.out -p complex.prmtop -c complex.inpcrd -r min.rst -inf min.info

echo "[$LIGAND] sander short MD ($MD_STEPS steps)"
cat > md.in <<EOF
$LIGAND short GB MD
&cntrl
 imin=0, irest=0, ntx=1,
 nstlim=$MD_STEPS, dt=0.002,
 ntc=2, ntf=2,
 cut=20.0, igb=8, saltcon=0.15,
 ntb=0, ntp=0,
 temp0=300.0, ntt=3, gamma_ln=2.0, ig=-1,
 tempi=0.0,
 ntpr=1000, ntwx=1000, ntwr=5000,
/
EOF
sander -O -i md.in -o md.out -p complex.prmtop -c min.rst -r md.rst -x md.nc -inf md.info

echo "[$LIGAND] MMPBSA.py scoring"
cat > mmpbsa.in <<EOF
$LIGAND MM-GBSA, GBneck2 implicit solvent
&general
 startframe=1, interval=1, verbose=2,
/
&gb
 igb=8, saltcon=0.15,
/
EOF
MMPBSA.py -O -i mmpbsa.in -o FINAL_RESULTS_MMPBSA.dat -cp complex.prmtop -rp receptor.prmtop -lp ligand.prmtop -y md.nc > mmpbsa.log 2>&1

echo "[$LIGAND] DONE"
