import csv
from pathlib import Path
from rdkit import Chem

REP_DIR = Path("ensemble_runs/representatives")
rep_map = {}
with open("mmgbsa_representatives.csv") as f:
    for row in csv.DictReader(f):
        rep_map.setdefault(row["ligand"], []).append(row["file"])

with open("mmgbsa_run/ligand_smiles.csv") as f:
    rows = list(csv.DictReader(f))

for row in rows:
    lig = row["ligand"]
    smi = row["smiles"]
    if row["status"] != "ok":
        print(f"{lig}: SKIP ({row['status']})")
        continue
    template = Chem.MolFromSmiles(smi)
    if template is None:
        print(f"{lig}: SMILES FAILED TO PARSE")
        continue
    smi_heavy = template.GetNumHeavyAtoms()

    files = rep_map.get(lig, [])
    if not files:
        print(f"{lig}: NO REPRESENTATIVE POSE FOUND")
        continue
    pose_file = REP_DIR / files[0]
    raw = Chem.MolFromPDBFile(str(pose_file), removeHs=True, sanitize=False)
    pose_heavy = raw.GetNumHeavyAtoms() if raw else -1

    match = "OK" if smi_heavy == pose_heavy else "MISMATCH"
    print(f"{lig}: smiles_heavy={smi_heavy} pose_heavy={pose_heavy} [{match}]")
