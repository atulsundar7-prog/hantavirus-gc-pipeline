import csv
from collections import defaultdict

reps = defaultdict(list)
with open("mmgbsa_representatives.csv") as f:
    for row in csv.DictReader(f):
        reps[row["ligand"]].append(row)

best = {}
for lig, rows in reps.items():
    best[lig] = max(rows, key=lambda r: int(r["cluster_size"]))["file"]

ligands = {}
with open("mmgbsa_run/ligand_smiles.csv") as f:
    for row in csv.DictReader(f):
        if row["status"] == "ok":
            ligands[row["ligand"]] = (row["smiles"], row["net_charge"])

with open("mmgbsa_run/job_queue.csv", "w", newline="\n") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["ligand", "smiles", "net_charge", "pose_file"])
    for lig, (smi, charge) in sorted(ligands.items()):
        if lig not in best:
            print(f"WARNING: no representative pose for {lig}")
            continue
        w.writerow([lig, smi, charge, f"ensemble_runs/representatives/{best[lig]}"])

print(f"wrote job_queue.csv with {len(ligands)} ligands")
