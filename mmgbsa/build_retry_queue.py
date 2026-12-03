import csv

# Excludes SAR-v6/7/8/9: those are still legitimately queued in the original
# still-running driver process and will pick up the fixed script on their own turn.
# Retrying them here too would race two writers against the same ligand directory.
FAILED = [
    "MR-v10", "MR-v11", "MR-v12", "MR-v13", "MR-v14", "MR-v15", "MR-v16", "MR-v17", "MR-v18",
    "MR-v2", "MR-v3", "MR-v4", "MR-v5", "MR-v7", "MR-v8", "MR-v9",
    "SAR-v11", "SAR-v12", "SAR-v13", "SAR-v16", "SAR-v17", "SAR-v18", "SAR-v19", "SAR-v20",
]

retry_set = set(FAILED)

rows = []
with open("mmgbsa_run/job_queue.csv") as f:
    for row in csv.DictReader(f):
        if row["ligand"] in retry_set:
            rows.append(row)

with open("mmgbsa_run/job_queue_retry.csv", "w", newline="\n") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["ligand", "smiles", "net_charge", "pose_file"])
    for row in rows:
        w.writerow([row["ligand"], row["smiles"], row["net_charge"], row["pose_file"]])

print(f"wrote job_queue_retry.csv with {len(rows)} ligands")
