import csv
import re
from pathlib import Path

BASE = Path("mmgbsa_run")
rows = []
for d in sorted(BASE.iterdir()):
    f = d / "FINAL_RESULTS_MMPBSA.dat"
    if not f.exists():
        continue
    text = f.read_text()
    m = re.search(r"^DELTA TOTAL\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", text, re.MULTILINE)
    if not m:
        continue
    rows.append((d.name, float(m.group(1)), float(m.group(2)), float(m.group(3))))

rows.sort(key=lambda r: r[1])

with open("mmgbsa_final_results.csv", "w", newline="\n") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["ligand", "delta_g_bind_kcal_mol", "std_dev", "std_err_mean"])
    for r in rows:
        w.writerow(r)

print(f"wrote mmgbsa_final_results.csv with {len(rows)} ligands")
for r in rows:
    print(f"{r[0]:10s} {r[1]:8.2f} kcal/mol")
