"""Reproducibility check: regenerate the published numbers from the poses.

Run from the repo root with the project data available:

    python validate.py --project /path/to/hanta_vina_project

Checks performed
  1. Heavy-atom contact fingerprint reproduces the corrected Table 5 values.
  2. --include-hydrogens reproduces the superseded fingerprint CSV exactly,
     confirming the identified bug (nearest atom of any element).
  3. Ensemble drift reproduces ensemble_drift.csv exactly.
  4. R ranking places SAR-v17 first of 38.
"""
import argparse, subprocess, sys, tempfile, os
import pandas as pd

# Corrected Table 5 scores, order: Pro46, Lys310, Asp311, Ile312, Phe314
PAPER_TABLE5 = {
    "SAR-v17": (0.126, 0.152, 0.239, 0.248, 0.187),
    "SAR-v11": (0.181, 0.237, 0.119, 0.230, 0.154),
    "SAR-v20": (0.116, 0.235, 0.189, 0.261, 0.128),
}
RESIDUE_ORDER = (46, 310, 311, 312, 314)


def run(script, *args):
    cmd = [sys.executable, os.path.join("pipeline", script), *map(str, args)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        print(r.stdout, r.stderr)
        raise SystemExit(f"{script} failed")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True)
    a = ap.parse_args()
    rec = os.path.join(a.project, "5LJY.pdb")
    ens = os.path.join(a.project, "ensemble_runs")
    tmp = tempfile.mkdtemp()
    ok = True

    fp = os.path.join(tmp, "fp.csv")
    fph = os.path.join(tmp, "fph.csv")
    dr = os.path.join(tmp, "drift.csv")
    run("09_contact_fingerprint.py", "--receptor", rec, "--ensemble-dir", ens, "--out", fp)
    run("09_contact_fingerprint.py", "--receptor", rec, "--ensemble-dir", ens, "--out", fph,
        "--include-hydrogens")
    run("08_ensemble_drift.py", "--ensemble-dir", ens, "--out", dr, "--include-reference")

    print("\n[1] heavy-atom fingerprint vs published Table 5")
    f = pd.read_csv(fp)
    for lig, vals in PAPER_TABLE5.items():
        row = f[f.ligand == lig].iloc[0]
        got = [round(row[f"res_{r}_score"], 3) for r in RESIDUE_ORDER]
        match = all(abs(g - p) < 0.0011 for g, p in zip(got, vals))
        ok &= match
        print(f"    {lig:8s} {'PASS' if match else 'FAIL'}  {got}")

    print("\n[2] --include-hydrogens vs superseded residue_contact_fingerprint.csv")
    old = pd.read_csv(os.path.join(a.project, "residue_contact_fingerprint.csv"))
    new = pd.read_csv(fph)
    m = old.merge(new, on="ligand", suffixes=("_old", "_new"))
    worst = max(abs(m[f"res_{r}_score_old"] - m[f"res_{r}_score_new"]).max()
                for r in RESIDUE_ORDER)
    ok &= worst < 1e-12
    print(f"    max abs difference {worst:.2e}  {'PASS' if worst < 1e-12 else 'FAIL'}")

    print("\n[3] ensemble drift vs ensemble_drift.csv")
    ref = pd.read_csv(os.path.join(a.project, "ensemble_drift.csv"))
    m = ref.merge(pd.read_csv(dr), on="ligand", suffixes=("_ref", "_new"))
    worst = max(abs(m[f"{c}_ref"] - m[f"{c}_new"]).max()
                for c in ("mean_drift", "std_drift", "max_drift"))
    ok &= worst < 1e-12
    print(f"    max abs difference {worst:.2e}  {'PASS' if worst < 1e-12 else 'FAIL'}")

    print("\n[4] R ranking")
    run("10_r_score.py", fp, "--out", os.path.join(tmp, "R.csv"))
    rr = pd.read_csv(os.path.join(tmp, "R.csv"))
    top = rr.iloc[0]
    hit = top.ligand == "SAR-v17"
    ok &= hit
    print(f"    rank 1 = {top.ligand} (R={top.R:.2f})  {'PASS' if hit else 'FAIL'}")

    print("\n" + ("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
