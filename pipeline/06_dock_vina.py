"""Stage 6 - AutoDock Vina docking against prefusion Gc (PDB 5LJY).

Box encloses the full accessible cavity (measured mouth width 9.5-10.5 A,
depth 9.3-15.6 A) while excluding adjacent non-contiguous surface. A larger
box spanning more than the pocket produced near-zero affinities and was
discarded.

Also used for the ensemble runs: pass --seed N --num-modes 1 repeatedly with
distinct deterministic seeds to generate the 10-pose reproducibility ensemble.
"""
import argparse, csv, glob, os, re, subprocess

CENTER = (36.31, 56.92, 41.89)
SIZE = (15, 10, 14)
EXHAUSTIVENESS = 16
NUM_MODES = 9
ENERGY_RANGE = 4


def run(vina, receptor, ligand, out, seed=None, exhaustiveness=EXHAUSTIVENESS,
        num_modes=NUM_MODES):
    cmd = [vina, "--receptor", receptor, "--ligand", ligand, "--out", out,
           "--center_x", str(CENTER[0]), "--center_y", str(CENTER[1]), "--center_z", str(CENTER[2]),
           "--size_x", str(SIZE[0]), "--size_y", str(SIZE[1]), "--size_z", str(SIZE[2]),
           "--exhaustiveness", str(exhaustiveness), "--num_modes", str(num_modes),
           "--energy_range", str(ENERGY_RANGE)]
    if seed is not None:
        cmd += ["--seed", str(seed)]
    return subprocess.run(cmd, capture_output=True, text=True)


def best_affinity(pdbqt_path):
    with open(pdbqt_path) as fh:
        for line in fh:
            m = re.match(r"REMARK VINA RESULT:\s+(-?\d+\.\d+)", line)
            if m:
                return float(m.group(1))
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", required=True, help="5LJY.pdbqt")
    ap.add_argument("--ligand-dir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--scores-csv")
    ap.add_argument("--vina", default="vina")
    ap.add_argument("--seed", type=int)
    ap.add_argument("--num-modes", type=int, default=NUM_MODES)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    rows = []
    for lig in sorted(glob.glob(os.path.join(a.ligand_dir, "*.pdbqt"))):
        name = os.path.splitext(os.path.basename(lig))[0]
        out = os.path.join(a.outdir, f"{name}_out.pdbqt")
        r = run(a.vina, a.receptor, lig, out, a.seed, num_modes=a.num_modes)
        if r.returncode != 0 or not os.path.exists(out):
            print(f"FAILED {name}")
            continue
        rows.append((name, best_affinity(out)))

    if a.scores_csv:
        with open(a.scores_csv, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["ligand", "affinity_kcal_mol"])
            w.writerows(sorted(rows, key=lambda t: (t[1] is None, t[1])))
    print(f"docked {len(rows)} ligands")


if __name__ == "__main__":
    main()
