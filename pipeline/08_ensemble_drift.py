"""Ensemble pose-drift index.

Redocking a ligand N times gives N poses. Drift measures whether those poses
occupy the same POSITION (as opposed to the same orientation, which is what
the DBSCAN clustering measures). The heavy-atom centroid of the first pose is
the reference; the displacement of every subsequent pose centroid is measured
against it.
"""
import argparse, csv, glob, os
import numpy as np
from common import read_atoms


def centroids(pose_files):
    return np.array([read_atoms(p, heavy_only=True)[0].mean(axis=0) for p in pose_files])


def drift(pose_files, include_reference=False):
    c = centroids(pose_files)
    d = np.linalg.norm(c - c[0], axis=1)
    return d if include_reference else d[1:]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ensemble-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--include-reference", action="store_true")
    a = ap.parse_args()

    rows = []
    for d in sorted(glob.glob(os.path.join(a.ensemble_dir, "*", "pdb"))):
        lig = os.path.basename(os.path.dirname(d))
        poses = sorted(glob.glob(os.path.join(d, "pose_*.pdb")))
        if len(poses) < 2:
            continue
        v = drift(poses, a.include_reference)
        rows.append({"mean_drift": v.mean(), "std_drift": v.std(),
                     "max_drift": v.max(), "num_poses": len(poses), "ligand": lig})

    rows.sort(key=lambda r: r["mean_drift"])
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["mean_drift", "std_drift", "max_drift", "num_poses", "ligand"])
        w.writeheader(); w.writerows(rows)
    print(f"wrote {a.out} ({len(rows)} ligands)")


if __name__ == "__main__":
    main()
