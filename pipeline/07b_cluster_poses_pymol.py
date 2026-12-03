"""Stage 7 (canonical) - pose clustering with PyMOL alignment.

This is the version used for the published numbers. Pairwise RMSDs come from
iterative PyMOL alignment (cmd.align), which superposes each pose pair before
measuring RMSD and applies its own outlier rejection. Superposition removes
translation, so the resulting matrix reflects ORIENTATION/conformation
agreement; positional agreement is measured separately by the drift index
(08_ensemble_drift.py).

Run inside PyMOL:
    pymol -cq 07b_cluster_poses_pymol.py -- <ensemble_dir> <out_csv> <reps_csv>

07_cluster_poses.py is a dependency-free approximation using in-place Kabsch
superposition. It agrees closely on occupancy and cluster count but does not
always select the same medoid, so prefer this script when PyMOL is available.
"""
import csv, glob, os, sys
import numpy as np
from sklearn.cluster import DBSCAN

EPS = 2.0
MIN_SAMPLES = 2


def rmsd_matrix(pose_files):
    from pymol import cmd
    cmd.reinitialize()
    names = []
    for i, p in enumerate(pose_files):
        n = f"pose_{i:02d}"
        cmd.load(p, n)
        names.append(n)
    n = len(names)
    m = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            m[i, j] = m[j, i] = cmd.align(names[i], names[j])[0]
    return m


def main():
    args = sys.argv[1:]
    if "--" in args:
        args = args[args.index("--") + 1:]
    ensemble_dir, out_csv, reps_csv = args[0], args[1], args[2]

    rows, reps = [], []
    for d in sorted(glob.glob(os.path.join(ensemble_dir, "*", "pdb"))):
        lig = os.path.basename(os.path.dirname(d))
        poses = sorted(glob.glob(os.path.join(d, "pose_*.pdb")))
        if len(poses) < 2:
            continue
        m = rmsd_matrix(poses)
        labels = DBSCAN(eps=EPS, min_samples=MIN_SAMPLES, metric="precomputed").fit_predict(m)
        real = [l for l in set(labels) if l != -1]
        dom = max(real, key=lambda l: (labels == l).sum()) if real else -1
        members = np.where(labels == dom)[0]
        sub = m[np.ix_(members, members)]
        medoid = int(members[sub.sum(axis=1).argmin()])
        spread = float(sub[np.triu_indices(len(members), 1)].mean()) if len(members) > 1 else 0.0
        rows.append({"ligand": lig, "poses": len(poses),
                     "occupancy": len(members) / len(poses),
                     "spread_A": spread, "clusters": len(real)})
        reps.append({"ligand": lig, "cluster": dom, "pose_index": medoid + 1,
                     "cluster_size": len(members),
                     "file": f"{lig}_cluster{dom}_pose{medoid + 1}.pdb"})

    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["ligand", "poses", "occupancy", "spread_A", "clusters"])
        w.writeheader(); w.writerows(rows)
    with open(reps_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["ligand", "cluster", "pose_index", "cluster_size", "file"])
        w.writeheader(); w.writerows(reps)
    print(f"wrote {out_csv} ({len(rows)} ligands)")


main()
