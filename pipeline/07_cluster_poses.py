"""DBSCAN clustering of redocked poses by pairwise heavy-atom RMSD.

Poses of one ligand share atom ordering and sit in the receptor frame, so RMSD
is computed in place (no superposition). Clustering answers whether the poses
adopt the same ORIENTATION; the medoid of the largest cluster is the
representative pose carried into MM/GBSA.
"""
import argparse, csv, glob, os
import numpy as np
from sklearn.cluster import DBSCAN
from common import read_atoms


def rmsd_matrix(pose_files):
    coords = [read_atoms(p, heavy_only=True)[0] for p in pose_files]
    n = len(coords)
    m = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            m[i, j] = m[j, i] = np.sqrt(((coords[i] - coords[j]) ** 2).sum(axis=1).mean())
    return m


def analyse(pose_files, eps=2.0, min_samples=2):
    m = rmsd_matrix(pose_files)
    labels = DBSCAN(eps=eps, min_samples=min_samples, metric="precomputed").fit_predict(m)
    real = [l for l in set(labels) if l != -1]
    dom = max(real, key=lambda l: (labels == l).sum()) if real else -1
    members = np.where(labels == dom)[0]
    sub = m[np.ix_(members, members)]
    medoid = members[sub.sum(axis=1).argmin()]
    return {"labels": labels, "dominant": dom, "members": members, "medoid": int(medoid),
            "occupancy": len(members) / len(pose_files), "n_clusters": len(real),
            "spread": float(sub[np.triu_indices(len(members), 1)].mean()) if len(members) > 1 else 0.0}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ensemble-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--reps-out")
    ap.add_argument("--eps", type=float, default=2.0)
    ap.add_argument("--min-samples", type=int, default=2)
    a = ap.parse_args()

    rows, reps = [], []
    for d in sorted(glob.glob(os.path.join(a.ensemble_dir, "*", "pdb"))):
        lig = os.path.basename(os.path.dirname(d))
        poses = sorted(glob.glob(os.path.join(d, "pose_*.pdb")))
        if len(poses) < 2:
            continue
        r = analyse(poses, a.eps, a.min_samples)
        rows.append({"ligand": lig, "poses": len(poses), "occupancy": r["occupancy"],
                     "spread_A": r["spread"], "clusters": r["n_clusters"]})
        pose_index = r["medoid"] + 1
        reps.append({"ligand": lig, "cluster": r["dominant"], "pose_index": pose_index,
                     "cluster_size": len(r["members"]),
                     "file": f"{lig}_cluster{r['dominant']}_pose{pose_index}.pdb"})

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["ligand", "poses", "occupancy", "spread_A", "clusters"])
        w.writeheader(); w.writerows(rows)
    if a.reps_out:
        with open(a.reps_out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["ligand", "cluster", "pose_index", "cluster_size", "file"])
            w.writeheader(); w.writerows(reps)
    print(f"wrote {a.out} ({len(rows)} ligands)")


if __name__ == "__main__":
    main()
