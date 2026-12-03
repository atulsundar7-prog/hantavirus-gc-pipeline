"""Stage 9 - Gaussian residue-contact fingerprint.

For each ligand, the minimum heavy-atom distance to each pocket residue is
measured in every pose of the redocking ensemble and converted to a graded
contact score S(d) = exp(-(d/2.5)^2). Distances and scores are averaged over
the ensemble.

These are interaction-PROXIMITY descriptors, not interaction energies.

--include-hydrogens reproduces an earlier version of this analysis that took
the nearest atom of any element rather than the nearest heavy atom. Because
Vina poses carry polar hydrogens, that shortened the distance at hydrogen-
bonding residues (Asp311, Ile312) by ~0.9 A and inflated their scores. The
flag exists so the superseded numbers can be regenerated and compared; it
should not be used for new analysis.
"""
import argparse, csv, os
import numpy as np
from common import (read_atoms, min_distances, gaussian_contact,
                    POCKET_RESIDUES, pose_files, ligands)


def fingerprint(poses, rec_xyz, rec_res, heavy_only=True):
    per_pose = []
    for p in poses:
        lig_xyz, _ = read_atoms(p, heavy_only=heavy_only)
        per_pose.append(min_distances(lig_xyz, rec_xyz, rec_res))
    row = {}
    for r in POCKET_RESIDUES:
        ds = np.array([q[r] for q in per_pose])
        row[f"res_{r}_dist"] = ds.mean()
        row[f"res_{r}_score"] = gaussian_contact(ds).mean()
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", required=True, help="5LJY.pdb (original numbering)")
    ap.add_argument("--ensemble-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chain", default="A")
    ap.add_argument("--include-hydrogens", action="store_true",
                    help="reproduce the superseded nearest-any-atom behaviour")
    a = ap.parse_args()

    rec_xyz, rec_res = read_atoms(a.receptor, heavy_only=True, chain=a.chain)
    heavy = not a.include_hydrogens

    rows = []
    for lig in ligands(a.ensemble_dir):
        poses = pose_files(a.ensemble_dir, lig)
        if not poses:
            continue
        row = {"ligand": lig, "n_poses": len(poses)}
        row.update(fingerprint(poses, rec_xyz, rec_res, heavy))
        rows.append(row)

    cols = ["ligand", "n_poses"] + [f"res_{r}_{k}" for r in POCKET_RESIDUES
                                    for k in ("dist", "score")]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader(); w.writerows(rows)
    print(f"wrote {a.out} ({len(rows)} ligands, heavy_atom_only={heavy})")


if __name__ == "__main__":
    main()
