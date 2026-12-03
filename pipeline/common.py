"""Shared PDB parsing and geometry helpers."""
import re
import numpy as np

POCKET_RESIDUES = [46, 310, 311, 312, 314]
SIGMA = 2.5


def read_atoms(path, heavy_only=True, chain=None):
    """Return (coords Nx3, residue numbers N) from a PDB file.

    heavy_only=True drops hydrogens. This matters: AutoDock Vina poses carry
    polar hydrogens, and including them shortens the minimum ligand-residue
    distance at hydrogen-bonding residues by roughly 0.9 A.
    """
    xyz, res = [], []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            if chain and line[21] != chain:
                continue
            element = line[76:78].strip().upper()
            if not element:
                element = re.sub(r"[^A-Za-z]", "", line[12:16].strip())[:1].upper()
            if heavy_only and element == "H":
                continue
            xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            res.append(int(line[22:26]))
    return np.array(xyz), np.array(res)


def min_distances(lig_xyz, rec_xyz, rec_res, residues=POCKET_RESIDUES):
    """Minimum distance from the ligand to each named receptor residue."""
    out = {}
    for r in residues:
        sel = rec_xyz[rec_res == r]
        d = np.sqrt(((lig_xyz[:, None, :] - sel[None, :, :]) ** 2).sum(-1))
        out[r] = d.min()
    return out


def gaussian_contact(d, sigma=SIGMA):
    """S(d) = exp(-(d/sigma)^2): a graded contact score in [0, 1].

    A continuous decay is used rather than a fixed distance cutoff so contacts
    near the threshold are not forced into present/absent bins. sigma was set
    before any tests were run and was not fitted to affinity or activity data.
    """
    return np.exp(-((d / sigma) ** 2))


def pose_files(ensemble_dir, ligand):
    import glob, os
    return sorted(glob.glob(os.path.join(ensemble_dir, ligand, "pdb", "pose_*.pdb")))


def ligands(ensemble_dir):
    import glob, os
    return sorted(os.path.basename(os.path.dirname(d))
                  for d in glob.glob(os.path.join(ensemble_dir, "*", "pdb")))
