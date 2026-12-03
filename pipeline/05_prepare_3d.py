"""Stage 5 - 3D preparation of the top-scoring library.

Sanitize with RDKit, embed one conformer with ETKDGv3 (seed 42), optimize with
UFF, then hand off to Open Babel for PDBQT conversion with Gasteiger charges.
Molecules that fail any step are dropped; in the published run 5,000 inputs
gave 1,041 docking-ready ligands.
"""
import argparse, os, subprocess
from rdkit import Chem
from rdkit.Chem import AllChem

ETKDG_SEED = 42


def embed(mol):
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = ETKDG_SEED
    if AllChem.EmbedMolecule(mol, params) != 0:
        return None
    if AllChem.UFFOptimizeMolecule(mol, maxIters=2000) not in (0, 1):
        return None
    return mol


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input_sdf")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--obabel", default="obabel")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    ok = fail = 0
    for i, mol in enumerate(Chem.SDMolSupplier(a.input_sdf)):
        if mol is None:
            fail += 1
            continue
        name = mol.GetProp("_Name") or f"ligand_{i}"
        mol3d = embed(mol)
        if mol3d is None:
            fail += 1
            continue
        sdf = os.path.join(a.outdir, f"{name}.sdf")
        Chem.MolToMolFile(mol3d, sdf)
        pdbqt = os.path.join(a.outdir, f"{name}.pdbqt")
        # --partialcharge gasteiger matches the published preparation
        r = subprocess.run([a.obabel, sdf, "-O", pdbqt, "--partialcharge", "gasteiger"],
                           capture_output=True)
        if r.returncode != 0 or not os.path.exists(pdbqt):
            fail += 1
            continue
        ok += 1
    print(f"prepared {ok} ligands, {fail} failures")


if __name__ == "__main__":
    main()
