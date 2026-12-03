import sys
from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS


def fix_ligand(pdb_path, smiles, out_mol2, resname="LIG"):
    template = Chem.MolFromSmiles(smiles)
    if template is None:
        raise ValueError(f"Could not parse SMILES: {smiles}")
    n_heavy_template = template.GetNumHeavyAtoms()

    raw = Chem.MolFromPDBFile(pdb_path, removeHs=True, sanitize=False)
    if raw is None:
        raise ValueError(f"Could not read PDB: {pdb_path}")
    try:
        Chem.SanitizeMol(raw, sanitizeOps=Chem.SANITIZE_ALL ^ Chem.SANITIZE_KEKULIZE
                          ^ Chem.SANITIZE_SETAROMATICITY ^ Chem.SANITIZE_PROPERTIES)
    except Exception as e:
        print(f"WARN: partial raw sanitize issue: {e}")
    n_heavy_raw = raw.GetNumHeavyAtoms()
    if n_heavy_raw != n_heavy_template:
        raise ValueError(f"Heavy atom count mismatch: template={n_heavy_template} pose={n_heavy_raw}")

    # Build a 3D conformer for the template from its own (guaranteed-valid) structure.
    mol_h = Chem.AddHs(template)
    cid = AllChem.EmbedMolecule(mol_h, randomSeed=0xf00d, useRandomCoords=True)
    if cid < 0:
        cid = AllChem.EmbedMolecule(mol_h, randomSeed=1, useRandomCoords=True, maxAttempts=200)
    if cid < 0:
        raise ValueError("Could not embed template molecule")
    AllChem.MMFFOptimizeMolecule(mol_h, maxIters=500)

    # Match heavy-atom topology only (bond order agnostic) to find the atom correspondence
    # between the chemically-correct template and the docked pose's heavy-atom skeleton.
    mcs = rdFMCS.FindMCS(
        [template, raw],
        bondCompare=rdFMCS.BondCompare.CompareAny,
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        ringMatchesRingOnly=True,
        completeRingsOnly=False,
        timeout=60,
    )
    mcs_query = Chem.MolFromSmarts(mcs.smartsString)
    match_t = template.GetSubstructMatch(mcs_query)
    match_r = raw.GetSubstructMatch(mcs_query)
    if len(match_t) != n_heavy_template or len(match_r) != n_heavy_template:
        raise ValueError(
            f"Incomplete MCS match: template={len(match_t)}/{n_heavy_template} "
            f"pose={len(match_r)}/{n_heavy_template}"
        )

    raw_conf = raw.GetConformer()
    conf = mol_h.GetConformer()
    heavy_idx_map = {}
    for ti, ri in zip(match_t, match_r):
        pos = raw_conf.GetAtomPosition(ri)
        conf.SetAtomPosition(ti, pos)
        heavy_idx_map[ti] = pos

    # Relax hydrogens (and any unmatched heavy atoms, if MCS wasn't a perfect full match)
    # onto the newly-placed heavy-atom skeleton, keeping matched heavy atoms fixed.
    ff = AllChem.MMFFGetMoleculeForceField(mol_h, AllChem.MMFFGetMoleculeProperties(mol_h))
    if ff is not None:
        for ti in heavy_idx_map:
            ff.MMFFAddPositionConstraint(ti, 0.0, 1.0e5)
        ff.Minimize(maxIts=1000)

    Chem.SanitizeMol(mol_h)

    for atom in mol_h.GetAtoms():
        info = Chem.AtomPDBResidueInfo()
        info.SetResidueName(resname)
        info.SetResidueNumber(1)
        info.SetName(f" {atom.GetSymbol():<3}")
        atom.SetMonomerInfo(info)

    out_sdf = out_mol2.replace(".mol2", ".sdf")
    Chem.MolToMolFile(mol_h, out_sdf)

    formal_charge = Chem.GetFormalCharge(mol_h)
    print(f"heavy atoms: template={n_heavy_template} pose={n_heavy_raw} matched={len(match_t)}")
    print(f"net formal charge = {formal_charge}")
    return mol_h


if __name__ == "__main__":
    pdb_path = sys.argv[1]
    smiles = sys.argv[2]
    out_sdf = sys.argv[3]
    resname = sys.argv[4] if len(sys.argv) > 4 else "LIG"
    fix_ligand(pdb_path, smiles, out_sdf, resname)
