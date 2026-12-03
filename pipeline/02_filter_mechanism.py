"""Stage 2 - pocket-specific property filter + Bemis-Murcko deduplication.

The Gc site is a shallow, moderately polar, aromatic-lined groove, so the
bounds are tighter than Lipinski: logP 1-4, TPSA 30-120 A^2, >=1 aromatic
ring, <=8 rotatable bonds. One representative per Murcko scaffold is kept.
Reduces ~1,600,000 to ~150,000.
"""
import argparse
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

LOGP_RANGE = (1, 4)
TPSA_RANGE = (30, 120)
MIN_AROMATIC_RINGS = 1
MAX_ROTATABLE = 8


def passes(mol):
    return (LOGP_RANGE[0] <= Descriptors.MolLogP(mol) <= LOGP_RANGE[1]
            and TPSA_RANGE[0] <= Descriptors.TPSA(mol) <= TPSA_RANGE[1]
            and rdMolDescriptors.CalcNumAromaticRings(mol) >= MIN_AROMATIC_RINGS
            and Descriptors.NumRotatableBonds(mol) <= MAX_ROTATABLE)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("--out", required=True)
    ap.add_argument("--no-dedup", action="store_true")
    a = ap.parse_args()

    writer = Chem.SDWriter(a.out)
    seen = set()
    total = kept = 0
    for path in a.inputs:
        for mol in Chem.SDMolSupplier(path):
            if mol is None:
                continue
            total += 1
            if not passes(mol):
                continue
            if not a.no_dedup:
                scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
                if scaffold in seen:
                    continue
                seen.add(scaffold)
            writer.write(mol)
            kept += 1
    writer.close()
    print(f"read {total}, kept {kept}, unique scaffolds {len(seen)}")


if __name__ == "__main__":
    main()
