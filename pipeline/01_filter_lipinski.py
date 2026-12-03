"""Stage 1 - Lipinski-derived property filter.

MW 200-500 Da, logP -2 to 5, <=5 H-bond donors, <=10 H-bond acceptors.
Reduces the ~3,000,000-compound ZINC starting library to ~1,600,000.
"""
import argparse
from rdkit import Chem
from rdkit.Chem import Descriptors

MW_RANGE = (200, 500)
LOGP_RANGE = (-2, 5)
MAX_HBD = 5
MAX_HBA = 10


def passes(mol):
    return (MW_RANGE[0] <= Descriptors.MolWt(mol) <= MW_RANGE[1]
            and LOGP_RANGE[0] <= Descriptors.MolLogP(mol) <= LOGP_RANGE[1]
            and Descriptors.NumHDonors(mol) <= MAX_HBD
            and Descriptors.NumHAcceptors(mol) <= MAX_HBA)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="+", help="input .sdf files")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    writer = Chem.SDWriter(a.out)
    total = kept = 0
    for path in a.inputs:
        for mol in Chem.SDMolSupplier(path):
            if mol is None:
                continue
            total += 1
            if passes(mol):
                writer.write(mol)
                kept += 1
    writer.close()
    print(f"read {total}, kept {kept}, rejected {total - kept}")


if __name__ == "__main__":
    main()
