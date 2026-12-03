"""Stage 4 - composite target score, weighted toward the Gc pocket.

Additive points for properties compatible with a shallow, moderately polar,
aromatic-lined groove. The top 5,000 by this score go on to 3D preparation.

  MW      250-500 -> +2 ;  200-500       -> +1
  TPSA     30-90  -> +2 ;  < 120         -> +1
  logP     -1 to 4-> +2
  RotBonds  3-8   -> +2 ;  0-2           -> +1
  Rings    >= 2   -> +1
"""
import argparse, csv
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors


def score(mol):
    s = 0
    mw = Descriptors.MolWt(mol)
    if 250 <= mw <= 500:
        s += 2
    elif 200 <= mw <= 500:
        s += 1
    tpsa = Descriptors.TPSA(mol)
    if 30 <= tpsa <= 90:
        s += 2
    elif tpsa < 120:
        s += 1
    if -1 <= Descriptors.MolLogP(mol) <= 4:
        s += 2
    rot = Descriptors.NumRotatableBonds(mol)
    if 3 <= rot <= 8:
        s += 2
    elif 0 <= rot <= 2:
        s += 1
    if rdMolDescriptors.CalcNumRings(mol) >= 2:
        s += 1
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("--out-sdf", required=True)
    ap.add_argument("--out-csv")
    ap.add_argument("--top", type=int, default=5000)
    a = ap.parse_args()

    scored = []
    for path in a.inputs:
        for mol in Chem.SDMolSupplier(path):
            if mol is None:
                continue
            scored.append((score(mol), mol))
    scored.sort(key=lambda t: t[0], reverse=True)
    top = scored[: a.top]

    writer = Chem.SDWriter(a.out_sdf)
    for s, mol in top:
        mol.SetProp("target_score", str(s))
        writer.write(mol)
    writer.close()

    if a.out_csv:
        with open(a.out_csv, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["smiles", "target_score"])
            for s, mol in top:
                w.writerow([Chem.MolToSmiles(mol), s])
    print(f"scored {len(scored)}, kept top {len(top)}")


if __name__ == "__main__":
    main()
