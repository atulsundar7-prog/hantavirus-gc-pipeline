"""Stage 10 - weighted residue-contact score R.

Each residue's Gaussian contact score is z-normalized across the candidate set
so residues contribute on a comparable scale, then combined with weights
reflecting each residue's presumed biophysical role:

    R = 1.4 z(Ile312) + 1.3 z(Phe314) + 1.0 z(Lys310) + 1.0 z(Asp311) + 0.5 z(Pro46)

Ile312 and Phe314 are the principal hydrophobic and aromatic anchors; Pro46 is
weighted least because it contributes to the pocket as a structural wall.

CAVEAT (see README): R is a proximity measure. Each term records how closely
the ligand approaches a named residue, not what kind of interaction occurs
there, and no ligand partial charges enter the calculation -- so it cannot
distinguish an attractive contact from a repulsive one. The published geometric
analysis also showed Asp311 makes only a van der Waals contact and that the
productive polar partner is Asp313, which this residue set omits.
"""
import argparse
import pandas as pd

WEIGHTS = {312: 1.4, 314: 1.3, 310: 1.0, 311: 1.0, 46: 0.5}
EPS = 1e-8


def r_score(df):
    total = 0
    for res, w in WEIGHTS.items():
        col = df[f"res_{res}_score"]
        total = total + w * ((col - col.mean()) / (col.std(ddof=0) + EPS))
    return total


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fingerprint_csv")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    df = pd.read_csv(a.fingerprint_csv)
    df["R"] = r_score(df)
    df = df.sort_values("R", ascending=False).reset_index(drop=True)
    df.index += 1
    df.index.name = "R_rank"
    df[["ligand", "R"]].to_csv(a.out)
    print(df[["ligand", "R"]].head(10).to_string())


if __name__ == "__main__":
    main()
