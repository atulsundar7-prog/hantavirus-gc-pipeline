"""Stage 3 - remove pan-assay interference compounds (PAINS).

Uses the RDKit FilterCatalog PAINS_A/B/C definitions (Baell & Holloway 2010).
Reduces ~150,000 to ~120,000.
"""
import argparse
from rdkit import Chem
from rdkit.Chem import FilterCatalog
from rdkit.Chem.FilterCatalog import FilterCatalogParams


def build_catalog():
    params = FilterCatalogParams()
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    return FilterCatalog.FilterCatalog(params)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    catalog = build_catalog()
    writer = Chem.SDWriter(a.out)
    total = kept = 0
    for path in a.inputs:
        for mol in Chem.SDMolSupplier(path):
            if mol is None:
                continue
            total += 1
            if catalog.HasMatch(mol):
                continue
            writer.write(mol)
            kept += 1
    writer.close()
    print(f"read {total}, kept {kept}, PAINS removed {total - kept}")


if __name__ == "__main__":
    main()
