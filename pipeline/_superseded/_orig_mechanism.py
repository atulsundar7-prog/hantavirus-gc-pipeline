from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

# Input files
files = [
    "lipinski_filtered1.sdf",
    "lipinski_filtered2.sdf"
]

# Output file
writer = Chem.SDWriter("mechanism_filtered.sdf")

total = 0
kept = 0

seen_scaffolds = set()

for file in files:

    suppl = Chem.SDMolSupplier(file)

    for m in suppl:

        if m is None:
            continue

        total += 1

        # Property calculations
        logp = Descriptors.MolLogP(m)
        tpsa = Descriptors.TPSA(m)
        rot = Descriptors.NumRotatableBonds(m)
        aromatic_rings = rdMolDescriptors.CalcNumAromaticRings(m)

        # Mechanism-driven filters

        if not (1 <= logp <= 4):
            continue

        if not (30 <= tpsa <= 120):
            continue

        if aromatic_rings < 1:
            continue

        if rot > 8:
            continue

        # Scaffold diversity filter

        scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=m)

        if scaffold in seen_scaffolds:
            continue

        seen_scaffolds.add(scaffold)

        writer.write(m)
        kept += 1

writer.close()

print("Input molecules:", total)
print("Output molecules:", kept)
print("Filtered out:", total - kept)
print("Unique scaffolds:", len(seen_scaffolds))
