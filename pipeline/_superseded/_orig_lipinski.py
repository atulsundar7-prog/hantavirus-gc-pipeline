from rdkit import Chem
from rdkit.Chem import Descriptors

files = [
    "DataSet4.sdf",
    "DataSet5.sdf",
    "DataSet7.sdf",
"DataSet8.sdf",
"DataSet9.sdf"
]

writer = Chem.SDWriter(r"C:\Users\ATUL SUNDAR\hanta_vina_project\lipinski_filtered2.sdf")

count = 0

for f in files:
    suppl = Chem.SDMolSupplier(f)

    for m in suppl:
        if m is None:
            continue

        mw = Descriptors.MolWt(m)
        logp = Descriptors.MolLogP(m)
        hbd = Descriptors.NumHDonors(m)
        hba = Descriptors.NumHAcceptors(m)

        if (200 <= mw <= 500 and
            -2 <= logp <= 5 and
            hbd <= 5 and
            hba <= 10):

            writer.write(m)
            count += 1

writer.close()

print("Filtered molecules:", count)