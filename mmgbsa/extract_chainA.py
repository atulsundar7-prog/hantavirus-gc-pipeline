import sys

infile = "5LJY.pdb"
outfile = "mmgbsa_run/protein/5LJY_chainA_raw.pdb"

with open(infile) as f, open(outfile, "w") as out:
    for line in f:
        if line.startswith(("ATOM", "TER")) and (len(line) < 22 or line[21] == "A"):
            out.write(line)
    out.write("END\n")

print("done")
