"""
Truncate the cleaned chain-A protein PDB to residues near a given ligand pose,
capping any new chain breaks with ACE (N-term) / NME (C-term) using the
backbone atoms borrowed from the residues being cut away, so tleap can
complete proper neutral caps instead of leaving artificial charged termini.

Usage: python truncate_pocket.py <ligand_pose_pdb> <out_pdb> [cutoff_A]
"""
import sys
import math
from collections import defaultdict

PROTEIN_PDB = "mmgbsa_run/protein/5LJY_chainA_clean_noconect.pdb"

SSBONDS = [
    (74, 91), (86, 197), (94, 216), (120, 129), (137, 146),
    (175, 179), (282, 312), (305, 357), (322, 327), (358, 363),
]


def read_pdb_atoms(path):
    atoms = []
    with open(path) as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")):
                atoms.append({
                    "raw": line,
                    "resnum": int(line[22:26]),
                    "name": line[12:16].strip(),
                    "x": float(line[30:38]),
                    "y": float(line[38:46]),
                    "z": float(line[46:54]),
                })
    return atoms


def main():
    ligand_pdb = sys.argv[1]
    out_pdb = sys.argv[2]
    cutoff = float(sys.argv[3]) if len(sys.argv) > 3 else 14.0

    lig_atoms = [a for a in read_pdb_atoms(ligand_pdb) if a["name"] and not a["name"].startswith("H")]
    prot_atoms = read_pdb_atoms(PROTEIN_PDB)

    by_res = defaultdict(list)
    for a in prot_atoms:
        by_res[a["resnum"]].append(a)

    selected = set()
    for resnum, atoms in by_res.items():
        for a in atoms:
            d = min(math.dist((a["x"], a["y"], a["z"]), (l["x"], l["y"], l["z"])) for l in lig_atoms)
            if d < cutoff:
                selected.add(resnum)
                break

    # pull in disulfide partners
    changed = True
    while changed:
        changed = False
        for r1, r2 in SSBONDS:
            if r1 in selected and r2 not in selected:
                selected.add(r2)
                changed = True
            elif r2 in selected and r1 not in selected:
                selected.add(r1)
                changed = True

    all_resnums = sorted(by_res.keys())
    min_res, max_res = all_resnums[0], all_resnums[-1]

    # group selected residues into contiguous runs
    sel_sorted = sorted(selected)
    runs = []
    run_start = sel_sorted[0]
    prev = sel_sorted[0]
    for r in sel_sorted[1:]:
        if r != prev + 1:
            runs.append((run_start, prev))
            run_start = r
        prev = r
    runs.append((run_start, prev))

    out_lines = []
    atom_serial = 0
    kept_ssbonds = [(r1, r2) for r1, r2 in SSBONDS if r1 in selected and r2 in selected]

    for run_start, run_end in runs:
        needs_ace = run_start != min_res
        needs_nme = run_end != max_res

        if needs_ace:
            prev_res_atoms = by_res[run_start - 1]
            cn = [a for a in prev_res_atoms if a["name"] in ("C", "O")]
            for a in cn:
                atom_serial += 1
                out_lines.append(fmt_atom(atom_serial, a["name"], "ACE", run_start - 1, a["x"], a["y"], a["z"]))
            out_lines.append("TER\n") if False else None  # ACE is bonded, no TER

        for resnum in range(run_start, run_end + 1):
            for a in by_res[resnum]:
                atom_serial += 1
                resname = a["raw"][17:20]
                out_lines.append(fmt_atom(atom_serial, a["name"], resname, resnum, a["x"], a["y"], a["z"]))

        if needs_nme:
            next_res_atoms = by_res[run_end + 1]
            n_atom = [a for a in next_res_atoms if a["name"] == "N"]
            for a in n_atom:
                atom_serial += 1
                out_lines.append(fmt_atom(atom_serial, a["name"], "NME", run_end + 1, a["x"], a["y"], a["z"]))

        out_lines.append("TER\n")

    with open(out_pdb, "w") as f:
        f.writelines(out_lines)
        f.write("END\n")

    print(f"selected {len(selected)} residues in {len(runs)} run(s), cutoff={cutoff}A")
    print(f"runs: {runs}")
    print(f"kept disulfides: {kept_ssbonds}")
    print(f"wrote {out_pdb}")


def fmt_atom(serial, name, resname, resnum, x, y, z):
    name_field = f" {name:<3}" if len(name) < 4 else name
    return f"ATOM  {serial:5d} {name_field:<4}{resname:>3} A{resnum:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           {name[0]}\n"


if __name__ == "__main__":
    main()
