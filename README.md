# Hantavirus Gc fusion-inhibitor screening pipeline

Structure-based computational screening for small molecules that occupy a
groove present in the **prefusion** conformation of hantavirus Gc and collapsed
in the **postfusion** conformation — a conformational-lock strategy against
viral membrane fusion.

Receptor: Hantaan virus Gc, PDB **5LJY** (prefusion) and **5LJZ** (postfusion).

## What the pipeline does

A ~3,000,000-compound ZINC library is reduced to 1,041 docking-ready ligands,
docked against prefusion Gc, and two parent scaffolds are elaborated into 38
analogues. Each analogue is then evaluated by three independent criteria:

| Criterion | What it measures | Script |
|---|---|---|
| Residue-contact fingerprint (R) | how closely the ligand approaches each pocket residue | `09`, `10` |
| Ensemble pose drift | whether repeated dockings put the ligand in the same **position** | `08` |
| MM/GBSA ΔG | energetic ranking after short implicit-solvent relaxation | `mmgbsa/` |
| DBSCAN pose clustering | whether repeated dockings give the same **orientation** | `07`, `07b` |

The central methodological result is that **these criteria do not correlate**
(|ρ| ≤ 0.20, all p > 0.2), so each contributes information the others do not.
SAR-v17 is the lead on consistency across all three rather than dominance of
any one. SAR-v20 is retained as a comparator: it ranks 1st by MM/GBSA and 38th
of 38 by drift, while adopting a nearly identical static pose to SAR-v17 and
differing by a single halogen.

## Pipeline

```
pipeline/
  common.py                    shared PDB parsing + Gaussian contact function
  01_filter_lipinski.py        MW/logP/HBD/HBA            ~3.0M -> ~1.6M
  02_filter_mechanism.py       pocket-specific + Murcko    ~1.6M -> ~150k
  03_filter_pains.py           RDKit PAINS catalog         ~150k -> ~120k
  04_target_score.py           composite pocket score      top 5,000
  05_prepare_3d.py             ETKDGv3 (seed 42) + UFF + Open Babel  -> 1,041
  06_dock_vina.py              AutoDock Vina, also drives the 10-seed ensemble
  07_cluster_poses.py          DBSCAN on Kabsch RMSD (no PyMOL needed)
  07b_cluster_poses_pymol.py   DBSCAN on cmd.align RMSD (canonical)
  08_ensemble_drift.py         centroid displacement across the ensemble
  09_contact_fingerprint.py    Gaussian residue-contact scores
  10_r_score.py                z-normalized weighted R score
mmgbsa/                        Amber pipeline (antechamber -> tleap -> sander -> MMPBSA.py)
data/                          published result tables
validate.py                    regenerates published numbers from the poses
```

Docking box: center (36.31, 56.92, 41.89), size 15 × 10 × 14 Å, exhaustiveness 16.

## Reproducibility status

Run `python validate.py --project /path/to/project` to check these yourself.

| Component | Status |
|---|---|
| Contact fingerprint (`09`) | **Verified** — reproduces published Table 5 to 3 d.p. |
| Ensemble drift (`08`) | **Verified** — reproduces `ensemble_drift.csv` to 2×10⁻¹⁶ |
| R score (`10`) | **Verified** — SAR-v17 ranks 1/38 |
| MM/GBSA (`mmgbsa/`) | **Original scripts**, as run |
| Pose clustering (`07`) | **Approximate** — matches occupancy and cluster count but not always the medoid; use `07b` with PyMOL for the canonical result |
| Library prep (`01`–`06`) | `01`/`02` are the original scripts, cleaned. `03`–`06` are reconstructed from the published Methods and have no stored intermediate to check against |



## Running it

```bash
pip install -r requirements.txt

python pipeline/09_contact_fingerprint.py \
    --receptor 5LJY.pdb --ensemble-dir ensemble_runs --out fingerprint.csv
python pipeline/10_r_score.py fingerprint.csv --out R_scores.csv
python pipeline/08_ensemble_drift.py \
    --ensemble-dir ensemble_runs --out drift.csv --include-reference
```

MM/GBSA additionally needs AmberTools (`antechamber`, `parmchk2`, `tleap`,
`sander`, `MMPBSA.py`); docking needs AutoDock Vina 1.2.7 and Open Babel 3.1.0.

## Key tools

RDKit · AutoDock Vina 1.2.7 · Open Babel 3.1.0 · PyMOL 3.1.0 · AmberTools
(ff14SB, GAFF2, AM1-BCC, GBneck2/igb=8) · scikit-learn · ProTox-3 · SwissADME

## Author

Atul Sundar, Arizona College Preparatory High School.
