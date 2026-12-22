# Archived docking records: protocol sensitivity and pose agreement at human acetylcholinesterase

Supporting dataset for the manuscript *Protocol sensitivity and pose agreement constrain functional inference from molecular docking at human acetylcholinesterase*.

Author: Ahmed Shaban Abdel Monsef, PhD — Department of Anatomy and Physiology, College of Medicine, Imam Mohammad Ibn Saud Islamic University (IMSIU), Riyadh, Saudi Arabia. ORCID: 0000-0002-4235-1613.

Receptor: human acetylcholinesterase, PDB 4EY7. Grid centre (−14.108464, −43.832714, 27.669929) Å, exhaustiveness 16 in every cohort.

## What this deposit contains

### 01_Supplementary_Data
Analysis-level records supporting the manuscript tables and figures.

| File | Contents |
|---|---|
| S1_Run_Level_Traceability.csv | Every archived run with its cohort, score record, log and pose file |
| S2_Protocol_Matrix.csv | Software version, grid, seed, run count and exhaustiveness per cohort |
| S3_Residue_Contact_Geometry.csv | Residue-contact descriptors from first-ranked poses |
| S4_HBond_Geometry_Candidates.csv | Candidate hydrogen-bond geometries (descriptive, unvalidated) |
| S5_Phycocyanobilin_Protomer_Enumeration.csv | Enumerated protonation states |
| S6_Donepezil_RMSD.csv | Pose-recovery RMSD for the six donepezil control runs |
| S7_File_SHA256.csv | Checksums of the original archive |
| S8_Stage93_Paired_Contact_Overlap.csv | Paired-box residue-contact Jaccard overlaps |
| S9_Stage92_Box_Paired_Pose_Geometry.csv | Paired-box pose geometry, including the 17.95 Å comparison |
| S10_Original_Phycocyanobilin_Docking_Input.sdf | Archived ligand input |
| S11_Original_Stage02_Descriptors.csv | Early-stage ligand descriptors |
| **S12_Extended_Seed_Statistics.csv** | **New.** Mean, SD, min, max and range per ligand state across ten seeds |
| **S13_Seedwise_Rank_Stability.csv** | **New.** Per-seed scores for the four pigments, the top-ranked ligand in each seed, and the full rank order |

### 02_Extended_Seed_Cohort
The 60-run primary rerun: six ligand states × ten independent seeds (4101–4110), AutoDock Vina v1.2.5, exhaustiveness 16, box 28 × 20 × 25 Å.

- `S14_Extended_Seed_Run_Summary.csv` — one row per run with its first-ranked score and Vina version.
- `logs/` — the 60 raw Vina output logs.
- `poses/` — the 60 corresponding PDBQT pose files.

**Correction note.** An earlier working summary produced during data collection left three `Donepezil_neutral` scores blank (seeds 4105, 4106 and 4108) because the parser required a decimal point and those runs returned exactly `-12`. The summary in this deposit was regenerated directly from the logs and carries all 60 values. Any statistic computed from the earlier working file would have been biased.

### 03_Figure_Scripts
- `Figures_1_to_4.py` — regenerates Figures 1–4 at 600 dpi. Values are transcribed at the top of the script from the manuscript tables and from `S6_Donepezil_RMSD.csv`.
- `Figure_6.py` — regenerates Figure 6 by parsing the logs in `02_Extended_Seed_Cohort/logs/` directly; adjust the glob path to match where you unpack this deposit.

### MANIFEST_SHA256.csv
Path, size and SHA-256 for every file in the deposit.

## Cohorts at a glance

| Cohort | Runs | Vina build | Seeds | Box (Å) |
|---|---|---|---|---|
| Conformer screen | 44 | v1.2.5 | 3101 | 28 × 20 × 25 |
| Box sensitivity | 16 | v1.2.5 | 3102, 3103 | 28 × 20 × 25 and 36 × 28 × 33 |
| Preliminary rerun (archived) | 12 | f458505-mod | 4101, 4102 | 28 × 20 × 25 |
| Extended-seed cohort (primary) | 60 | v1.2.5 | 4101–4110 | 28 × 20 × 25 |

The preliminary 12-run rerun used an executable labelled `f458505-mod` whose provenance was never established. It is retained here as a traceable record only. The extended-seed cohort recomputes the same six ligand states under the released v1.2.5 build, so the analyses reported in the manuscript rest on one documented software version. Cohorts are not pooled: they differ in seed count, box dimensions and sampling design.

## How to reproduce the headline numbers

```python
import re, glob, statistics as st
d = {}
for f in glob.glob('02_Extended_Seed_Cohort/logs/*.log'):
    lig, seed = re.match(r'(.+)_seed(\d+)\.log$', f.split('/')[-1]).groups()
    score = re.search(r'^\s*1\s+(-?\d+(?:\.\d+)?)', open(f).read(), re.M).group(1)
    d.setdefault(lig, {})[int(seed)] = float(score)

for lig, v in d.items():
    s = list(v.values())
    print(lig, round(st.mean(s), 3), round(st.stdev(s), 3))
```

This returns the means and standard deviations in `S12`, including the ~13-fold spread in seed-level dispersion (0.021 kcal/mol for phycocyanobilin, 0.271 for astaxanthin) and the fucoxanthinol–fucoxanthin separation of 0.078 kcal/mol against a pooled SD of 0.185.

## Scope and limits

These are docking scores and predicted poses. They are not measurements of binding affinity or enzyme inhibition. No assay, no molecular dynamics simulation and no experimental validation was performed. Conformer selection within the screening cohort is not independent, so dispersion statistics are descriptive and should not be read as population estimates. The four-ligand, single-receptor design cannot support general claims about docking reliability.

## Licence

CC BY 4.0. Please cite the deposit alongside the manuscript.
