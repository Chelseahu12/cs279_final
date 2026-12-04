# Computational Design and Evaluation of Ara h 2 Peanut Hypoallergens

Code and data for a CS279 final project. The goal is to design an Ara h 2
hypoallergen that keeps its CD4+ T-cell epitopes intact while disrupting the
three conformational antibody epitopes, and to score the energetic cost of
each substitution.

Structures: **8G4P** (Ara h 2 + 13T1 + 13T5) and **8DB4** (Ara h 2 + 13T1 +
22S1), chain E in both. Not included here — fetch by accession from the PDB.

## Pipeline

Run in this order. Each step's outputs are committed, so any stage can be
inspected without re-running the one before it.

| # | Script | Does | Writes |
|---|---|---|---|
| 1 | `epitope_table.py` | gemmi: 4.5 Å heavy-atom contacts to each Fab, T-cell window overlap, designable set | `arah2_epitopes.csv` |
| 2 | `arah2_epitopes.py` | PyMOL scene colouring (run inside PyMOL, not a CLI script) | figures |
| 3 | *ProteinMPNN* | 200 designs, T=0.3, seed 37, 16 designable positions free | `out/seqs/ara.fa` |
| 4 | `check_designs.py` | audits designs against native, flags out-of-set changes | `out/seqs/ara_designs.csv` |
| 5 | `substitution_freq.py` | substitution counts per position and per substitution | `substitutions_all_*.csv`, `substitution_proteinmpnn_summary.csv` |
| 6 | `make_foldx_list.py` | designs CSV to FoldX `{wt}{chain}{pos}{mut}` mutant file + index | `individual_list.txt`, `foldx_index.csv` |
| 7 | *FoldX 5.1* | `RepairPDB`, `BuildModel`, `AnalyseComplex`, 3 replicates | `fold_x/**/*.fxout` |
| 8 | `scan_to_csv_single.py` | last N rows of `Dif_*.fxout`, labelled by mutant file | `fold_x/scan_single_mutants.csv` |
| 8b | `fold_x/scan_to_csv_stability.py` | same inputs, grouped by index with replicates averaged | `fold_x/scan_stability.csv` |
| 9 | `read_binding.py` | `Interaction_*.fxout` paired mutant vs WT, per antibody | `fold_x/*/binding_*.csv` |
| 10 | `join_scan3.py` | joins folding + three binding scans by mutant index | `fold_x/scan_joined.csv` |

`read_foldx.py` reads `Average_*.fxout` for ranked folding ddG; used for the
multi-mutation designs rather than the single-mutant scan.

## Naming notes

- **`arah2_epitopes.py` does not write `arah2_epitopes.csv`.** The CSV comes
  from `epitope_table.py`; the `.py` is a PyMOL visualisation script
  (internally `epitope_map2.py`).
- `scan_to_csv_single.py` and `fold_x/scan_to_csv_stability.py` were both
  named `scan_to_csv.py` originally. They are different programs: the first
  takes the *last N* rows of an appended `Dif_*.fxout`, the second groups by
  mutant index and averages replicates.
- FoldX **appends** to `Dif_*.fxout` instead of overwriting. That is why
  step 8 reads the last N rows. Archive old output before re-running
  `BuildModel` in the same folder.

## Conventions

- Residue numbers are **PDB numbering** (8G4P/8DB4 chain E). Prickett et al.
  T-cell epitopes run 3 lower; add 3 to convert.
- ProteinMPNN indices are `PDB - 29`, valid only because
  `parse_multiple_chains.py` pads the unmodelled 57-84 gap into a continuous
  122-residue sequence.
- Positive `ddG_bind` means **weakened** antibody binding.
- `epitope_hit` in `join_scan3.py` is assigned at `ddG_bind > 0.3 kcal/mol`.
- PyMOL colour key: 13T1 blue, 13T5 orange, 22S1 magenta, shared red,
  disulfides yellow, **T-cell windows cyan**, designable green.

## Not included

FoldX is licensed software; the binary and its `molecules/` parameter files
are not redistributed here. The `.fxout` outputs are. Intermediate
`Repair`/`BuildModel` PDBs are omitted as regenerable.
