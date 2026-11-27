# CIDP TCR analysis

Code for the CIDP T-cell receptor stream: does the cohort carry T cells recognising
peripheral-nerve myelin peptides on the patients' own HLA class II alleles?

Analysis code only. The underlying data (~1 TB of repertoires, AlphaFold 3 runs and
single-cell objects) stays on the HPC filesystem and is not in this repository.

## Pipeline

| Prefix | What it does |
|---|---|
| `0_*` | TRUST4 / arcasHLA job generation and HLA genotyping from bulk and 10x data |
| `1_*` | Nerve and GBS reference datasets, myelin protein fragmentation, NetMHCIIpan peptide–MHC binding |
| `2_*` | OmniScope repertoire formatting and `cell2tcr` clonotyping |
| `3_*` | TCRfish: matching cohort repertoires against myelin-specific reference clones, then structural scoring |
| `4_*` | Paper figures and motif logos |
| `5_*` | CellRanger-based TCRfish runs |
| `6_*` | External-cohort validation (COVID challenge, COMBAT) |

## Structural screen

`3_11`–`3_14` build and score the AlphaFold 3 panel.

- `af3_tcr_pmhc_c812/` — the 812-complex run: input generation, SLURM submission, PyMOL
  rendering (`render_panels.py`, `angle_sweep.py`) and the figure notebook's helpers.
- `af3_cresta_pair/` — two CRESTA triads re-folded through the same pipeline as an
  independent check on the feature extraction.
- `woods2026/scripts/` — reproduction of the published validation AUC from the CRESTA
  class II benchmark (Súkeníková / Woods 2026).

`3_14_fold_pae_iptm_woods.ipynb` holds the classifier, its operating threshold and the
honest in-sample error rates. Read those before quoting any hit: at the threshold the
false-positive rate is 0.157, and 132 of the 812 complexes cross it against 128 expected
if none of them bound. The screen-wide count carries no signal — only the concentration
of hits inside a single peptide × allele group does.

## Validation panel

`validation_panel/` and `validation_plan_PMP2_81-95_DRB1-1101.docx` cover the one target
that survived multiple-testing correction: PMP2 (P2) 81–95 `TKSIVTLQRGSLNQV` on
HLA-DRB1*11:01, flagged for 18 of 30 modelled TCRs (BH q = 2 × 10⁻⁶).

- `thimble_in.tsv` / `thimble_out.tsv` — Thimble (Stitchr) input and full-length TRA/TRB
  constructs for 21 TCRs: 18 predicted binders, 2 matched predicted non-binders from the
  same peptide, allele and donors, and MS2-3C8 (PDB 3O6F) as a published autoreactive
  positive control.
- `construct_table.csv` — per-construct variable domains, lengths and prediction scores.
- `p2_group_all30.csv` — all 30 TCRs modelled on the target, flagged and unflagged.

The plan sets out the caveats in full. In short: the 18 TCRs are neighbours of only 8
reference clones so they are not independent observations, every one is a singleton with
no clonal expansion, 17 of 18 come from two donors, and both the HLA restriction and the
peptide–MHC binding are predicted rather than measured.

## Environment

Micromamba envs on the HPC: `scanpy` (analysis, Stitchr/Thimble), `stcrpy` (PyMOL, gemmi),
`hla`, `cell2tcr`, `scVI`. SLURM jobs run under `TEICHLAB-SL2-GPU` on the ampere partition.
