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

## Validation panels

**Start with [`validation_panel/PANEL_OPTIONS.md`](validation_panel/PANEL_OPTIONS.md)**,
which compares the four built panels, their cost drivers and their expected yield.

A TCR construct is reusable across peptide × MHC, so constructs = distinct TCRs while
assay wells = TCR × pMHC. Cost is driven by APC lines and peptide syntheses. 131 of the
132 flagged wells are DRB1-restricted.

| Panel | Purpose | Binder wells | Constructs | Peptides | APC lines |
|---|---|---|---|---|---|
| `binder_panel_N3/` | discovery | 71 | 49 + control | 9 | 3 |
| `binder_panel_N17/` | discovery, everything flagged | 132 | 95 + control | 26 | 17 |
| `expanded_panel_K4/` | calibration | 47 (+105 non-binders) | 68 + control | 4 | 2 |
| `expanded_panel_K8/` | calibration | 67 (+161 non-binders) | 110 + control | 6 | 5 |

The binder panels spend no construct on a predicted non-binder; the calibration panels
keep them, which is what makes precision and false-positive rate measurable.

Every panel includes MS2-3C8 (PDB 3O6F), a DR4-restricted autoreactive positive control,
meaningful only where DRB1\*04:01 is among the APC lines. All constructs link into a
single TRB-P2A-TRA ORF of 1,791–1,857 bp in the existing VectorBuilder cassette.

Regenerate any tier with `python -I validation_panel/build_binder_panel.py <N_APC_LINES>`
or `python -I validation_panel/build_expanded_panel.py <K_GROUPS>`.

### Superseded

`validation_plan_PMP2_81-95_DRB1-1101.docx` and the loose files at the top of
`validation_panel/` describe the original single-target design: 20 constructs, one peptide
(PMP2 81–95 `TKSIVTLQRGSLNQV`) on one MHC (HLA-DRB1\*11:01). That target is still the only
group surviving Benjamini-Hochberg correction (18 of 30 TCRs, q = 2 × 10⁻⁶), and the
document's assay design, controls and caveats all still apply. It was replaced because the
panel was too narrow: power 0.63 to show the score works at all, and two negative controls,
which cannot measure a false-positive rate. The caveats are worth reading in full — the
TCRs are neighbours of only 8 reference clones so they are not independent observations,
every one is a singleton with no clonal expansion, and both the HLA restriction and the
peptide–MHC binding are predicted rather than measured.

## Environment

Micromamba envs on the HPC: `scanpy` (analysis, Stitchr/Thimble), `stcrpy` (PyMOL, gemmi),
`hla`, `cell2tcr`, `scVI`. SLURM jobs run under `TEICHLAB-SL2-GPU` on the ampere partition.
