# Validation panel options

Four panels are built and ready to order from. Which one to use depends on whether the
experiment is meant to **find binders** or to **calibrate the score**. They are different
experiments and they size differently.

All constructs use the existing VectorBuilder cassette — piggyBac, EF1A, TRB-P2A-TRA with
murinised constants — and every one links into a single ORF of 1,791–1,857 bp. Only the
variable domains go to the vendor.

## The economics

A TCR construct is reusable across peptide × MHC: a TCR line can be screened against any
number of peptide-pulsed APCs, and 26 of the 95 flagged TCRs are already flagged on more
than one pMHC (up to 5). So **constructs = distinct TCRs** while **wells = TCR × pMHC**.
Cost is driven by APC lines and peptide syntheses, not by well count.

131 of the 132 flagged wells are DRB1-restricted (one DQ), so APC lines are single
beta-chain transfectants against the invariant DRA1*01:01, or donor B-LCLs.

## Binder-only panels (discovery)

No construct is spent on a predicted non-binder. Alleles are added greedily by flagged-well
count.

| Panel | Binder wells | Constructs | Peptides | APC lines | Donors | Antigens |
|---|---|---|---|---|---|---|
| `binder_panel_N3` | 71 (54% of flagged) | 49 + control | 9 | DRB1\*11:01, \*04:01, \*11:04 | 8 | P0, P2 |
| `binder_panel_N17` | 132 (100%) | 95 + control | 26 | all 17 | 21 | P0, P2, PMP22 |

Yield curve across APC-line budgets: 1 line 33 wells, 2 lines 54, 3 lines 71, 4 lines 84,
5 lines 94, 17 lines 132.

### Expected yield

PPV scales with the base rate of genuine myelin-reactive pairs, which is unknown. CRESTA's
0.401 precision comes from a curated benchmark where 14.3% of triads were cognate; this
panel is speculative reactivities, so the real base rate is likely a few percent at most.

| True base rate | PPV | Hits from 71 wells | Hits from 132 |
|---|---|---|---|
| 14.3% (CRESTA) | 0.401 | 28 | 53 |
| 5% | 0.174 | 12 | 23 |
| 2% | 0.076 | 5 | 10 |
| 1% | 0.039 | 3 | 5 |
| 0.5% | 0.020 | 1.4 | 2.6 |

Probability of finding at least one true binder: at a 1% base rate, 0.94 for N=3 and 0.995
for N=17; at 0.5%, 0.76 and 0.93. The panels are well sized for discovery even under
pessimistic assumptions.

## Calibration panels (measuring whether the score means anything)

These keep the predicted non-binders inside each group, which is what makes precision and
false-positive rate measurable.

| Panel | Binders | Non-binders | Constructs | Peptides | APC lines | Power* |
|---|---|---|---|---|---|---|
| `expanded_panel_K4` | 47 | 105 | 68 + control | 4 | 2 | 0.97 |
| `expanded_panel_K8` | 67 | 161 | 110 + control | 6 | 5 | 1.00 |

\* probability of rejecting "the score is noise" if the CRESTA PPV transfers. The
superseded single-target design (20 constructs, 1 peptide, 1 MHC, in
`validation_plan_PMP2_81-95_DRB1-1101.docx`) had power 0.63 and could not measure the
false-positive rate at all — its 2 negative controls give a confidence interval of ±0.42.

Power figures assume the TCRs are independent draws. They are not: they are neighbours of a
small set of Guillain-Barré reference clones, so treat these as upper bounds.

## Statistical standing of the groups

Only one peptide × allele group survives Benjamini-Hochberg correction across the 45 groups
with n ≥ 5: **PMP2 (P2) 81–95 `TKSIVTLQRGSLNQV` on HLA-DRB1\*11:01**, flagged for 18 of 30
TCRs, q = 2 × 10⁻⁶. Every other group sits at q ≥ 0.19 and is not an established signal.

Panel-wide, 132 of the 812 modelled complexes cross the threshold against 128 expected if
none of them bound. The screen-wide count carries no signal; only the concentration inside
that one group does.

## Controls that cost nothing extra

Whichever panel is used, the same constructs should be run with no-peptide and
irrelevant-peptide wells on the same plate and the same APC lines. These are not extra
orders, and without them a responding well cannot be distinguished from alloreactivity or
background. MS2-3C8 (PDB 3O6F), the DR4-restricted autoreactive positive control, is
included in every panel and is only meaningful where DRB1\*04:01 is among the APC lines.

## Files per panel

| File | Contents |
|---|---|
| `assay_matrix.csv` | One row per TCR × pMHC well, with scores and CDR3s |
| `constructs.csv` | One row per TCR to order |
| `thimble_in.tsv` / `thimble_out.tsv` | Thimble input and full-length TRA/TRB plus the linked ORF |
| `peptides.csv` | Peptides to synthesise, with well counts (binder panels) |
| `apc_lines.csv` | APC lines needed, with well counts (binder panels) |
| `groups.csv` | The peptide × allele groups included (calibration panels) |

Regenerate any tier with `python -I build_binder_panel.py <N_APC_LINES>` or
`python -I build_expanded_panel.py <K_GROUPS>`.
