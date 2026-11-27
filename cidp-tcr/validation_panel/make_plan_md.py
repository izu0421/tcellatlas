"""Generate the validation-plan markdown from the verified JSON, for pandoc -> docx."""
import json
from pathlib import Path

SP = Path("/rds/project/rds-C9woKbOCf2Y/yzy21/yy/tmp/claude-17679/"
          "-rfs-project-rfs-iCNyzSAaucw-yzy21-yy-cidp/c3950d53-6244-4283-83cf-707721e0d2bc/scratchpad")
D = json.load(open(SP / "plan_data.json"))
S = D["sizes"]


def pipe(rows, widths, header):
    """Pipe table; `widths` sets the relative column widths pandoc gives the docx."""
    out = ["| " + " | ".join(h.ljust(w) for h, w in zip(header, widths)) + " |",
           "|" + "|".join("-" * (w + 2) for w in widths) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(c).ljust(w) for c, w in zip(r, widths)) + " |")
    return "\n".join(out) + "\n"


L = []
A = L.append

A("""---
title: "Validation plan: candidate myelin-reactive TCRs in CIDP"
subtitle: "Testing one target --- PMP2 (P2) 81--95 on HLA-DRB1*11:01 --- with 18 predicted-binding TCRs, 2 matched predicted non-binders, and a published autoreactive positive control"
date: "26 November 2026"
---
""")

# ---------------------------------------------------------------- 1
A("# 1. What this plan is for\n")
A("The computational screen has produced one target worth testing at the bench. Everything below is "
  "built around a single question: do T cells carrying the predicted TCRs respond to PMP2 81--95 "
  "presented on HLA-DRB1\\*11:01?\n")
A("A positive result would be the first direct evidence that CIDP patients carry T cells recognising a "
  "peripheral-nerve myelin peptide on their own class II allele. A negative result is also informative, "
  "and is the more likely outcome --- **section 3** sets out why the screen on its own cannot carry this claim.\n")
A("This plan covers the constructs, the controls, the assay and the decision rule. It does not cover "
  "ethics, consent or sample scheduling.\n")

# ---------------------------------------------------------------- 2
A("# 2. The target\n")
A(pipe([
    ["Antigen", "PMP2 / myelin P2 protein (UniProt P02689)"],
    ["Peptide", "TKSIVTLQRGSLNQV --- residues 81--95, confirmed against the local P02689 sequence"],
    ["Restricting molecule", "HLA-DRB1\\*11:01 (with DRA1\\*01:01)"],
    ["Predicted peptide binding", "NetMHCIIpan 4.2 %rank_EL 0.9 --- *strong* for every TCR in the group"],
    ["TCRs modelled on this pair", "30"],
    ["Flagged as binder-like", "**18 of 30 (0.600)**"],
    ["Enrichment vs the screen-wide false-positive rate", "binomial *p* = 4.2 x 10^-8^, Benjamini--Hochberg *q* = 2 x 10^-6^"],
    ["Donors contributing", "ALLY 10, PHST 7, AH 1"],
], [26, 62], ["Field", "Value"]))
A("Table 1. The one target carried forward. The *q* value is across all 45 peptide x allele groups with "
  "at least 5 modelled TCRs; this is the only group that survives correction.\n")

A("Two confounder checks support the peptide--allele pairing rather than the allele or the peptide alone:\n")
A("- Within DRB1\\*11:01 only, this peptide is flagged for 0.600 of its TCRs against 0.174 for all other "
  "peptides on the same allele (Fisher odds ratio 7.10, *p* = 2.2 x 10^-5^). The signal is not simply "
  "\"DRB1\\*11:01 models score well\".\n"
  "- The same peptide on other alleles is flagged at 4/12 on DRB1\\*11:04, 5/10 on DRB1\\*13:01 and 3/3 on "
  "DRB1\\*14:54 --- a consistent direction across related DR molecules, which argues the peptide itself is "
  "doing work.\n")
A("All three donors carry the allele in their own genotype, so the restriction being tested is one each "
  "donor could have been primed on: PHST DRB1\\*11:01/\\*15:01, ALLY DRB1\\*04:01/\\*11:01, "
  "AH DRB1\\*03:01/\\*11:01.\n")

# ---------------------------------------------------------------- 3
A("# 3. Why this needs a bench experiment\n")
A("The structural classifier is calibrated on the CRESTA class II benchmark (Sukenikova / Woods 2026: "
  "1,433 TCR--peptide--MHC triads, 205 cognate). Its honest in-sample error rates at the operating "
  "threshold are:\n")
A(pipe([
    ["AUC (pooled)", "0.784", "Ranks better than chance, well short of decisive"],
    ["Threshold (Youden)", "*p* >= 0.630", "Chosen on these same rows, so optimistic"],
    ["False-positive rate", "0.157", "Non-cognate triads wrongly flagged"],
    ["False-negative rate", "0.371", "Cognate triads missed"],
    ["Sensitivity", "0.629", ""],
    ["Precision (PPV)", "0.401", "Of flagged triads, ~2 in 5 are real at CRESTA's 14% base rate"],
    ["Accuracy", "0.812", "**Below** the 0.857 majority-class baseline --- not a success metric here"],
], [22, 12, 50], ["Metric", "Value", "Reading"]))
A("Table 2. Classifier performance at the operating point. Threshold and metrics were derived on the "
  "same rows, so these are the optimistic end of the range.\n")

A("The single most important number in this plan: **132 of our 812 modelled complexes cross the "
  "threshold, and the number expected to cross it if none of them bound at all is 128.** The "
  "screen-wide count is indistinguishable from noise. It follows that no individual flagged complex is "
  "evidence of anything on its own, and the only informative signal is the *concentration* of flags "
  "inside one peptide x allele group --- which is the statistic in Table 1, and the reason only one "
  "target is going to the bench.\n")

A("## Independent check on the feature extraction\n")
A("Two CRESTA triads --- one cognate, one not, same peptide and identical MHC sequences --- were "
  "re-folded through our own AlphaFold 3 pipeline and scored with our own code:\n")
A(pipe([
    ["Cognate, DRB1\\*01:02, TLQSLGAEIAVE", "1.57", "1.83", "0.82", "0.77", "same side"],
    ["Non-cognate, same peptide and MHC", "19.20", "26.86", "0.43", "0.47", "same side"],
], [34, 10, 12, 11, 13, 10],
    ["CRESTA triad", "PAE ours", "PAE theirs", "ipTM ours", "ipTM theirs", "Verdict"]))
A("Table 3. Re-folding reproduces the published separation. The cognate complex lands at low interface "
  "PAE and high ipTM, the non-cognate one far away, and both fall on the same side of our threshold as "
  "in the original. Absolute PAE differs on the non-cognate complex (19.2 against 26.9): the magnitude "
  "is not reproducible, the classification is.\n")

# ---------------------------------------------------------------- 4
A("# 4. What would make this a false lead\n")
A("These are reasons the enrichment in Table 1 could be real as a statistic and still not mean the TCRs "
  "bind. They are stated here so a negative result is not a surprise.\n")
A("- **The 18 TCRs are not 18 independent observations.** They were selected by TCRdist <= 28 to "
  "Guillain--Barre myelin-specific reference clones (range 12--27 in this group) and are neighbours of "
  "only 8 distinct reference clones. Neighbours of the same clone share CDR3-beta motifs, so the "
  "binomial *p* value in Table 1 is anti-conservative --- probably substantially.\n"
  "- **Every one of the 18 is a singleton.** All have n_cells = 1 in the repertoire data: there is no "
  "clonal expansion supporting any of them, which is what you would want to see for a disease-driving "
  "T cell.\n"
  "- **Donor concentration.** 17 of 18 come from two donors (ALLY and PHST), so this is close to a "
  "two-subject observation.\n"
  "- **The restriction is inferred, not measured.** The reference paper annotates its clones to a class "
  "II locus only (HLA-DR/DQ/DP), never an allele. The allele here is the donor's own DRB1 from arcasHLA "
  "typing combined with that locus annotation.\n"
  "- **Peptide--MHC binding is predicted, not measured.** %rank_EL 0.9 is a NetMHCIIpan output. If PMP2 "
  "81--95 does not actually load onto DRB1\\*11:01, every TCR in the panel scores negative for a reason "
  "that has nothing to do with the TCR.\n")
A("**Mitigation.** The two matched predicted non-binders in section 5 come from the same peptide, the "
  "same allele and the same donors as the 18, so they control for everything above except the per-TCR "
  "prediction itself. A panel where the 18 and the 2 behave identically is a negative result for the "
  "prediction, not for the target.\n")

# ---------------------------------------------------------------- 5
A("# 5. Constructs\n")
A("## 5.1 Cassette --- reusing the existing design\n")
A("The 11 vectors already in hand were checked against the vendor record for VB260826-1624frt. The "
  "architecture is sound and is being reused unchanged:\n")
A(pipe([
    ["Backbone", "piggyBac transposon, mammalian expression; 8,715 bp total"],
    ["TCR cassette", "EF1A promoter -> Kozak -> TRB--P2A--TRA with murinised, codon-optimised constants (mTRAC / mTRBC, \"m_opt\") -> BGH pA"],
    ["Insert size", "1,791 bp = 597 codons, consistent with a complete single ORF carrying full-length transmembrane-anchored constant domains"],
    ["Selection", "SFFV -> Puro (mammalian); ampicillin (bacterial)"],
], [16, 72], ["Element", "Detail"]))
A("Table 4. The existing cassette, as recorded by the vendor for vector 1 of 11.\n")

A("**Open item: the insert identities of the 11 vectors are not recorded anywhere in the repository.** "
  "The vendor page exposes only the component name (`BEAM_R01_TRB-P2A-TRA_mTRAC_mTRBC(m_opt)`), with no "
  "clone, V/J genes or CDR3s, and no file on disk maps R01--R11 to a TCR. The closest candidate list on "
  "disk holds 7 *testable* TCRs, not 11, so it is not the source. Before ordering anything new: download "
  "the GenBank files for all 11, translate each insert, split at P2A and read off the CDR3s --- then "
  "compare against Tables 6b and 6c so nothing is ordered twice.\n")
vec = D["vectors"]
rows = []
for i in range(4):
    r = []
    for j in (i, i + 4, i + 8):
        r += [str(vec[j]["item"]), vec[j]["vid"]] if j < len(vec) else ["", ""]
    rows.append(r)
A(pipe(rows, [3, 18, 3, 18, 3, 18], ["#", "Vector ID", "#", "Vector ID", "#", "Vector ID"]))
A("Table 5. The 11 existing vectors. All share the cassette in Table 4; the encoded TCRs are the open "
  "item above.\n")

A("## 5.2 New constructs\n")
A(f"21 constructs were built with Thimble 1.3.1 (Stitchr) against IMGT human germline, in the same "
  f"TRB--P2A--TRA order and with the same P2A linker as the existing vectors. All 21 translate to a "
  f"single open reading frame with the P2A motif intact. Variable domains are "
  f"{S['tra_var'][0]}--{S['tra_var'][1]} aa (TRA) and {S['trb_var'][0]}--{S['trb_var'][1]} aa (TRB); the "
  f"clone-specific payload is {S['payload'][0]}--{S['payload'][1]} aa, and the full human-constant ORF is "
  f"{S['orf_nt'][0]}--{S['orf_nt'][1]} bp against the existing cassette's 1,791 bp. Only the variable "
  f"domains need to go to the vendor --- the murinised constants come from the existing cassette.\n")
A("*Note on V/J alleles: the repertoire data calls genes, not alleles, so Thimble defaulted to \\*01 "
  "throughout and warned accordingly. This affects framework residues, not the CDR3.*\n")

ROLE = {"tier1": "binder", "negative": "**non-binder**", "positive_control": "**control**"}
A(pipe([[c["name"], c["donor"], ROLE[c["role"]], c["dist"], c["p"], c["iptm"], c["pae"]]
        for c in D["constructs"]],
       [15, 7, 13, 9, 7, 6, 6],
       ["Construct", "Donor", "Predicted", "TCRdist", "*p*", "ipTM", "PAE"]))
A("Table 6a. The validation panel and its predictions. *p* is the classifier output (threshold 0.630); "
  "ipTM and PAE are the predicted TCR--peptide interface confidence and error. TCRdist is the distance "
  "to the nearest Guillain--Barre reference clone. The two non-binders are matched to the binders on "
  "peptide, allele and donor; the control is section 6.\n")

A(pipe([[c["name"]] + c["trb"].split(" / ") + [c["cdr3b"]] for c in D["constructs"]],
       [16, 12, 10, 19], ["Construct", "TRBV", "TRBJ", "CDR3-beta"]))
A("Table 6b. Beta chains to order.\n")
A(pipe([[c["name"]] + c["tra"].split(" / ") + [c["cdr3a"]] for c in D["constructs"]],
       [16, 14, 10, 19], ["Construct", "TRAV", "TRAJ", "CDR3-alpha"]))
A("Table 6c. Alpha chains to order. Full-length chains and the linked TRB--P2A--TRA ORF for every "
  "construct are in `dt_out/validation_panel/thimble_out.tsv` (section 10).\n")

# ---------------------------------------------------------------- 6
A("# 6. Positive control\n")
A("A viral-antigen control such as HA1.7 would report only that the assay can detect a strong agonist. "
  "The claim being tested is that a *self*-peptide on a patient's own class II allele is recognised, so "
  "the control should be the same kind of object: a human autoreactive class II TCR with a published "
  "structure, a measured affinity and demonstrated pathogenicity. MS2-3C8 (PDB 3O6F) is that control.\n")
A(pipe([
    ["TCR clone", "MS2-3C8 --- TRAV26-2 / TRAJ32 and TRBV20-1 / TRBJ1-6"],
    ["Origin", "Repeatedly isolated from the peripheral blood of a relapsing--remitting MS patient over 2 years (Muraro et al. 1997)"],
    ["Epitope", "MBP 111--129, an immunodominant MBP epitope in HLA-DR4-positive MS patients"],
    ["Restriction", "HLA-DRB1\\*04:01 with DRA\\*01:01"],
    ["Affinity", "*K*~D~ 5.0--5.5 µM by SPR --- the high end of the TCR range; tighter than the anti-viral class II TCR HA1.7 (40 µM) and far tighter than the autoimmune TCRs 3A6 and Ob.1A12 (>100 µM)"],
    ["Pathogenicity", "Humanised DR4 TCR-transgenic mice develop EAE on adoptive transfer without antigen administration"],
    ["Structure", "PDB 3O6F, X-ray, 2.80 Å (Yin et al., *EMBO J* 2011;30:1137--1148; PMID 21297580)"],
], [16, 72], ["Field", "Value"]))
A("Table 7. The positive control. All values are from the primary publication and the PDB entry.\n")

A("## 6.1 Peptide to order\n")
A("MBP 111--129 = **LSRFSWGAEGQRPGFGYGG**. This was read off the local human MBP sequence (UniProt "
  "P02686), where it sits at residues 245--263. The numbering used in the literature is the 18.5 kDa MBP "
  "isoform, which runs 134 residues ahead of P02686 --- state this explicitly on the order, because "
  "\"MBP 111--129\" taken against the P02686 entry gives a completely different peptide.\n")
A("The crystallised construct used a shorter peptide, MBP 114--126 (**FSWGAEGQRPGFG**), fused to the "
  "DR-beta N-terminus by a 16-mer linker; the authors state it is indistinguishable from MBP 111--129 "
  "for MHC binding and T-cell stimulation. Order the 19-mer; the 13-mer is the fallback if solubility "
  "is a problem.\n")

A("## 6.2 Construct verification\n")
A("The control was rebuilt from germline through the same Thimble pipeline as the test panel, then "
  "compared back to the chains deposited in 3O6F:\n")
A("- **TRA** --- identical to the deposited chain across all 206 residues, zero mismatches.\n"
  "- **TRB** --- identical across all 245 residues except two positions, both cysteines the depositors "
  "mutated (C->A at 11, C->S at 189) to make a soluble, bacterially refolded protein. The germline "
  "cysteines are the right choice here: the interchain disulphide is needed for a surface-expressed "
  "TCR. Rebuilding against TRBC2 rather than TRBC1 accounts for the other four apparent differences, "
  "and is moot once the constant is murinised.\n")
A("The variable domains going into the vector are therefore the crystallised clone, and the only "
  "deliberate departures are the two engineering mutations we do not want.\n")

A("## 6.3 The control does not test the target restriction\n")
A("MS2-3C8 is DR4-restricted; the target is DRB1\\*11:01. The control reports that the assay, the "
  "cassette and the reporter work --- not that DRB1\\*11:01 presentation works. Plan the "
  "antigen-presenting cells accordingly. **ALLY is DRB1\\*04:01/\\*11:01**, so a B-LCL from that donor "
  "presents both the control peptide and the test peptide and one APC line covers both arms. Otherwise "
  "two single-allele lines are needed, and the DRB1\\*11:01 line is the one that must not be missing.\n")

# ---------------------------------------------------------------- 7
A("# 7. Assay\n")
A(pipe([
    ["Effector", "A TCR-null human T cell line (J.RT3-T3.5 or Jurkat 76) carrying an NFAT reporter. The TCR-null background matters: murinised constants reduce mispairing with an endogenous human TCR but do not remove the endogenous receptor, and a parental Jurkat will also respond through it."],
    ["Expression QC", "Stain for mouse TCR-beta. This is the practical payoff of the murinised constants --- surface expression is measurable per construct before any antigen is added, so a non-responding construct can be told apart from a non-expressed one."],
    ["APC", "DRB1\\*11:01-positive: a single-allele transfectant, or a donor-derived B-LCL (ALLY covers DR4 and DR11, see 6.3)."],
    ["Antigen", "Synthetic 15-mer TKSIVTLQRGSLNQV across a dose range (suggest 0.01--30 µM, half-log steps), peptide-pulsed APC."],
    ["Readout", "NFAT reporter (GFP or luciferase) as primary; surface CD69 and CD137 by flow as an orthogonal confirmation."],
    ["Specificity controls", "No-peptide and irrelevant-peptide arms on every plate; anti-HLA-DR blocking antibody on any responder; anti-CD3 as the per-construct maximum."],
], [16, 72], ["Component", "Choice and reason"]))
A("Table 8. Assay configuration. The expression QC row is what makes a negative result interpretable.\n")
A("*The existing cassette carries puromycin selection but no fluorescent reporter, so the activation "
  "readout has to come from a reporter line or from surface staining --- it cannot come from the vector.*\n")

# ---------------------------------------------------------------- 8
A("# 8. Decision rule, fixed in advance\n")
A("Pre-specifying this matters more than usual here, because section 3 shows the screen produces about "
  "as many flags as chance would.\n")
A("1. A construct scores **positive** if its response exceeds the mean + 3 SD of its own no-peptide "
  "wells, is dose-dependent across at least three concentrations, and is reduced by anti-HLA-DR "
  "blocking.\n"
  "2. A construct is **uninterpretable**, not negative, if mouse TCR-beta staining shows no surface "
  "expression.\n"
  "3. The panel **supports the target** if the 18 predicted binders score positive at a materially "
  "higher rate than the 2 matched non-binders and the irrelevant-peptide arm.\n")
A("**Expected yield.** At the classifier's precision of 0.401, 18 constructs would give roughly 7 "
  "positives if the group's enrichment reflects real binding. If the enrichment is an artefact of the "
  "selection correlations in section 4, the expectation is closer to the 0.157 false-positive rate, or "
  "about 3. Those two outcomes are distinguishable with this panel size; finer estimates of the "
  "response rate are not. Do not plan to quote a precision figure from 18 constructs.\n")

# ---------------------------------------------------------------- 9
A("# 9. Before anything is ordered\n")
A("1. Recover the inserts of the 11 existing vectors from the vendor GenBank files and cross-check "
  "against Tables 6b and 6c, so no TCR is ordered twice (section 5.1).\n"
  "2. Confirm the diagnosis of donors **ALLY** and **AH**. PHST is a CIDP patient; the other two are "
  "cohort donors whose disease status is not recorded in the analysis files, and 10 of the 18 TCRs come "
  "from ALLY. If ALLY is not a CIDP patient, the claim this plan tests changes substantially.\n"
  "3. Confirm a DRB1\\*11:01-positive APC is actually available, and decide between the single-allele "
  "transfectant and the donor B-LCL.\n"
  "4. Decide whether to measure PMP2 81--95 binding to DRB1\\*11:01 first. A cheap peptide--MHC binding "
  "assay would make a whole-panel negative interpretable, and would otherwise leave it ambiguous "
  "(section 4).\n")

# ---------------------------------------------------------------- 10
A("# 10. Files\n")
A(pipe([
    ["`dt_out/validation_panel/thimble_in.tsv`", "Thimble input: V/J genes and CDR3s for all 21 constructs"],
    ["`dt_out/validation_panel/thimble_out.tsv`", "Full TRA/TRB nucleotide and amino-acid sequences, and the linked TRB--P2A--TRA ORF"],
    ["`dt_out/validation_panel/construct_table.csv`", "Per-construct variable domains, lengths, constant genes and prediction scores --- the source for Tables 6a-6c"],
    ["`dt_out/validation_panel/panel_selection.csv`", "The 20 selected TCRs with full prediction metrics"],
    ["`dt_out/validation_panel/p2_group_all30.csv`", "All 30 TCRs modelled on PMP2 81--95 / DRB1\\*11:01, flagged and unflagged"],
    ["`3_14_fold_pae_iptm_woods.ipynb`", "Classifier, threshold, error rates and the CRESTA comparison (Tables 2 and 3)"],
    ["`af3_tcr_pmhc_c812/`", "The 812-complex AlphaFold 3 run and its confidence metrics"],
], [40, 58], ["Path (under `cidp/tcr/`)", "Contents"]))
A("Table 9. Where the numbers come from. Every figure quoted in this document is reproducible from "
  "these files.\n")

(SP / "plan.md").write_text("\n".join(L))
print("wrote", SP / "plan.md", len("\n".join(L)), "chars")
