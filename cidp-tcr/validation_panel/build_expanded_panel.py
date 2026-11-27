"""Expanded validation panel: the top-K peptide x allele groups, not just one target.

Rationale: the screen's false-positive rate is high (0.157), so a single-group experiment
cannot tell "this target was a false lead" from "the score means nothing in our data".
Testing several groups, each with its own predicted non-binders, measures precision
against score empirically instead of trusting the CRESTA PPV of 0.401.

Economics: a TCR construct is reusable across peptide x MHC, so constructs = distinct TCRs
while assay wells = TCR x pMHC. Cost is driven by APC lines (distinct alleles) and peptide
syntheses, not by the number of wells.

K is the number of peptide x allele groups, ranked by predicted-binder count.
  K=4   47 binders,  68 TCRs, 4 peptides, 2 alleles  (both carried by donor ALLY)
  K=8   67 binders, 110 TCRs, 6 peptides, 5 alleles

Run (scanpy env):  python -I build_expanded_panel.py [K]
Out: expanded_panel_K<k>/{assay_matrix.csv,thimble_in.tsv,thimble_out.tsv,constructs.csv}
"""
import subprocess
import sys
from pathlib import Path

import pandas as pd

TCR = Path("/rfs/project/rfs-iCNyzSAaucw/yzy21/yy/cidp/tcr")
BASE = TCR / "dt_out" / "validation_panel"
BIN = Path(sys.executable).parent
THR = 0.630

# MS2-3C8 (PDB 3O6F): DR4-restricted autoreactive control, rides on the DRB1*04:01 APC line.
PC = dict(TCR_name="PC_MS2-3C8", TRAV="TRAV26-2*01", TRAJ="TRAJ32*01", TRA_CDR3="CTVYGGATNKLIF",
          TRBV="TRBV20-1*01", TRBJ="TRBJ1-6*01", TRB_CDR3="CSARGGSYNSPLHF")
IN_COLS = ["TCR_name", "TRAV", "TRAJ", "TRA_CDR3", "TRBV", "TRBJ", "TRB_CDR3", "TRAC", "TRBC",
           "TRA_leader", "TRB_leader", "Linker", "Link_order",
           "TRA_5_prime_seq", "TRA_3_prime_seq", "TRB_5_prime_seq", "TRB_3_prime_seq"]


def main(K=8):
    out = BASE / f"expanded_panel_K{K}"
    out.mkdir(parents=True, exist_ok=True)

    f = pd.read_csv(TCR / "af3_tcr_pmhc_c812/fold_hits_vs_woods.csv")
    p = pd.read_csv(TCR / "af3_tcr_pmhc_c812/af3_panel_c812.csv")
    f["hit"] = f.p_binder >= THR

    key = ["tcr_name", "peptide", "allele"]
    vj = p[key + ["v_b", "j_gene_b", "v_gene_a", "j_gene_a"]].drop_duplicates(key)
    f = f.merge(vj, on=key, how="left")

    grp = (f.groupby(["peptide", "allele"])
             .agg(n=("tcr_name", "nunique"), hits=("hit", "sum")).reset_index()
             .sort_values("hits", ascending=False))
    top = grp.head(K).reset_index(drop=True)
    top["group_rank"] = top.index + 1
    panel = f.merge(top[["peptide", "allele", "group_rank"]], on=["peptide", "allele"])

    print(f"=== expanded panel, K={K} ===")
    print(top.to_string(index=False))
    print(f"\nTCR constructs        {panel.tcr_name.nunique()}")
    print(f"assay wells (TCRxpMHC){len(panel):>5}")
    print(f"predicted binders     {int(panel.hit.sum())}")
    print(f"predicted non-binders {int((~panel.hit).sum())}")
    print(f"peptides              {panel.peptide.nunique()}  {sorted(panel.peptide.unique())}")
    print(f"APC lines (alleles)   {panel.allele.nunique()}  {sorted(panel.allele.unique())}")
    print(f"donors                {panel.donor.nunique()}")

    # one row per TCR for the construct build; keep its best score for ordering priority
    tcrs = (panel.sort_values("p_binder", ascending=False)
                 .drop_duplicates("tcr_name")
                 [["tcr_name", "donor", "v_b", "j_gene_b", "v_gene_a", "j_gene_a",
                   "cdr3_b_aa", "cdr3_a", "p_binder", "dist", "ref_cdr3_b_aa"]])
    rows = []
    for _, r in tcrs.iterrows():
        for c, v in [("cdr3_a", r.cdr3_a), ("cdr3_b", r.cdr3_b_aa)]:
            assert isinstance(v, str) and v[0] == "C" and v[-1] in "FW", (r.tcr_name, c, v)
        rows.append(dict(TCR_name=r.tcr_name, TRAV=r.v_gene_a, TRAJ=r.j_gene_a, TRA_CDR3=r.cdr3_a,
                         TRBV=r.v_b, TRBJ=r.j_gene_b, TRB_CDR3=r.cdr3_b_aa))
    rows.append(PC)
    tin = pd.DataFrame(rows).reindex(columns=IN_COLS).fillna("")
    tin["Linker"], tin["Link_order"] = "P2A", "BA"
    fin, fout = out / "thimble_in.tsv", out / "thimble_out.tsv"
    tin.to_csv(fin, sep="\t", index=False)

    r = subprocess.run([str(BIN / "thimble"), "-in", str(fin), "-o", str(fout),
                        "-r", "ab", "-s", "HUMAN"], capture_output=True, text=True)
    r.check_returncode()
    built = pd.read_csv(fout, sep="\t")
    assert built.Linked_nt.notna().all(), "a construct failed to link"
    assert len(built) == len(tin), (len(built), len(tin))
    print(f"\nThimble: {len(built)} constructs, all linked into a single TRB-P2A-TRA ORF")
    print("insert bp: %d-%d" % (built.Linked_nt.str.len().min(), built.Linked_nt.str.len().max()))

    panel["role"] = panel.hit.map({True: "predicted_binder", False: "predicted_non_binder"})
    panel[["tcr_name", "donor", "group_rank", "antigen", "epitope", "peptide", "allele",
           "rank_EL", "p_binder", "pae_tcr_pep", "iptm_tcr_pep", "dist", "ref_cdr3_b_aa",
           "cdr3_b_aa", "cdr3_a", "role"]].sort_values(
        ["group_rank", "p_binder"], ascending=[True, False]).to_csv(out / "assay_matrix.csv", index=False)
    tcrs.to_csv(out / "constructs.csv", index=False)
    top.to_csv(out / "groups.csv", index=False)
    print("\nwrote", out)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
