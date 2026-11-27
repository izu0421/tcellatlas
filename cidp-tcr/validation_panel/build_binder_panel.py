"""Binder-only discovery panel: every predicted binder reachable with N APC lines.

Objective is discovery, not calibration of the score, so no construct is spent on a
predicted non-binder. Cost is then driven by APC lines (distinct alleles) and peptide
syntheses; TCR constructs are reusable across every pMHC on the plate.

Alleles are added greedily by the number of flagged wells they carry. 131 of the 132
flagged wells are DRB1, so the APC lines are single-beta-chain transfectants (DRA1*01:01
is invariant) or donor B-LCLs - no DQ alpha/beta pairing needed.

  N=2   54 binder wells,  38 constructs,  6 peptides   (both alleles carried by donor ALLY)
  N=3   71 binder wells,  49 constructs,  9 peptides
  N=17 132 binder wells,  95 constructs, 26 peptides   (everything flagged)

Run (scanpy env):  python -I build_binder_panel.py [N_APC_LINES]
Out: binder_panel_N<n>/{assay_matrix.csv,constructs.csv,peptides.csv,apc_lines.csv,
                        thimble_in.tsv,thimble_out.tsv}
"""
import subprocess
import sys
from pathlib import Path

import pandas as pd

TCR = Path("/rfs/project/rfs-iCNyzSAaucw/yzy21/yy/cidp/tcr")
BASE = TCR / "dt_out" / "validation_panel"
BIN = Path(sys.executable).parent
THR = 0.630

# MS2-3C8 (PDB 3O6F): DR4-restricted autoreactive control. Only meaningful if DRB1*04:01
# is among the APC lines, which it is for N >= 2.
PC = dict(TCR_name="PC_MS2-3C8", TRAV="TRAV26-2*01", TRAJ="TRAJ32*01", TRA_CDR3="CTVYGGATNKLIF",
          TRBV="TRBV20-1*01", TRBJ="TRBJ1-6*01", TRB_CDR3="CSARGGSYNSPLHF")
IN_COLS = ["TCR_name", "TRAV", "TRAJ", "TRA_CDR3", "TRBV", "TRBJ", "TRB_CDR3", "TRAC", "TRBC",
           "TRA_leader", "TRB_leader", "Linker", "Link_order",
           "TRA_5_prime_seq", "TRA_3_prime_seq", "TRB_5_prime_seq", "TRB_3_prime_seq"]


def main(n_apc=3):
    out = BASE / f"binder_panel_N{n_apc}"
    out.mkdir(parents=True, exist_ok=True)

    f = pd.read_csv(TCR / "af3_tcr_pmhc_c812/fold_hits_vs_woods.csv")
    p = pd.read_csv(TCR / "af3_tcr_pmhc_c812/af3_panel_c812.csv")
    key = ["tcr_name", "peptide", "allele"]
    vj = p[key + ["v_b", "j_gene_b", "v_gene_a", "j_gene_a"]].drop_duplicates(key)
    f = f.merge(vj, on=key, how="left")

    hits = f[f.p_binder >= THR].copy()
    rank = hits.groupby("allele").size().sort_values(ascending=False)
    keep = rank.index[:n_apc].tolist()
    panel = hits[hits.allele.isin(keep)].copy()

    print(f"=== binder-only panel, {n_apc} APC line(s) ===")
    print("APC lines:", keep)
    print(f"binder wells      {len(panel)}  ({100*len(panel)/len(hits):.0f}% of all {len(hits)} flagged)")
    print(f"TCR constructs    {panel.tcr_name.nunique()}")
    print(f"peptides          {panel.peptide.nunique()}")
    print(f"donors            {panel.donor.nunique()}")
    print(f"antigens          {sorted(panel.antigen.dropna().unique())}")
    print(f"p_binder range    {panel.p_binder.min():.3f} - {panel.p_binder.max():.3f}")

    tcrs = (panel.sort_values("p_binder", ascending=False).drop_duplicates("tcr_name")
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
    assert built.Linked_nt.notna().all() and len(built) == len(tin)
    print(f"\nThimble: {len(built)} constructs, all linked; insert "
          f"{built.Linked_nt.str.len().min()}-{built.Linked_nt.str.len().max()} bp")

    panel[["tcr_name", "donor", "antigen", "epitope", "peptide", "allele", "rank_EL",
           "p_binder", "pae_tcr_pep", "iptm_tcr_pep", "dist", "ref_cdr3_b_aa",
           "cdr3_b_aa", "cdr3_a"]].sort_values("p_binder", ascending=False).to_csv(
        out / "assay_matrix.csv", index=False)
    tcrs.to_csv(out / "constructs.csv", index=False)
    (panel.groupby(["antigen", "epitope", "peptide"], dropna=False).size()
          .rename("binder_wells").reset_index().to_csv(out / "peptides.csv", index=False))
    (panel.groupby("allele").agg(binder_wells=("tcr_name", "size"),
                                 tcrs=("tcr_name", "nunique"),
                                 peptides=("peptide", "nunique")).reset_index()
          .to_csv(out / "apc_lines.csv", index=False))
    print("wrote", out)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
