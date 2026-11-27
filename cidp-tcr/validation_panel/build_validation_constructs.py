"""Thimble constructs for the CIDP TCR validation panel.

Tier 1   the 18 AF3 hits on PMP2 81-95 TKSIVTLQRGSLNQV / DRB1*11:01 (p_binder >= 0.630)
Neg      the 2 lowest-ranked TCRs in the SAME peptide x allele group (matched predicted non-binders)
PC       MS2-3C8, the published MBP 111-129 / HLA-DR4 autoreactive TCR of PDB 3O6F

Cassette matches the 11 existing VectorBuilder plasmids: TRB-P2A-TRA, single ORF.
Run (scanpy env):  python -I build_validation_constructs.py
"""
import subprocess
import sys
from pathlib import Path

import pandas as pd

TCR = Path("/rfs/project/rfs-iCNyzSAaucw/yzy21/yy/cidp/tcr")
OUT = TCR / "dt_out" / "validation"
OUT.mkdir(parents=True, exist_ok=True)
BIN = Path(sys.executable).parent
THR = 0.630
PEPTIDE, ALLELE = "TKSIVTLQRGSLNQV", "DRB1*11:01"

# MS2-3C8, from the PDB 3O6F deposited chains (entity 3 = TRA, entity 4 = TRB).
# IMGT annotation on the entry: TRAV26-2*01 / TRAJ32*01 and TRBV20-1*01 / TRBJ1-6*01.
PC = dict(TCR_name="PC_MS2-3C8", TRAV="TRAV26-2*01", TRAJ="TRAJ32*01", TRA_CDR3="CTVYGGATNKLIF",
          TRBV="TRBV20-1*01", TRBJ="TRBJ1-6*01", TRB_CDR3="CSARGGSYNSPLHF")
PC_3O6F_TRA = ("GDAKTTQPNSMESNEEEPVHLPCNHSTISGTDYIHWYRQLPSQGPEYVIHGLTSNVNNRMASLAIAEDRKSSTLILHRATLRDAAVYYC"
               "TVYGGATNKLIFGTGTLLAVQPNIQNPDPAVYQLRDSKSSDKSVCLFTDFDSQTNVSQSKDSDVYITDKTVLDMRSMDFKSNSAVAWSN"
               "KSDFACANAFNNSIIPEDTFFPSPESSC")
PC_3O6F_TRB = ("VVSQHPSWVIAKSGTSVKIECRSLDFQATTMFWYRQFPKQSLMLMATSNEGSKATYEQGVEKDKFLINHASLTLSTLTVTSAHPEDSSFYIC"
               "SARGGSYNSPLHFGNGTRLTVTEDLKNVFPPEVAVFEPSEAEISHTQKATLVCLATGFYPDHVELSWWVNGKEVHSGVSTDPQPLKEQPAL"
               "NDSRYSLSSRLRVSATFWQNPRNHFRCQVQFYGLSENDEWTQDRAKPVTQIVSAEAWGRADC")

IN_COLS = ["TCR_name", "TRAV", "TRAJ", "TRA_CDR3", "TRBV", "TRBJ", "TRB_CDR3", "TRAC", "TRBC",
           "TRA_leader", "TRB_leader", "Linker", "Link_order",
           "TRA_5_prime_seq", "TRA_3_prime_seq", "TRB_5_prime_seq", "TRB_3_prime_seq"]


def group():
    f = pd.read_csv(TCR / "af3_tcr_pmhc_c812/fold_hits_vs_woods.csv")
    p = pd.read_csv(TCR / "af3_tcr_pmhc_c812/af3_panel_c812.csv")
    key = ["tcr_name", "peptide", "allele"]
    vj = p[key + ["v_b", "j_gene_b", "v_gene_a", "j_gene_a"]].drop_duplicates(key)
    g = f.merge(vj, on=key, how="left")
    g = g[(g.peptide == PEPTIDE) & (g.allele == ALLELE)].copy()
    assert len(g) == 30 and g.tcr_name.nunique() == 30, len(g)
    g["hit"] = g.p_binder >= THR
    assert g.hit.sum() == 18, g.hit.sum()
    g = g.sort_values("p_binder", ascending=False)
    hits = g[g.hit].copy()
    hits["role"] = "tier1"
    negs = g[~g.hit].tail(2).copy()                              # matched predicted non-binders
    negs["role"] = "negative"
    return pd.concat([hits, negs]), g


def thimble_input(sel):
    rows = []
    for _, r in sel.iterrows():
        for c, v in [("cdr3_a", r.cdr3_a), ("cdr3_b", r.cdr3_b_aa)]:
            assert isinstance(v, str) and v[0] == "C" and v[-1] in "FW", (r.tcr_name, c, v)
        rows.append(dict(TCR_name=r.tcr_name, TRAV=r.v_gene_a, TRAJ=r.j_gene_a, TRA_CDR3=r.cdr3_a,
                         TRBV=r.v_b, TRBJ=r.j_gene_b, TRB_CDR3=r.cdr3_b_aa))
    rows.append(PC)
    t = pd.DataFrame(rows).reindex(columns=IN_COLS).fillna("")
    t["Linker"], t["Link_order"] = "P2A", "BA"                   # TRB-P2A-TRA, as in the 11 vectors
    return t


def main():
    sel, g = group()
    tin = thimble_input(sel)
    fin, fout = OUT / "thimble_in.tsv", OUT / "thimble_out.tsv"
    tin.to_csv(fin, sep="\t", index=False)

    p = subprocess.run([str(BIN / "thimble"), "-in", str(fin), "-o", str(fout), "-r", "ab", "-s", "HUMAN"],
                       capture_output=True, text=True)
    print("thimble rc", p.returncode)
    print((p.stdout or "")[-1500:])
    print("STDERR:", (p.stderr or "")[-2500:])
    p.check_returncode()

    out = pd.read_csv(fout, sep="\t")
    print("\nthimble columns:", list(out.columns))
    print("rows:", len(out))
    if "Warnings/Errors" in out.columns:
        w = out[out["Warnings/Errors"].notna()][["TCR_name", "Warnings/Errors"]]
        print("\nwarnings:", len(w))
        for _, r in w.iterrows():
            print("  ", r.TCR_name, "|", str(r["Warnings/Errors"])[:200])

    # every construct must have a linked single ORF
    lcol = [c for c in out.columns if c.lower().startswith("linked") and c.lower().endswith("nt")]
    print("\nlinked cols:", lcol)
    for c in lcol:
        n = out[c].notna().sum()
        print(f"  {c}: {n}/{len(out)} non-null")
    out.to_csv(OUT / "thimble_out.tsv", sep="\t", index=False)

    sel.to_csv(OUT / "panel_selection.csv", index=False)
    g.to_csv(OUT / "p2_group_all30.csv", index=False)
    print("\nwrote", OUT)


if __name__ == "__main__":
    main()
