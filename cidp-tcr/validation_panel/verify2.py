"""Split thimble chains at the IMGT C-region start motif; align PC against PDB 3O6F."""
from pathlib import Path

import pandas as pd

TCR = Path("/rfs/project/rfs-iCNyzSAaucw/yzy21/yy/cidp/tcr")
OUT = TCR / "dt_out" / "validation"
MOTIF_A = "IQNPDPAVYQ"                       # TRAC*01
MOTIF_B = ["DLKNVFPPEV", "DLNKVFPPEV"]       # TRBC2 / TRBC1
P2A_AA = "GSGATNFSLLKQAGDVEENPGP"

PC_3O6F_TRA = ("GDAKTTQPNSMESNEEEPVHLPCNHSTISGTDYIHWYRQLPSQGPEYVIHGLTSNVNNRMASLAIAEDRKSSTLILHRATLRDAAVYYC"
               "TVYGGATNKLIFGTGTLLAVQPNIQNPDPAVYQLRDSKSSDKSVCLFTDFDSQTNVSQSKDSDVYITDKTVLDMRSMDFKSNSAVAWSN"
               "KSDFACANAFNNSIIPEDTFFPSPESSC")
PC_3O6F_TRB = ("VVSQHPSWVIAKSGTSVKIECRSLDFQATTMFWYRQFPKQSLMLMATSNEGSKATYEQGVEKDKFLINHASLTLSTLTVTSAHPEDSSFYIC"
               "SARGGSYNSPLHFGNGTRLTVTEDLKNVFPPEVAVFEPSEAEISHTQKATLVCLATGFYPDHVELSWWVNGKEVHSGVSTDPQPLKEQPAL"
               "NDSRYSLSSRLRVSATFWQNPRNHFRCQVQFYGLSENDEWTQDRAKPVTQIVSAEAWGRADC")


def best_offset(built, dep):
    """Ungapped scan: offset of dep in built minimising mismatches."""
    best = (None, 10 ** 9, 0)
    for i in range(0, len(built) - 40):
        n = min(len(dep), len(built) - i)
        if n < 150:
            break
        mm = sum(1 for k in range(n) if dep[k] != built[i + k])
        if mm < best[1]:
            best = (i, mm, n)
    return best


def main():
    out = pd.read_csv(OUT / "thimble_out.tsv", sep="\t")
    sel = pd.read_csv(OUT / "panel_selection.csv")
    rows = []
    for _, r in out.iterrows():
        ia = r.TRA_aa.find(MOTIF_A)
        ib = max(r.TRB_aa.find(m) for m in MOTIF_B)
        assert ia > 80, (r.TCR_name, "no TRAC motif", ia)
        assert ib > 80, (r.TCR_name, "no TRBC motif", ib)
        rows.append(dict(TCR_name=r.TCR_name, TRA_var=r.TRA_aa[:ia], TRB_var=r.TRB_aa[:ib],
                         TRA_var_len=ia, TRB_var_len=ib,
                         TRA_len=len(r.TRA_aa), TRB_len=len(r.TRB_aa),
                         linked_nt_len=len(r.Linked_nt), TRAC=r.TRAC, TRBC=r.TRBC,
                         TRA_aa=r.TRA_aa, TRB_aa=r.TRB_aa, Linked_nt=r.Linked_nt))
    t = pd.DataFrame(rows)
    t["clone_specific_aa"] = t.TRA_var_len + t.TRB_var_len + len(P2A_AA)
    print(t[["TCR_name", "TRA_var_len", "TRB_var_len", "clone_specific_aa", "linked_nt_len", "TRAC", "TRBC"]].to_string(index=False))
    print("\nvariable domains: TRA", t.TRA_var_len.min(), "-", t.TRA_var_len.max(),
          "| TRB", t.TRB_var_len.min(), "-", t.TRB_var_len.max())
    print("clone-specific payload aa:", t.clone_specific_aa.min(), "-", t.clone_specific_aa.max())
    print("linked insert bp:", t.linked_nt_len.min(), "-", t.linked_nt_len.max(),
          "| existing 11 vectors: 1791 bp (597 codons)")
    print("constant-region remainder in existing cassette:",
          597 - t.clone_specific_aa.max(), "-", 597 - t.clone_specific_aa.min(), "aa")

    pc = t[t.TCR_name == "PC_MS2-3C8"].iloc[0]
    print("\n=== PC_MS2-3C8 vs PDB 3O6F ===")
    for lbl, built, dep in [("TRA", pc.TRA_aa, PC_3O6F_TRA), ("TRB", pc.TRB_aa, PC_3O6F_TRB)]:
        i, mm, n = best_offset(built, dep)
        print(f"{lbl}: built {len(built)} aa, deposited {len(dep)} aa -> offset {i}, overlap {n}, mismatches {mm}")
        if mm and mm < 20:
            print("   ", [(k + 1, dep[k], built[i + k]) for k in range(n) if dep[k] != built[i + k]])

    keep = ["TCR_name", "TRA_var_len", "TRB_var_len", "clone_specific_aa", "linked_nt_len",
            "TRAC", "TRBC", "TRA_var", "TRB_var", "TRA_aa", "TRB_aa", "Linked_nt"]
    tab = t[keep].merge(sel[["tcr_name", "donor", "role", "cdr3_a", "cdr3_b_aa", "p_binder",
                             "pae_tcr_pep", "iptm_tcr_pep", "dist", "ref_cdr3_b_aa", "rank_EL"]],
                        left_on="TCR_name", right_on="tcr_name", how="left").drop(columns="tcr_name")
    tab.loc[tab.TCR_name == "PC_MS2-3C8", ["donor", "role"]] = ["MS patient (Muraro 1997)", "positive_control"]
    tab.to_csv(OUT / "construct_table.csv", index=False)
    print("\nwrote", OUT / "construct_table.csv", "| rows", len(tab))
    print(tab.role.value_counts().to_string())


if __name__ == "__main__":
    main()
