"""Full-length TCR alpha/beta amino-acid sequences for the candidate TCRs, for AlphaFold 3 / AlphaFast.

3_6 / 3_7 identify candidates by beta chain (V gene set + CDR3). AlphaFold needs complete chains, so this
pairs each candidate with an alpha chain and stitches both to full variable + constant domains with
stitchr/thimble (IMGT germline, `stitchrdl -s human`).

Alpha chains come from two sources:
  OmniScope paired cells  dt_out/combined_omniscope_dt_by_cell_cell2tcr_tcrfish.h5ad (only 5-31% of TRB-bearing
                          cells also yielded a TRA, so most candidates are not paired there)
  10x PBMC libraries      ../pbmc/dt/airr/filtered_tcr (same donors, 3,000-18,000 cells each)

OmniScope CDR3s carry no junction anchors ("ASSLAYEQYF"), so the leading C is added and the final residue is
taken from the J gene (Data/HUMAN/J-region-motifs.tsv); 10x CDR3s are already junctions.

Run (scanpy env, which has stitchr):  python 3_8_build_tcr_sequences.py
Out: dt_out/full_beta/tcr_sequences{_thimble_in,_thimble_out}.tsv and tcr_sequences.csv
"""
import os, subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(".")
D = HERE / "dt_out/full_beta"
ENV = Path(sys.executable).parent
STITCHR_DATA = Path(__import__("Stitchr").__file__).parent.parent / "Data/HUMAN"
TENX = {"ClOd": ["cellranger901_multi_48714_HCA_CIDP14691643", "PIN-CO_V2-PBMC"], "SiGr": ["cellranger901_multi_48714_HCA_CIDP14691647"],
        "PhSt": ["cellranger901_multi_48901_HCA_CIDP14798051", "PIN-PS_V2-PBMC"], "ToLa": ["PIN-TOLA-PBMC", "PIN-TOLA_V2-PBMC"],
        "ChMo": ["PIN-CHMO-PBMC", "CIDP_01ChMov2PBMC_T", "CIDP_01ChMov3PBMC_T"], "ChHu": ["CIDP_01ChHuPBMC_T", "CIDP_01ChHuv2PBMC_T", "CIDP_01ChHuv3PBMC_T"]}
gene = lambda s: s.astype(str).str.split("*").str[0]


def j_terminal_residue():
    m = pd.read_csv(STITCHR_DATA / "J-region-motifs.tsv", sep="\t")
    m["j"] = gene(m["J gene"])
    return m.drop_duplicates("j").set_index("j")["Residue"].to_dict()


def omniscope_pairs():
    """One row per donor x beta clonotype: the most frequent alpha, and the J genes."""
    o = pd.read_parquet("dt_out/combined_omniscope_dt_by_cell_cell2tcr_tcrfish.h5ad".replace(".h5ad", "_vj.parquet")) if False else None
    import anndata as ad
    obs = ad.read_h5ad("dt_out/combined_omniscope_dt_by_cell_cell2tcr_tcrfish.h5ad", backed="r").obs
    df = obs[["individual", "v_b_gene", "j_b_gene", "cdr3_b_aa", "v_a_gene", "j_a_gene", "cdr3_a_aa"]].copy()
    for c in df.columns:
        df[c] = df[c].astype(str)                                       # obs columns are categorical
    df["donor"] = df["individual"].astype(str).str.split("_").str[0]
    for c in ["v_b_gene", "j_b_gene", "v_a_gene", "j_a_gene"]:
        df[c] = gene(df[c])
    g = df.groupby(["donor", "v_b_gene", "cdr3_b_aa", "j_b_gene", "v_a_gene", "j_a_gene", "cdr3_a_aa"], observed=True).size().reset_index(name="n")
    return g.sort_values("n", ascending=False).drop_duplicates(["donor", "v_b_gene", "cdr3_b_aa"])


def tenx_pairs():
    rows = []
    for donor, libs in TENX.items():
        for lib in libs:
            f = Path("../pbmc/dt/airr/filtered_tcr") / f"{lib}.csv"
            if not f.exists():
                continue
            x = pd.read_csv(f)
            rows.append(x[(x["productive"].astype(str).str.lower() == "true") & x["chain"].isin(["TRA", "TRB"])].assign(donor=donor))
    t = pd.concat(rows)
    b = t[t["chain"] == "TRB"].sort_values("umis", ascending=False).drop_duplicates(["donor", "sample", "barcode"])
    a = t[t["chain"] == "TRA"].sort_values("umis", ascending=False).drop_duplicates(["donor", "sample", "barcode"])
    m = b.merge(a, on=["donor", "sample", "barcode"], suffixes=("_b", "_a"))
    for c in ["v_gene_b", "j_gene_b", "v_gene_a", "j_gene_a"]:
        m[c] = gene(m[c])
    g = m.groupby(["donor", "v_gene_b", "cdr3_b", "j_gene_b", "v_gene_a", "j_gene_a", "cdr3_a"], observed=True).size().reset_index(name="n")
    return g.sort_values("n", ascending=False).drop_duplicates(["donor", "v_gene_b", "cdr3_b"])


def main():
    jres = j_terminal_residue()
    cand = pd.read_csv(D / "validation_candidates_r28.csv")
    cand["core_b"] = cand["cdr3_b_junction"].str[1:-1]                  # OmniScope-style CDR3, no anchors
    c = cand.assign(donor=cand["patients"].str.split(";")).explode("donor")
    c = c.assign(vb=c["v_b_candidates"].str.split("|")).explode("vb")

    om = omniscope_pairs().rename(columns={"v_b_gene": "vb", "cdr3_b_aa": "core_b"})
    j1 = c.merge(om, on=["donor", "vb", "core_b"]).assign(alpha_source="OmniScope paired")
    j1["TRA_CDR3"] = "C" + j1["cdr3_a_aa"] + j1["j_a_gene"].map(jres).fillna("F")
    j1["TRB_CDR3"] = j1["cdr3_b_junction"]
    j1 = j1.rename(columns={"v_a_gene": "TRAV", "j_a_gene": "TRAJ", "vb": "TRBV", "j_b_gene": "TRBJ"})

    tx = tenx_pairs().rename(columns={"v_gene_b": "vb", "cdr3_b": "cdr3_b_10x"})
    tx["core_b"] = tx["cdr3_b_10x"].str[1:-1]
    j2 = c[~c["cdr3_b_junction"].isin(set(j1["cdr3_b_junction"]))].merge(tx, on=["donor", "vb", "core_b"]).assign(alpha_source="10x PBMC")
    j2["TRA_CDR3"] = j2["cdr3_a"]
    j2["TRB_CDR3"] = j2["cdr3_b_junction"]
    j2 = j2.rename(columns={"v_gene_a": "TRAV", "j_gene_a": "TRAJ", "vb": "TRBV", "j_gene_b": "TRBJ"})

    keep = ["donor", "cdr3_b_junction", "v_b_candidates", "TRAV", "TRAJ", "TRA_CDR3", "TRBV", "TRBJ", "TRB_CDR3", "alpha_source", "n",
            "reference_class", "ref_Specificity", "ref_cdr3_b_aa", "dist", "identical", "cells", "patients", "shortlist"]
    both = pd.concat([j1[keep], j2[keep]]).sort_values(["alpha_source", "n"], ascending=[True, False])
    both = both.drop_duplicates(["donor", "cdr3_b_junction", "reference_class"]).reset_index(drop=True)
    both["TCR_name"] = [f"{r.donor}_{r.TRBV}_{r.cdr3_b_junction}_{i}" for i, r in enumerate(both.itertuples(), 1)]
    print(f"candidates with both chains: {len(both):,} ({both['alpha_source'].value_counts().to_dict()})")
    print(both.groupby(["reference_class", "alpha_source"]).size().to_string())

    cols = ["TCR_name", "TRAV", "TRAJ", "TRA_CDR3", "TRBV", "TRBJ", "TRB_CDR3", "TRAC", "TRBC", "TRA_leader", "TRB_leader",
            "Linker", "Link_order", "TRA_5_prime_seq", "TRA_3_prime_seq", "TRB_5_prime_seq", "TRB_3_prime_seq"]
    thin = both.reindex(columns=cols).fillna("")
    thin.to_csv(D / "tcr_sequences_thimble_in.tsv", sep="\t", index=False)
    subprocess.run([str(ENV / "thimble"), "-in", str(D / "tcr_sequences_thimble_in.tsv"),
                    "-o", str(D / "tcr_sequences_thimble_out.tsv"), "-s", "HUMAN", "-r", "AB"], check=True)

    out = pd.read_csv(D / "tcr_sequences_thimble_out.tsv", sep="\t")
    res = both.merge(out, on="TCR_name", how="left")
    aa = [c for c in out.columns if c.lower().endswith("_aa") or "translat" in c.lower()]
    print("thimble output columns:", list(out.columns))
    res.to_csv(D / "tcr_sequences.csv", index=False)
    print(f"wrote {D/'tcr_sequences.csv'} ({len(res):,} rows)")


if __name__ == "__main__":
    main()
