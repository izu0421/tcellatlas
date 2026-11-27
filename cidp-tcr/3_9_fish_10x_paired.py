"""Fish the paired 10x PBMC repertoire against the nerve / GBS reference.

The OmniScope export (3_6) is beta-only for most cells, so its candidates need an alpha chain from elsewhere
before they can be modelled. The CellRanger PBMC libraries are natively paired (86% of cells carry both chains,
with the dual-TRA/TRB cells that a raw VDJ dataset should have), every library already has an arcasHLA genotype,
and their CDR3s are full junctions, so no anchor repair is needed.

Query: unique paired clonotypes (TRBV + CDR3b + TRAV + CDR3a) over all libraries in ../pbmc/dt/airr/filtered_tcr.
Reference and background: as 3_6 (dt_out/full_beta/{reference_unique,background_clonotypes,pairs_background}.parquet),
so hit rates are comparable with the OmniScope cohort.

Run (cell2tcr env):  python 3_9_fish_10x_paired.py
Out: dt_out/paired_10x/{clonotypes,pairs}.parquet
"""
import glob, importlib.util, time
from pathlib import Path
import numpy as np, pandas as pd

D_OUT = Path("dt_out/paired_10x"); D_OUT.mkdir(parents=True, exist_ok=True)
D_REF = Path("dt_out/full_beta")
spec = importlib.util.spec_from_file_location("f36", "3_6_fish_full_beta_repertoire.py")
f36 = importlib.util.module_from_spec(spec); spec.loader.exec_module(f36)
log = f36.log


def load_10x():
    rows = []
    for f in sorted(glob.glob("../pbmc/dt/airr/filtered_tcr/*.csv")):
        x = pd.read_csv(f, usecols=["sample", "barcode", "chain", "productive", "v_gene", "j_gene", "cdr3", "umis"])
        rows.append(x[(x["productive"].astype(str).str.lower() == "true") & x["chain"].isin(["TRA", "TRB"])])
    t = pd.concat(rows, ignore_index=True)
    b = t[t["chain"] == "TRB"].sort_values("umis", ascending=False).drop_duplicates(["sample", "barcode"])
    a = t[t["chain"] == "TRA"].sort_values("umis", ascending=False).drop_duplicates(["sample", "barcode"])
    m = b.merge(a, on=["sample", "barcode"], suffixes=("_b", "_a"))      # dominant chain per cell, as elsewhere in this folder
    for c in ["v_gene_b", "j_gene_b", "v_gene_a", "j_gene_a"]:
        m[c] = m[c].astype(str).str.split("*").str[0]
    log(f"  {t['sample'].nunique()} libraries, {len(b):,} cells with a beta, {len(m):,} paired")
    ok = m["cdr3_b"].astype(str).str.match(f36.CDR3_OK) & m["cdr3_a"].astype(str).str.match(f36.CDR3_OK)
    m = m[ok]
    clono = (m.groupby(["v_gene_b", "cdr3_b", "j_gene_b", "v_gene_a", "cdr3_a", "j_gene_a"], as_index=False)
               .agg(n_cells=("barcode", "size"), n_samples=("sample", "nunique"),
                    samples=("sample", lambda s: ";".join(sorted(set(s))))))
    clono = clono.rename(columns={"v_gene_b": "v_b", "cdr3_b": "cdr3_b_aa"})
    log(f"  unique paired clonotypes: {len(clono):,}")
    return clono


def main():
    t0 = time.time()
    ref = pd.read_parquet(D_REF / "reference_unique.parquet")
    log(f"reference: {len(ref):,} TCRs")
    clono = load_10x()
    bg_genes = set(pd.read_parquet(D_REF / "background_clonotypes.parquet")["v_b"])
    clono["v_in_background"] = clono["v_b"].isin(bg_genes)
    pairs, searched = f36.fish(ref, clono, 28, 1, 8, "10x paired")
    pairs["identical"] = ((ref["cdr3_b_aa"].values[pairs["ref_row"].values] == clono["cdr3_b_aa"].values[pairs["clono_row"].values])
                          & (ref["v_b"].values[pairs["ref_row"].values] == clono["v_b"].values[pairs["clono_row"].values]))
    clono["searched"] = searched
    clono.to_parquet(D_OUT / "clonotypes.parquet", index=False)
    pairs.to_parquet(D_OUT / "pairs.parquet", index=False)
    log(f"saved: {len(pairs):,} pairs, {pairs['clono_row'].nunique():,} clonotypes hit ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
