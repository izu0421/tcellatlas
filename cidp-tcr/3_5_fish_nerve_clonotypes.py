"""Re-run the nerve/GBS TCRfish query at clonotype level, with CDR3 harmonisation.

Why this exists
---------------
The query repertoire (Omniscope) reports the IMGT CDR3 *without* both junction anchors:
no leading cysteine and no trailing J phenylalanine ("ASSTRASGRSNEQF" for the junction
"CASSTRASGRSNEQFF"; in the raw exports junction == "C" + cdr3 + last residue for 99.6% of
productive TRB, and that residue is F for 99.6%). 99.4% of `nerve_gbs_reference.csv` CDR3s
are full junctions ("CASSPTFVTGNTGELFF"). TCRdist trims a fixed number of residues from each
end (ntrim=3, ctrim=2) and then compares position by position, so the missing anchors shift
and shorten the query CDR3 relative to the reference. Every distance in
`combined_omniscope_dt_by_cell_cell2tcr_tcrfish.h5ad` (3_0) is inflated by that offset:
hits pile up at distance 24/27, just under the radius of 28.

"fixed" mode queries the full junction: "C" + cdr3 + "F". (Until 23 Nov 2026 it prepended
the C only, which still left the C-terminal end one residue short: 0.4% of clonotypes within
28 instead of about 6%. Those outputs are kept as nerve_fish_*_fixed_Conly_Sep2026.parquet.)
"raw" mode is the query exactly as 3_0 ran it, for comparison.

It also works at clonotype level: distances depend only on (cdr3_b_aa, v_b_gene),
so the 1.88M cells collapse to ~37.5k unique beta clonotypes — the same result,
about 50x less work.

Outputs (in --out-dir):
  nerve_fish_clonotypes_{raw,fixed}.parquet   per clonotype: hits, closest label, distance
  nerve_fish_pairs_{raw,fixed}.parquet        every clonotype x reference hit within radius
"""

import argparse
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from tcrdist.repertoire import TCRrep


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--query", default="dt_out/combined_omniscope_dt_by_cell_cell2tcr_tcrfish.h5ad")
    p.add_argument("--ref", default="dt_out/nerve_gbs_reference.csv")
    p.add_argument("--out-dir", default="dt_out")
    p.add_argument("--radius", type=int, default=28)
    p.add_argument("--cpus", type=int, default=4)
    p.add_argument("--chunk-size", type=int, default=2000)
    p.add_argument("--modes", nargs="+", default=["fixed", "raw"], choices=["fixed", "raw"])
    return p.parse_args()


def load_query_clonotypes(path):
    log(f"reading query obs from {path}")
    adata = ad.read_h5ad(path, backed="r")
    obs = adata.obs

    cdr3 = obs["cdr3_b_aa"].astype("string").str.strip()
    vgene = obs["v_b_gene"].astype("string").str.strip()
    keep = cdr3.notna() & vgene.notna() & cdr3.ne("") & vgene.ne("")

    df = pd.DataFrame(
        {
            "cdr3_b_aa": cdr3[keep].astype(str),
            "v_b_gene": vgene[keep].astype(str),
            "individual": obs.loc[keep, "individual"].astype(str),
            "motif": obs.loc[keep, "motif"].to_numpy(),
            "UMI_total": obs.loc[keep, "UMI_total"].to_numpy(),
        }
    )
    log(f"  cells with a usable beta chain: {len(df):,}")

    clono = (
        df.groupby(["cdr3_b_aa", "v_b_gene"], observed=True, sort=False)
        .agg(
            n_cells=("UMI_total", "size"),
            UMI_total=("UMI_total", "sum"),
            n_samples=("individual", "nunique"),
            n_donors=("individual", lambda s: s.str.split("_").str[0].nunique()),
            motif=("motif", lambda s: s.mode().iloc[0]),
        )
        .reset_index()
    )
    log(f"  unique beta clonotypes: {len(clono):,}")
    return clono


def build_rep(df, cpus, label):
    """TCRrep over a beta-only table; drops rows whose V gene has no CDR sequences."""
    work = df.copy()
    work["dataset"] = label
    vals = work["v_b_gene"].astype(str)
    missing_allele = ~vals.str.contains(r"\*")
    if missing_allele.any():
        work.loc[missing_allele, "v_b_gene"] = vals[missing_allele] + "*01"
        log(f"  {label}: added '*01' to {int(missing_allele.sum()):,} V genes")

    rep = TCRrep(
        cell_df=work,
        organism="human",
        chains=["beta"],
        compute_distances=False,
        deduplicate=False,
        infer_index_cols=False,
        index_cols=["dataset"],
        cpus=cpus,
    )

    seq_cols = [c for c in rep.clone_df.columns if rep.clone_df[c].dtype == object]
    valid = rep.clone_df[seq_cols].notna().all(axis=1).values
    n_bad = int((~valid).sum())
    if n_bad:
        log(f"  {label}: dropping {n_bad:,}/{len(rep.clone_df):,} rows with unresolvable V genes")
    rep.clone_df = rep.clone_df[valid].reset_index(drop=True)
    return rep, df.iloc[np.flatnonzero(valid)].reset_index(drop=True)


def fish(query_clono, ref, radius, cpus, chunk_size, prepend_c):
    """Sparse rectangular beta distances, query clonotypes x reference TCRs."""
    q = query_clono.copy()
    q["clono_row"] = np.arange(len(q))  # keeps results joinable after V-gene drops
    if prepend_c:
        # Omniscope's cdr3 never carries the anchors, so add both: C + cdr3 + F (the conserved TRBJ Phe)
        q["cdr3_b_aa"] = "C" + q["cdr3_b_aa"] + "F"
        log(f"  restored the junction anchors (C...F) on {len(q):,} query CDR3s")

    rep_q, q_kept = build_rep(q, cpus, "Query")
    rep_r, r_kept = build_rep(ref, cpus, "Reference")

    log(f"  computing distances: {len(rep_q.clone_df):,} x {len(rep_r.clone_df):,}, radius={radius}")
    rep_q.compute_sparse_rect_distances(
        df=rep_q.clone_df, df2=rep_r.clone_df, radius=radius, chunk_size=chunk_size
    )
    rw = rep_q.rw_beta.tocsr()
    log(f"  nnz={rw.nnz:,}")

    # Every stored entry is within the radius, so it is a hit. tcrdist stores an exact
    # match (distance 0) as -1 so that csr keeps it; it is converted back to 0 below.
    labels = r_kept["Specificity"].to_numpy()
    n_hits = np.diff(rw.indptr)
    closest = np.full(rw.shape[0], None, dtype=object)
    closest_dist = np.full(rw.shape[0], np.nan)

    orig_cdr3 = query_clono["cdr3_b_aa"].to_numpy()[q_kept["clono_row"].to_numpy()]
    pairs = []
    for i in range(rw.shape[0]):
        lo, hi = rw.indptr[i], rw.indptr[i + 1]
        if lo == hi:
            continue
        cols, dists = rw.indices[lo:hi], np.where(rw.data[lo:hi] < 0, 0, rw.data[lo:hi])  # tcrdist stores distance 0 as -1
        j = int(np.argmin(dists))
        closest[i] = labels[cols[j]]
        closest_dist[i] = float(dists[j])
        pairs.append(
            pd.DataFrame(
                {
                    "query_row": i,
                    "cdr3_b_aa": orig_cdr3[i],
                    "v_b_gene": q_kept["v_b_gene"].iloc[i],
                    "ref_cdr3_b_aa": r_kept["cdr3_b_aa"].to_numpy()[cols],
                    "ref_v_b_gene": r_kept["v_b_gene"].to_numpy()[cols],
                    "Specificity": labels[cols],
                    "distance": dists,
                }
            )
        )

    out = q_kept.copy()
    # report the original (un-prefixed) CDR3 so results join back to the cell table
    out["cdr3_b_aa"] = query_clono["cdr3_b_aa"].to_numpy()[out["clono_row"].to_numpy()]
    out["nerve_hits"] = n_hits
    out["nerve_closest_match"] = closest
    out["nerve_closest_distance"] = closest_dist

    pairs_df = pd.concat(pairs, ignore_index=True) if pairs else pd.DataFrame(
        columns=["query_row", "cdr3_b_aa", "v_b_gene", "ref_cdr3_b_aa",
                 "ref_v_b_gene", "Specificity", "distance"]
    )
    return out, pairs_df


def main():
    args = parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    ref = pd.read_csv(args.ref)
    log(f"reference: {len(ref):,} rows, {ref['Specificity'].nunique()} specificity labels")
    query_clono = load_query_clonotypes(args.query)

    for mode in args.modes:
        log(f"=== mode: {mode} ({'junction: C + cdr3 + F' if mode == 'fixed' else 'as 3_0 ran it'}) ===")
        summary, pairs = fish(
            query_clono, ref, args.radius, args.cpus, args.chunk_size, prepend_c=(mode == "fixed")
        )
        summary.to_parquet(out_dir / f"nerve_fish_clonotypes_{mode}.parquet", index=False)
        pairs.to_parquet(out_dir / f"nerve_fish_pairs_{mode}.parquet", index=False)

        hit = summary["nerve_hits"] > 0
        log(f"  clonotypes with >=1 hit: {int(hit.sum()):,}/{len(summary):,}"
            f"  cells: {int(summary.loc[hit, 'n_cells'].sum()):,}")
        if hit.any():
            log("  closest label counts (clonotypes):")
            print(summary.loc[hit, "nerve_closest_match"].value_counts().to_string(), flush=True)
            log("  closest distance distribution:")
            print(summary.loc[hit, "nerve_closest_distance"].value_counts().sort_index().to_string(), flush=True)
        log(f"  saved -> nerve_fish_clonotypes_{mode}.parquet ({time.time() - t0:.0f}s elapsed)")

    log(f"done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
