"""Query CIDP TCRs against the OTS_May2026 disease reference (beta chain).

This replaces the in-notebook `fish.run_fish_beta` call in `3_4_tcr2disease_OTS.ipynb`,
which stalls: `get_safe_chunk(1_879_709, 6_887_439)` returns chunk_size=2, i.e.
939,855 chunks of two rows, so the sparse rectangular distance computation never
finishes.

Two changes make it tractable:

1. Deduplicate. The query is deduplicated to unique (cdr3_b_aa, v_b_gene)
   clonotypes and the reference to unique (cdr3_b_aa, v_b_gene, Disease) pairs.
   TCRdist only depends on those fields, so distances for duplicate rows are
   identical and are mapped back afterwards.
2. Set the chunk size explicitly from a memory target instead of tcrdist's
   1 GB-oriented default (`target=1e7`), which collapses to a chunk of 2 rows
   at this scale.

3. Query the full junction. The Omniscope CDR3 lacks both junction anchors ("ASSTRASGRSNEQF"
   for "CASSTRASGRSNEQFF") while the OTS reference has them (junction_aa_beta), and tcrdist trims a
   fixed number of residues from each end, so every distance was inflated. The query is now
   "C" + cdr3 + "F" (the junction for 99.6% of Omniscope TRB). Outputs still carry the original
   CDR3 so they join back to the cell table. Results before 23 Nov 2026, without the anchors,
   are kept as ots_fish_*_noanchors_Jun2026.*.

Outputs (in --out-dir):
  ots_fish_rw_beta.npz              sparse clonotype x reference distance matrix
  ots_fish_clonotype_summary.parquet  per query clonotype: hits, closest disease, distance
  ots_fish_clonotype_disease.parquet  per query clonotype x disease: n hits, min distance
  ots_fish_cell_summary.parquet       the same, mapped back onto every cell

Run via 3_3_run_fish_ots.slurm.
"""

import argparse
import os
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import scipy.sparse as sp
from tcrdist.repertoire import TCRrep

REF_COLS = ["junction_aa_beta", "v_call_beta", "productive_beta", "Disease", "Run", "Author"]


BYTES_PER_PAIR = 100


def mem_budget_bytes(mem_gb):
    """Memory budget for the distance step, from --mem-gb or the slurm allocation."""
    if mem_gb is None:
        if os.environ.get("SLURM_MEM_PER_NODE"):
            mem_gb = 0.85 * int(os.environ["SLURM_MEM_PER_NODE"]) / 1024
        elif os.environ.get("SLURM_MEM_PER_CPU"):
            n = int(os.environ.get("SLURM_CPUS_PER_TASK", os.environ.get("SLURM_CPUS_ON_NODE", 1)))
            mem_gb = 0.85 * int(os.environ["SLURM_MEM_PER_CPU"]) * n / 1024
        else:
            mem_gb = 64
    return mem_gb * 1e9


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--query", default="dt_out/combined_omniscope_dt_by_cell_cell2tcr_tcrfish.h5ad")
    p.add_argument("--ref", default="dt_out/ots_may2026_reference.parquet")
    p.add_argument("--out-dir", default="dt_out")
    p.add_argument("--radius", type=int, default=28)
    p.add_argument("--cpus", type=int, default=32)
    p.add_argument(
        "--chunk-size",
        type=int,
        default=None,
        help="Query rows per chunk. Default: derived from --mem-gb and --cpus.",
    )
    p.add_argument(
        "--mem-gb",
        type=float,
        default=None,
        help="Memory budget for the distance step. Default: 85%% of the slurm allocation "
        "(SLURM_MEM_PER_NODE / SLURM_MEM_PER_CPU), else 64 GB.",
    )
    p.add_argument(
        "--motifs-only",
        action="store_true",
        help="Restrict the query to cells assigned to a cell2tcr motif.",
    )
    p.add_argument(
        "--max-ref",
        type=int,
        default=None,
        help="Subsample the reference to this many rows (smoke tests only).",
    )
    return p.parse_args()


def load_reference(path, max_ref=None):
    """Read only the columns tcrdist needs from the 12 GB / 391-column parquet."""
    log(f"reading reference columns {REF_COLS} from {path}")
    ref = pq.read_table(path, columns=REF_COLS).to_pandas()
    log(f"  rows read: {len(ref):,}")

    productive = ref["productive_beta"].astype(str).str.lower().isin(["t", "true"])
    ref = ref[productive]

    cdr3 = ref["junction_aa_beta"].astype("string").str.strip()
    # v_call can be comma-separated; keep the first call
    vgene = ref["v_call_beta"].astype("string").str.split(",").str[0].str.strip()
    keep = cdr3.notna() & vgene.notna() & cdr3.ne("") & vgene.ne("")

    ref = pd.DataFrame(
        {
            "cdr3_b_aa": cdr3[keep].astype(str),
            "v_b_gene": vgene[keep].astype(str),
            "Disease": ref.loc[keep, "Disease"].astype(str),
        }
    )
    log(f"  rows after productive + CDR3/V filter: {len(ref):,}")

    # One row per unique (sequence, V gene, disease): TCRdist is identical within a
    # group, and n_ref records how many reference sequences each row stands for.
    ref = (
        ref.groupby(["cdr3_b_aa", "v_b_gene", "Disease"], observed=True, sort=False)
        .size()
        .reset_index(name="n_ref")
    )
    log(f"  unique (cdr3, v_gene, disease) rows: {len(ref):,}")

    if max_ref is not None and len(ref) > max_ref:
        ref = ref.sample(n=max_ref, random_state=0).reset_index(drop=True)
        log(f"  SUBSAMPLED reference to {len(ref):,} rows (--max-ref)")

    return ref.reset_index(drop=True)


def load_query(path, motifs_only=False):
    log(f"reading query obs from {path}")
    adata = ad.read_h5ad(path, backed="r")
    obs = adata.obs.copy()
    log(f"  cells: {len(obs):,}")

    if motifs_only and "motif" in obs.columns:
        obs = obs[obs["motif"].notna()]
        log(f"  cells with a cell2tcr motif: {len(obs):,}")

    cdr3 = obs["cdr3_b_aa"].astype("string").str.strip()
    vgene = obs["v_b_gene"].astype("string").str.strip()
    keep = cdr3.notna() & vgene.notna() & cdr3.ne("") & vgene.ne("")
    obs = obs[keep].copy()
    obs["cdr3_b_aa"] = cdr3[keep].astype(str)
    obs["v_b_gene"] = vgene[keep].astype(str)
    log(f"  cells with a usable beta chain: {len(obs):,}")

    clonotypes = (
        obs.groupby(["cdr3_b_aa", "v_b_gene"], observed=True, sort=False)
        .size()
        .reset_index(name="n_cells")
        .reset_index(drop=True)
    )
    log(f"  unique beta clonotypes to query: {len(clonotypes):,}")
    return obs, clonotypes


def add_allele(df, col):
    """tcrdist needs IMGT allele suffixes; add *01 where missing."""
    vals = df[col].astype(str)
    missing = ~vals.str.contains(r"\*")
    if missing.any():
        df.loc[missing, col] = vals[missing] + "*01"
        log(f"  added '*01' to {int(missing.sum()):,} {col} values")
    return df


def build_rep(df, cpus, label):
    """TCRrep over a beta-only clone table, dropping rows with unresolvable V genes."""
    work = df.copy()
    work["dataset"] = label
    work = add_allele(work, "v_b_gene")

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

    # tcrdist stores None for CDR1/2/2.5 of unrecognised V genes, which breaks the
    # numba kernels; drop those rows and keep the source table aligned.
    seq_cols = [c for c in rep.clone_df.columns if rep.clone_df[c].dtype == object]
    valid = rep.clone_df[seq_cols].notna().all(axis=1).values
    n_bad = int((~valid).sum())
    if n_bad:
        log(f"  {label}: dropping {n_bad:,}/{len(rep.clone_df):,} rows with unresolvable V genes")
    rep.clone_df = rep.clone_df[valid].reset_index(drop=True)
    kept = df.loc[valid].reset_index(drop=True)
    return rep, kept


def summarise(rw, ref_kept, query_kept):
    """Per-clonotype hit counts and nearest reference label from the sparse matrix.

    `rw` holds only entries within the radius, so every stored value is a hit and
    the minimum of a row's stored values is that clonotype's nearest reference.
    """
    rw = rw.tocsr()
    diseases = ref_kept["Disease"].to_numpy()
    n_ref = ref_kept["n_ref"].to_numpy()

    n_hits = np.zeros(rw.shape[0], dtype=np.int64)
    n_ref_seqs = np.zeros(rw.shape[0], dtype=np.int64)
    closest = np.full(rw.shape[0], None, dtype=object)
    closest_dist = np.full(rw.shape[0], np.nan)

    per_disease = []
    indptr, indices, data = rw.indptr, rw.indices, rw.data
    for i in range(rw.shape[0]):
        lo, hi = indptr[i], indptr[i + 1]
        if lo == hi:
            continue
        cols = indices[lo:hi]
        dists = np.where(data[lo:hi] < 0, 0, data[lo:hi])  # tcrdist stores distance 0 as -1
        n_hits[i] = cols.size
        n_ref_seqs[i] = int(n_ref[cols].sum())
        j = int(np.argmin(dists))
        closest[i] = diseases[cols[j]]
        closest_dist[i] = float(dists[j])

        # collapse this row's hits by disease
        d = pd.DataFrame({"Disease": diseases[cols], "distance": dists, "n_ref": n_ref[cols]})
        agg = d.groupby("Disease", observed=True).agg(
            n_hits=("distance", "size"),
            n_ref_seqs=("n_ref", "sum"),
            min_distance=("distance", "min"),
        )
        agg["query_row"] = i
        per_disease.append(agg.reset_index())

    summary = query_kept.copy()
    summary["ots_hits"] = n_hits
    summary["ots_hit_ref_seqs"] = n_ref_seqs
    summary["ots_closest_disease"] = closest
    summary["ots_closest_distance"] = closest_dist

    if per_disease:
        long = pd.concat(per_disease, ignore_index=True)
        long = long.merge(
            summary[["cdr3_b_aa", "v_b_gene"]].reset_index(names="query_row"),
            on="query_row",
            how="left",
        ).drop(columns="query_row")
    else:
        long = pd.DataFrame(
            columns=["Disease", "n_hits", "n_ref_seqs", "min_distance", "cdr3_b_aa", "v_b_gene"]
        )
    return summary, long


def main():
    args = parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    ref = load_reference(args.ref, args.max_ref)
    obs, clonotypes = load_query(args.query, args.motifs_only)

    log("building TCRrep objects")
    q = clonotypes.copy()
    q["cdr3_original"] = q["cdr3_b_aa"]
    q["cdr3_b_aa"] = "C" + q["cdr3_b_aa"] + "F"  # full junction, as in the reference (see 3. above)
    rep_query, query_kept = build_rep(q, args.cpus, "Query")
    query_kept = query_kept.assign(cdr3_b_aa=query_kept["cdr3_original"]).drop(columns="cdr3_original")
    rep_ref, ref_kept = build_rep(ref, args.cpus, "Reference")

    n_q, n_r = len(rep_query.clone_df), len(rep_ref.clone_df)
    # Each worker holds a dense chunk_size x n_r block: int16 sums plus the int64 CDR3
    # matrix from pwseqdist and boolean masks: an OOM-killed worker held 11.5 GB for 58 x 2.0M
    # pairs (~100 bytes per pair) against the OTS reference. Every one of
    # the --cpus workers holds one at a time, so size chunks to fit them all at once.
    # (A fixed 2e9-pair target needed >1 TB on 56 cpus; the pool hung after the OOM kill.)
    chunk_size = args.chunk_size or max(
        1, min(n_q, int(mem_budget_bytes(args.mem_gb) / (args.cpus * max(n_r, 1) * BYTES_PER_PAIR)))
    )
    n_chunks = int(np.ceil(n_q / chunk_size))
    log(f"query {n_q:,} x reference {n_r:,}; chunk_size={chunk_size:,} ({n_chunks:,} chunks)")

    log(f"computing sparse beta distances (radius={args.radius}) on {args.cpus} cpus")
    rep_query.compute_sparse_rect_distances(
        df=rep_query.clone_df,
        df2=rep_ref.clone_df,
        radius=args.radius,
        chunk_size=chunk_size,
    )
    rw = rep_query.rw_beta
    log(f"  done: shape={rw.shape} nnz={rw.nnz:,} ({time.time() - t0:.0f}s elapsed)")

    sp.save_npz(out_dir / "ots_fish_rw_beta.npz", rw.tocsr())
    log(f"saved {out_dir / 'ots_fish_rw_beta.npz'}")

    log("summarising hits per clonotype")
    summary, long = summarise(rw, ref_kept, query_kept)
    summary.to_parquet(out_dir / "ots_fish_clonotype_summary.parquet", index=False)
    long.to_parquet(out_dir / "ots_fish_clonotype_disease.parquet", index=False)
    log(f"clonotypes with >=1 hit: {int((summary['ots_hits'] > 0).sum()):,}/{len(summary):,}")

    # Map clonotype-level results back onto cells
    cell_cols = [c for c in ["individual", "subject", "motif", "clone_id", "UMI_total"] if c in obs.columns]
    cells = obs[cell_cols + ["cdr3_b_aa", "v_b_gene"]].merge(
        summary[["cdr3_b_aa", "v_b_gene", "ots_hits", "ots_hit_ref_seqs",
                 "ots_closest_disease", "ots_closest_distance"]],
        on=["cdr3_b_aa", "v_b_gene"],
        how="left",
    )
    cells.to_parquet(out_dir / "ots_fish_cell_summary.parquet", index=False)
    log(f"saved cell-level summary: {len(cells):,} cells")

    if (summary["ots_hits"] > 0).any():
        log("top closest diseases (per clonotype):")
        print(summary.loc[summary["ots_hits"] > 0, "ots_closest_disease"]
              .value_counts().head(20).to_string(), flush=True)

    log(f"finished in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
