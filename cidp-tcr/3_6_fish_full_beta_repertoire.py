"""Fish the full Omniscope beta repertoire against the nerve / GBS reference.

Why this exists
---------------
3_0 / 3_5 query `combined_omniscope_dt_by_cell*`, which keeps only cells with a paired
TRA + TRB (e.g. PhSt_v2: 122,538 of 503,708 TRB cells) and, in 3_5, only clonotypes in a
cell2tcr motif (37,496). The raw exports hold every productive TRB: roughly ten times more
clonotypes. This script reads them, fishes all of them against `nerve_gbs_reference.csv`
(beta chain, tcrdist, radius 28) and does the same for a background repertoire of unrelated
people (`dt/human_tcr_reference_v2.h5ad`, 559 individuals) so hit rates can be judged
against chance.

Both repertoires use the junction (CDR3 with the leading C and trailing F/W), as the
reference does, and V genes are reduced to gene + *01 on all sides.

V genes. Omniscope gives several candidate genes for about one junction in six
("TRBV12-3|TRBV12-4", "TRBV11-1|TRBV7-9", ...). A cohort clonotype is therefore a candidate
gene set + CDR3; it is fished once per candidate gene and keeps the smallest distance.
The background (10x) has single calls and only 45 TRBV genes: it has no TRBV11-2, TRBV7-8,
TRBV4-3 and a few others, which carry about 10% of the reference. `v_in_background` marks
reference TCRs and cohort clonotypes whose gene the background can contain, so comparisons
can be restricted to them. V usage also differs between the platforms, so cohort-vs-background
rates must be compared within V gene (see 3_7), never pooled.

The reference is the tcrdist "query" (a few thousand rows) and the repertoire the "target"
(millions), so each worker holds a small number of reference rows x the whole repertoire.

Outputs (in --out-dir, default dt_out/full_beta):
  omniscope_trb_<sample>.parquet   per sample: junction nt, V call, junction aa, cells (cache)
  cohort_clonotypes.parquet        unique candidate V genes + CDR3 in the cohort, cells per sample
                                   (cells = cell x productive TRB junction; a cell with two is counted twice)
  background_clonotypes.parquet    unique V gene + CDR3 in the background, n individuals
  background_membership.parquet    which individual carries which background clonotype, with cells
  reference_unique.parquet         unique V gene + CDR3 in the reference, labels and source class
  pairs_cohort.parquet             reference x cohort clonotype pairs within the radius
  pairs_background.parquet         reference x background clonotype pairs within the radius
"""

import argparse
import os
import re
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from tcrdist.repertoire import TCRrep

BYTES_PER_PAIR = 100  # dense block held by one tcrdist worker, per query x target pair
CDR3_OK = r"^C[ACDEFGHIKLMNPQRSTVWY]{4,24}[FW]$"
MYELIN_LABELS = ["P0", "P2", "PMP22", "P0-CMV", "P2-CMV", "CMV-P0/P2"]  # GBS clones reactive to a myelin protein
SEP = ";"  # joins labels; "/" occurs inside the label CMV-P0/P2


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def mem_budget_bytes(mem_gb):
    if mem_gb is None:
        if os.environ.get("SLURM_MEM_PER_NODE"):
            mem_gb = 0.85 * int(os.environ["SLURM_MEM_PER_NODE"]) / 1024
        elif os.environ.get("SLURM_MEM_PER_CPU"):
            n = int(os.environ.get("SLURM_CPUS_PER_TASK", os.environ.get("SLURM_CPUS_ON_NODE", 1)))
            mem_gb = 0.85 * int(os.environ["SLURM_MEM_PER_CPU"]) * n / 1024
        else:
            mem_gb = 32
    return mem_gb * 1e9


def parse_args():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--dt-dir", default="dt")
    p.add_argument("--ref", default="dt_out/nerve_gbs_reference.csv")
    p.add_argument("--background", default="dt/human_tcr_reference_v2.h5ad")
    p.add_argument("--out-dir", default="dt_out/full_beta")
    p.add_argument("--radius", type=int, default=28)
    p.add_argument("--cpus", type=int, default=24)
    p.add_argument("--mem-gb", type=float, default=None)
    p.add_argument("--samples", nargs="*", default=None, help="restrict to these samples (smoke tests)")
    p.add_argument("--max-background", type=int, default=None, help="subsample the background (smoke tests)")
    p.add_argument("--refish-background", action="store_true", help="redo the background search even if pairs_background.parquet exists")
    return p.parse_args()


def gene(v):
    """'TRBV7-2*01' or 'TRBV7-2' -> 'TRBV7-2' (single call, no allele)."""
    return v.astype(str).str.split("*").str[0]


def gene_set(v):
    """'TRBV12-3*01|TRBV12-4*01|TRBV12-4*02' -> 'TRBV12-3|TRBV12-4' (sorted candidate genes, no alleles)."""
    u = pd.Series(v.astype(str).unique())
    m = dict(zip(u, u.map(lambda x: "|".join(sorted({c.split("*")[0] for c in x.split("|")})))))
    return v.astype(str).map(m)


def read_omniscope_trb(path, out):
    if out.exists():
        return pd.read_parquet(out)
    d = pd.read_csv(path, usecols=["cell_id", "locus", "productive", "v_call", "junction", "junction_aa"], dtype=str)
    d = d[(d["locus"] == "TRB") & (d["productive"] == "T")].drop_duplicates(["cell_id", "junction"])
    v = d.groupby(["junction", "v_call"]).size().reset_index(name="n").sort_values("n", ascending=False).drop_duplicates("junction")
    trb = d.groupby("junction").agg(junction_aa=("junction_aa", "first"), n_cells=("cell_id", "nunique")).reset_index()
    trb = trb.merge(v[["junction", "v_call"]], on="junction")
    trb["sample"] = path.name.split(".")[0]
    trb.to_parquet(out, index=False)
    return trb


def load_cohort(dt_dir, out_dir, samples):
    files = sorted(Path(dt_dir).glob("*.csv.zip"))
    if samples:
        files = [f for f in files if f.name.split(".")[0] in samples]
    parts = []
    for f in files:
        s = f.name.split(".")[0]
        t = read_omniscope_trb(f, out_dir / f"omniscope_trb_{s}.parquet")
        log(f"  {s}: {len(t):,} TRB junctions, {int(t['n_cells'].sum()):,} cells")
        parts.append(t)
    o = pd.concat(parts, ignore_index=True)
    o["v_set"] = gene_set(o["v_call"])
    o = o[o["junction_aa"].astype(str).str.match(CDR3_OK)]
    wide = o.pivot_table(index=["v_set", "junction_aa"], columns="sample", values="n_cells", aggfunc="sum", fill_value=0)
    wide.columns = [f"cells_{c}" for c in wide.columns]
    n_nt = o.groupby(["v_set", "junction_aa"])["junction"].nunique()
    assert wide.index.equals(n_nt.index)
    clono = wide.reset_index().rename(columns={"junction_aa": "cdr3_b_aa"})
    clono["n_nt"] = n_nt.values
    clono["n_v_candidates"] = clono["v_set"].str.count(r"\|") + 1
    clono["v_b"] = clono["v_set"].str.split("|").str[0]  # first candidate, for display only
    return clono


def expand_candidates(clono):
    """One row per cohort clonotype x candidate V gene; `clono_row` points back to the clonotype."""
    e = clono[["v_set", "cdr3_b_aa"]].copy()
    e["clono_row"] = np.arange(len(e))
    e["v_b"] = e["v_set"].str.split("|")
    return e.explode("v_b")[["clono_row", "v_b", "cdr3_b_aa"]].reset_index(drop=True)


def load_background(path, max_n):
    with h5py.File(path, "r") as f:
        o = f["obs"]
        ref = pd.DataFrame({k: np.array([c.decode() for c in o[k]["categories"][:]])[o[k]["codes"][:]] for k in ["CDR3b", "TRBV", "individual"]})
        ref["n_cells"] = o["number_of_cells"][:]
    ref = ref.rename(columns={"TRBV": "v_b", "CDR3b": "cdr3_b_aa"})
    ref["v_b"] = gene(ref["v_b"])
    ref = ref[ref["cdr3_b_aa"].astype(str).str.match(CDR3_OK)]
    per = ref.groupby(["individual", "v_b", "cdr3_b_aa"], as_index=False)["n_cells"].sum()  # one row per person x beta chain
    bg = per.groupby(["v_b", "cdr3_b_aa"])["individual"].nunique().reset_index(name="n_individuals")
    if max_n and len(bg) > max_n:
        bg = bg.sample(max_n, random_state=0).reset_index(drop=True)
    bg["clono_row"] = np.arange(len(bg))
    member = per.merge(bg[["v_b", "cdr3_b_aa", "clono_row"]], on=["v_b", "cdr3_b_aa"])[["individual", "clono_row", "n_cells"]]
    return bg.drop(columns="clono_row"), member


def load_reference(path):
    r = pd.read_csv(path)
    r["v_b"] = gene(r["v_b_gene"])
    r = r[r["cdr3_b_aa"].astype(str).str.match(CDR3_OK)]
    g = r.groupby(["v_b", "cdr3_b_aa"])["Specificity"]
    r = g.agg(lambda s: SEP.join(sorted(set(s)))).reset_index()
    labels = r["Specificity"].str.split(SEP).map(set)

    def source(l):
        if l & set(MYELIN_LABELS):
            return "GBS myelin-specific"
        if l == {"CMV"}:
            return "GBS CMV-specific"
        if l == {"CIDP"}:
            return "nerve biopsy, CIDP only"
        if "CIDP" in l:
            return "nerve biopsy, CIDP and other"
        return "nerve biopsy, other only"

    r["source"] = labels.map(source)
    r["cmv_labelled"] = r["Specificity"].str.contains("CMV")
    return r


def make_rep(df, cpus):
    """Beta-chain TCRrep; rows whose V gene tcrdist does not know are dropped (kept rows in `row`)."""
    df = df.reset_index(drop=True)
    w = pd.DataFrame({"cdr3_b_aa": df["cdr3_b_aa"].values, "v_b_gene": df["v_b"].values + "*01", "row": np.arange(len(df)), "count": 1, "dataset": "x"})
    tr = TCRrep(cell_df=w, organism="human", chains=["beta"], compute_distances=False, deduplicate=False, infer_index_cols=False,
                index_cols=["dataset", "row"], cpus=cpus)
    seq = [c for c in tr.clone_df.columns if c.endswith("_aa")]
    ok = tr.clone_df[seq].notna().all(axis=1).values
    if (~ok).any():
        log(f"    dropped {int((~ok).sum()):,} of {len(ok):,} rows with a V gene unknown to tcrdist")
    tr.clone_df = tr.clone_df[ok].reset_index(drop=True)
    return tr


def fish(ref, target, radius, cpus, mem_gb, label, block=200_000):
    """Reference x repertoire pairs within the radius. The repertoire is searched in blocks of `block` rows:
    tcrdist's memory grows with the size of the target well beyond chunk x target x 100 bytes
    (a 2.9M-row target reached >100 GB at chunk_size 20), so the target is kept small instead."""
    tr_ref = make_rep(ref, cpus)
    n_r = len(tr_ref.clone_df)
    target = target.reset_index(drop=True)
    searched = np.zeros(len(target), dtype=bool)
    out = []
    starts = list(range(0, len(target), block))
    for b, start in enumerate(starts, 1):
        part = target.iloc[start:start + block]
        tr_t = make_rep(part, cpus)
        n_t = len(tr_t.clone_df)
        chunk = max(1, min(n_r, int(mem_budget_bytes(mem_gb) / (cpus * max(n_t, 1) * BYTES_PER_PAIR))))
        tr_ref.compute_sparse_rect_distances(df=tr_ref.clone_df, df2=tr_t.clone_df, radius=radius, chunk_size=chunk)
        m = tr_ref.rw_beta.tocoo()
        rows_t = start + tr_t.clone_df["row"].values
        out.append(pd.DataFrame({"ref_row": tr_ref.clone_df["row"].values[m.row], "clono_row": rows_t[m.col],
                                 "dist": np.where(m.data < 0, 0, m.data).astype(np.int16)}))
        searched[rows_t] = True
        log(f"  {label}: block {b}/{len(starts)} ({n_t:,} rows, chunk_size={chunk}): {len(out[-1]):,} pairs")
    pairs = pd.concat(out, ignore_index=True)
    log(f"  {label}: {len(pairs):,} pairs within {radius}; {pairs['clono_row'].nunique():,} repertoire rows hit")
    return pairs, searched


def main():
    args = parse_args()
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    ref = load_reference(args.ref)
    log(f"reference: {len(ref):,} unique V gene + CDR3; {ref['source'].value_counts().to_dict()}")

    log("reading Omniscope exports (all productive TRB)")
    cohort = load_cohort(args.dt_dir, out, args.samples)
    log(f"cohort: {len(cohort):,} unique candidate V genes + CDR3")

    log("reading background repertoire")
    bg, member = load_background(args.background, args.max_background)
    log(f"background: {len(bg):,} unique V gene + CDR3")

    bg_genes = set(bg["v_b"])
    ref["v_in_background"] = ref["v_b"].isin(bg_genes)
    cohort["v_in_background"] = cohort["v_set"].map(lambda s: any(g in bg_genes for g in s.split("|")))
    ref.to_parquet(out / "reference_unique.parquet", index=False)
    member.to_parquet(out / "background_membership.parquet", index=False)
    log(f"reference TCRs with a V gene the background lacks: {int((~ref['v_in_background']).sum()):,}; "
        f"cohort clonotypes: {int((~cohort['v_in_background']).sum()):,}")

    # cohort: once per candidate V gene, smallest distance kept.
    # tcrdist trims the ends of the CDR3, so distance 0 is not always the same sequence: `identical` is a string comparison
    cand = expand_candidates(cohort)
    log(f"cohort candidates: {len(cand):,} rows for {len(cohort):,} clonotypes")
    pairs, searched = fish(ref, cand, args.radius, args.cpus, args.mem_gb, "cohort")
    crow = cand["clono_row"].values
    pairs["identical"] = (ref["cdr3_b_aa"].values[pairs["ref_row"].values] == cand["cdr3_b_aa"].values[pairs["clono_row"].values]) \
        & (ref["v_b"].values[pairs["ref_row"].values] == cand["v_b"].values[pairs["clono_row"].values])
    pairs["matched_v"] = cand["v_b"].values[pairs["clono_row"].values]
    pairs["clono_row"] = crow[pairs["clono_row"].values]
    pairs = pairs.sort_values(["dist", "identical"], ascending=[True, False]).drop_duplicates(["ref_row", "clono_row"])
    ok = np.zeros(len(cohort), dtype=bool)
    ok[np.unique(crow[searched])] = True
    cohort["searched"] = ok
    pairs.to_parquet(out / "pairs_cohort.parquet", index=False)
    cohort.to_parquet(out / "cohort_clonotypes.parquet", index=False)
    log(f"saved cohort: {len(pairs):,} pairs, {pairs['clono_row'].nunique():,} clonotypes hit ({time.time() - t0:.0f}s elapsed)")

    if (out / "pairs_background.parquet").exists() and not args.refish_background and not args.max_background:
        old = pd.read_parquet(out / "background_clonotypes.parquet")
        assert (old["v_b"].values == bg["v_b"].values).all() and (old["cdr3_b_aa"].values == bg["cdr3_b_aa"].values).all(), \
            "background changed: rerun with --refish-background"
        log("background: pairs_background.parquet kept (same background and reference rows)")
    else:
        pairs, searched = fish(ref, bg, args.radius, args.cpus, args.mem_gb, "background")
        bg["searched"] = searched
        pairs["identical"] = (ref["cdr3_b_aa"].values[pairs["ref_row"].values] == bg["cdr3_b_aa"].values[pairs["clono_row"].values]) \
            & (ref["v_b"].values[pairs["ref_row"].values] == bg["v_b"].values[pairs["clono_row"].values])
        pairs.to_parquet(out / "pairs_background.parquet", index=False)
        bg.to_parquet(out / "background_clonotypes.parquet", index=False)
        log(f"saved background ({time.time() - t0:.0f}s elapsed)")
    log("done")


if __name__ == "__main__":
    main()
