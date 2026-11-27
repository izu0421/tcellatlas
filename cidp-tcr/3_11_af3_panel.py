"""A panel of several hundred TCR-peptide-MHC complexes for AlphaFold 3.

3_10 scored only the 46 paired 10x clonotypes within tcrdist 12 of a GBS myelin-specific
beta chain, and only where the GBS clone's epitope had been mapped, which left 16 rows.
This widens the pool on three axes and keeps the strictness as an explicit tier:

  peptides    every 15-mer predicted to bind (%Rank_EL <= --max-rank, 5 by default) on one of
              the donor's own molecules is kept; windows sharing a binding core collapse to
              their best-ranked one, and --max-per-tcr is off by default
  radius      12 -> 28 (the TCRfish default): 887 GBS myelin pairs instead of 46
  epitope     mapped (21% of GBS clones) -> where it is N.D., the antigen is still known,
              so the donor's own alleles are scanned across the whole antigen instead
  restriction annotated locus -> where that is N.D. too, DR is assumed (the paper maps 321
              clones to DR, 36 to DP, 22 to DQ), and the row is flagged

Tiers (`tier` column, 1 is best):
  1  dist <= 12, epitope mapped, binder (%Rank_EL <= 5) on the donor's allele at the
     annotated locus                                     -- what 3_10 called "testable"
  2  dist <= 28, epitope mapped, binder on the annotated locus
  3  dist <= 28, epitope N.D., antigen known, restriction annotated: the antigen's best
     binders (%Rank_EL <= 5) on the donor's alleles at that locus
  4  as tier 3 but the restriction is N.D. as well, so DR is assumed

Every row is one TCR x one class II molecule x one 15-mer, with the full TRA and TRB
stitched by stitchr, i.e. one AlphaFold 3 job (5 chains: TRA, TRB, MHC-alpha, MHC-beta,
peptide; the allele protein sequences themselves still have to come from IMGT/HLA).

Outputs (dt_out/paired_10x/):
  af3_panel.csv            the panel, ranked; --cap rows (default 1000)
  af3_panel_all.csv        every row before the cap
  af3_panel_tcrs.csv       one row per TCR, with the stitched chains
  fig_af3_panel.png/pdf
"""

import argparse
import importlib.util
import re
import sys
from pathlib import Path

import pandas as pd

spec = importlib.util.spec_from_file_location("m310", Path(__file__).parent / "3_10_paired_10x_hla_peptides.py")
m = importlib.util.module_from_spec(spec)
sys.modules["m310"] = m
spec.loader.exec_module(m)

OUT = m.OUT
PROT = m.PROT
log = m.log


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--radius", type=int, default=28)
    p.add_argument("--cap", type=int, default=1000, help="rows kept in af3_panel.csv")
    p.add_argument("--max-per-tcr", type=int, default=0,
                   help="peptide x allele rows per TCR; 0 = no limit")
    p.add_argument("--max-rank", type=float, default=5.0,
                   help="NetMHCIIpan %%Rank_EL cutoff (5 = weak and better, 1 = strong only)")
    p.add_argument("--tag", default="", help="suffix for the output files, e.g. _r12")
    return p.parse_args()


def load_candidates(radius):
    """Every paired 10x clonotype within `radius` of a GBS myelin-specific beta chain."""
    ref = pd.read_parquet("dt_out/full_beta/reference_unique.parquet").reset_index(names="ref_row")
    pairs = pd.read_parquet(OUT / "pairs.parquet").merge(ref, on="ref_row", how="left")
    pairs = pairs[(pairs.source == "GBS myelin-specific") & (pairs.dist <= radius)]
    clono = pd.read_parquet(OUT / "clonotypes.parquet").reset_index(names="clono_row")
    d = pairs.merge(clono, on="clono_row", how="left", suffixes=("_ref", ""))
    d = d.rename(columns={"v_b_ref": "ref_v_b", "cdr3_b_aa_ref": "ref_cdr3_b_aa"})
    # one row per clonotype: keep its closest GBS clone
    d = d.sort_values(["clono_row", "dist"]).drop_duplicates("clono_row")
    log(f"GBS myelin matches within {radius}: {len(d):,} clonotypes")
    return d.reset_index(drop=True)


def main():
    args = parse_args()
    meta = m.load_donors()
    don, _ = m.genotype_table(meta)
    dmap = don.set_index("donor")

    cand = load_candidates(args.radius)
    cand["library"] = cand.samples.astype(str).str.split(";").str[0]
    cand["donor"] = [m.donor_of_library(l, meta) for l in cand.library]
    cand = cand[cand.donor.notna()].copy()
    cand["typed"] = cand.donor.isin(dmap.index)
    log(f"  with a donor: {len(cand):,}  typed: {int(cand.typed.sum()):,}  "
        f"donors: {cand.donor.nunique()}")
    cand = cand[cand.typed].copy()
    cand["tcr_name"] = [f"af3_{i:04d}_{d}" for i, d in enumerate(cand.donor, 1)]

    # --- GBS annotation of the matched clone
    gbs = m.load_gbs()
    ann = (gbs.groupby(["TRBV", "cdr3b"])
             .agg(gbs_specificity=("Specificity", lambda s: ";".join(sorted(set(s)))),
                  gbs_epitope=("Epitope", lambda s: ";".join(sorted({x for x in s if x and x != "N.D."}))),
                  gbs_restriction=("Restriction", lambda s: ";".join(sorted({x for x in s if x != "N.D."}))))
             .reset_index())
    cand = cand.merge(ann, left_on=["ref_v_b", "ref_cdr3_b_aa"], right_on=["TRBV", "cdr3b"], how="left")
    cand["gbs_epitope"] = cand.gbs_epitope.fillna("")
    cand["gbs_restriction"] = cand.gbs_restriction.fillna("")
    cand["epitope_mapped"] = cand.gbs_epitope.apply(lambda x: bool(m.epitope_ranges(x)))
    cand["restriction_mapped"] = cand.gbs_restriction.ne("")
    log(f"  epitope mapped: {int(cand.epitope_mapped.sum()):,}  "
        f"restriction mapped: {int(cand.restriction_mapped.sum()):,}")

    # --- inferred restricting molecules
    rows = []
    for c in cand.itertuples():
        loci = m.loci_of(c.gbs_restriction) if c.restriction_mapped else ["DR"]
        g = dmap.loc[c.donor]
        for locus in loci:
            for pretty, net in m.alleles_at_locus(g, locus):
                rows.append({"tcr_name": c.tcr_name, "locus": locus, "allele": pretty,
                             "net_allele": net})
    mol = pd.DataFrame(rows)
    log(f"  TCR x molecule: {len(mol):,}  unique alleles: {mol.net_allele.nunique()}")

    # --- NetMHCIIpan for every allele in the panel
    jobs = [(a, p, m.PEP / f"{a}__{p}.txt")
            for a in sorted(mol.net_allele.unique()) for p in PROT.values()]
    m.run_net(jobs)
    pred = pd.concat([m.parse_net(o, a, p) for a, p, o in jobs if o.exists()], ignore_index=True)
    log(f"  predictions: {len(pred):,} rows, {pred.net_allele.nunique()} alleles")

    # --- peptides
    info = cand.set_index("tcr_name")
    pred_by = {k: v for k, v in pred.groupby(["net_allele", "protein"])}
    out = []
    for r in mol.itertuples():
        c = info.loc[r.tcr_name]
        spec = list(dict.fromkeys(t for t in re.split(r"[;/\-]", str(c.gbs_specificity)) if t in PROT))
        for s in spec:
            sub = pred_by.get((r.net_allele, PROT[s]))
            if sub is None:
                continue
            if c.epitope_mapped:
                for lo, hi in m.epitope_ranges(c.gbs_epitope):
                    ov = (sub.pos + sub.peptide.str.len() - 1).clip(upper=hi) - sub.pos.clip(lower=lo) + 1
                    sel = sub[(ov >= 12) & (sub.rank_EL <= args.max_rank)]
                    for p in sel.itertuples():
                        out.append(_row(c, r, s, p, f"{lo}-{hi}", "epitope"))
            else:
                for p in sub[sub.rank_EL <= args.max_rank].sort_values("rank_EL").itertuples():
                    out.append(_row(c, r, s, p, "", "antigen scan"))
    panel = pd.DataFrame(out)
    lost = cand[~cand.tcr_name.isin(panel.tcr_name)]
    log(f"  raw rows: {len(panel):,}  TCRs: {panel.tcr_name.nunique():,}  "
        f"(no binder at all: {len(lost):,}, of which epitope-mapped {int(lost.epitope_mapped.sum()):,})")

    # --- tiers, ranking, cap
    panel["tier"] = [
        1 if (x.epitope_mapped and x.dist <= 12 and x.restriction_mapped) else
        2 if (x.epitope_mapped and x.restriction_mapped) else
        3 if x.restriction_mapped else 4
        for x in panel.itertuples()]
    panel = panel.sort_values(["tier", "rank_EL", "dist"])
    # NetMHCIIpan reports every 15-mer window, so one epitope appears several times with the
    # same 9-mer core; those are the same complex to fold, so only the best window is kept
    before = len(panel)
    panel = panel.drop_duplicates(["tcr_name", "net_allele", "protein", "core"])
    log(f"  collapsed {before - len(panel):,} redundant windows sharing a binding core "
        f"-> {len(panel):,} rows")
    panel["rank_in_tcr"] = panel.groupby("tcr_name").cumcount()
    if args.max_per_tcr:
        panel = panel[panel.rank_in_tcr < args.max_per_tcr]
    panel = panel.sort_values(["tier", "dist", "rank_EL"]).reset_index(drop=True)
    panel.to_csv(OUT / f"af3_panel_all{args.tag}.csv", index=False)

    # --- full-length chains
    th = m.stitch(cand.assign(**{c: cand[c] for c in ["v_gene_a", "j_gene_a", "cdr3_a",
                                                      "v_b", "j_gene_b", "cdr3_b_aa"]}))
    if len(th):
        th = th.rename(columns={"TCR_name": "tcr_name"})
        th = th[[c for c in ["tcr_name", "TRA_aa", "TRB_aa", "TRA_nt", "TRB_nt"] if c in th.columns]]
        panel = panel.merge(th, on="tcr_name", how="left")
        panel = panel[panel.TRA_aa.notna() & panel.TRB_aa.notna()]
        log(f"  with both chains stitched: {len(panel):,} rows, {panel.tcr_name.nunique():,} TCRs")

    # the cap must not cost whole TCRs: every TCR gets its best row first, then the
    # remaining budget is filled by tier / distance / rank
    panel = panel.sort_values(["tier", "rank_EL", "dist"])
    first = panel.drop_duplicates("tcr_name")
    rest = panel.drop(first.index)
    keep = (pd.concat([first, rest.head(max(0, args.cap - len(first)))])
            .sort_values(["tier", "dist", "rank_EL"]).reset_index(drop=True))
    keep.to_csv(OUT / f"af3_panel{args.tag}.csv", index=False)
    (keep.drop_duplicates("tcr_name")[["tcr_name", "donor", "v_b", "cdr3_b_aa", "j_gene_b",
                                       "v_gene_a", "cdr3_a", "j_gene_a", "dist",
                                       "ref_cdr3_b_aa", "tier", "TRA_aa", "TRB_aa"]]
     .to_csv(OUT / f"af3_panel_tcrs{args.tag}.csv", index=False))
    log(f"panel: {len(keep):,} AF3 jobs, {keep.tcr_name.nunique():,} TCRs, "
        f"{keep.net_allele.nunique()} alleles, {keep.peptide.nunique()} peptides")
    print(keep.groupby("tier").agg(rows=("tcr_name", "size"), TCRs=("tcr_name", "nunique"),
                                   donors=("donor", "nunique"),
                                   median_rank=("rank_EL", "median")).to_string(), flush=True)
    figure(keep, args.tag)


def _row(c, r, s, p, epi, mode):
    return {"tcr_name": c.name, "donor": c.donor, "v_b": c.v_b, "cdr3_b_aa": c.cdr3_b_aa,
            "j_gene_b": c.j_gene_b, "v_gene_a": c.v_gene_a, "cdr3_a": c.cdr3_a,
            "j_gene_a": c.j_gene_a, "n_cells": c.n_cells, "dist": c.dist,
            "ref_v_b": c.ref_v_b, "ref_cdr3_b_aa": c.ref_cdr3_b_aa,
            "antigen": s, "protein": PROT[s], "epitope": epi, "peptide_from": mode,
            "epitope_mapped": c.epitope_mapped, "restriction_mapped": c.restriction_mapped,
            "gbs_restriction": c.gbs_restriction, "locus": r.locus, "allele": r.allele,
            "net_allele": r.net_allele, "peptide": p.peptide, "pep_pos": p.pos, "core": p.core,
            "rank_EL": p.rank_EL, "rank_BA": p.rank_BA, "affinity_nM": p.affinity_nM,
            "bind": "strong" if p.rank_EL <= 1 else ("weak" if p.rank_EL <= 5 else "-")}


def figure(k, tag=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.9))
    cols = {1: "#2f7d4f", 2: "#5aa06f", 3: "#c9a227", 4: "#b8b8b8"}

    ax = axes[0]
    t = k.groupby("tier").tcr_name.agg(["size", "nunique"])
    ax.bar(t.index - 0.17, t["size"], width=0.34, color=[cols[i] for i in t.index], label="AF3 jobs")
    ax.bar(t.index + 0.17, t["nunique"], width=0.34, color=[cols[i] for i in t.index],
           alpha=0.45, label="TCRs")
    for i, (a, b) in zip(t.index, t.values):
        ax.text(i - 0.17, a, int(a), ha="center", va="bottom", fontsize=8)
        ax.text(i + 0.17, b, int(b), ha="center", va="bottom", fontsize=8)
    lab = {1: "1\nd<=12\nepitope", 2: "2\nd<=28\nepitope", 3: "3\nantigen\nscan",
           4: "4\nDR\nassumed"}
    ax.set_xticks(t.index)
    ax.set_xticklabels([lab[i] for i in t.index], fontsize=8)
    ax.set_ylabel("rows")
    ax.legend(fontsize=8, frameon=False)
    ax.set_title("A  panel composition", fontsize=10, loc="left")
    ax.spines[["top", "right"]].set_visible(False)

    ax = axes[1]
    for tier, g in k.groupby("tier"):
        ax.scatter(g.dist, g.rank_EL, s=12, color=cols[tier], alpha=0.65, label=f"tier {tier}")
    ax.set_yscale("log")
    ax.invert_yaxis()
    ax.axhline(1, color="#2f7d4f", ls="--", lw=0.8)
    ax.axhline(5, color="#c9a227", ls="--", lw=0.8)
    ax.set_xlabel("tcrdist to the GBS myelin-specific beta chain")
    ax.set_ylabel("%Rank_EL")
    ax.legend(fontsize=8, frameon=False)
    ax.set_title("B  TCR similarity vs predicted binding", fontsize=10, loc="left")
    ax.spines[["top", "right"]].set_visible(False)

    ax = axes[2]
    vc = k.groupby(["antigen"]).tcr_name.nunique().sort_values()
    ax.barh(range(len(vc)), vc.values, color="#4a6fa5", height=0.6)
    ax.set_yticks(range(len(vc)))
    ax.set_yticklabels(vc.index, fontsize=9)
    for i, v in enumerate(vc.values):
        ax.text(v + 1, i, int(v), va="center", fontsize=8)
    ax.set_xlabel("TCRs")
    ax.set_title(f"C  antigen ({k.donor.nunique()} donors)", fontsize=10, loc="left")
    ax.spines[["top", "right"]].set_visible(False)

    fig.suptitle(f"AlphaFold 3 panel: {len(k):,} TCR-peptide-MHC complexes from "
                 f"{k.tcr_name.nunique():,} paired 10x TCRs matching GBS myelin-specific clones",
                 fontsize=11, x=0.01, ha="left")
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig_af3_panel{tag}.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)
    log(f"figure -> {OUT}/fig_af3_panel{tag}.png")


if __name__ == "__main__":
    main()
