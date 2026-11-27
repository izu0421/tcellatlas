"""Paper figures for the CIDP disease-associated TCR analysis.

Figures (vector PDF into --fig-dir, one file per figure, plus the numbers behind
each panel as CSV into <fig-dir>/source_data/):

  fig1_cohort_repertoire.pdf   cohort design, sequencing depth, clonal structure
  fig2_motif_landscape.pdf     clone-level TCR similarity landscape (cell2tcr motifs)
  fig3_disease_tcrs.pdf        TCRfish matches to the nerve/GBS reference
  fig4_longitudinal.pdf        disease-associated clones across clinical stages

Inputs
------
  dt_out/combined_omniscope_dt_by_cell_cell2tcr_motifs.h5ad   clone-level, has X_umap
  dt_out/combined_omniscope_dt_by_cell_cell2tcr_tcrfish.h5ad  cell-level (obs cached to parquet)
  dt_out/nerve_fish_clonotypes_{fixed,raw}.parquet            from 3_5_fish_nerve_clonotypes.py
  dt_out/nerve_fish_pairs_fixed.parquet
  dt_out/nerve_gbs_reference.csv

Abundances are reported as a fraction of each sample's total UMI, because
sequencing depth differs ~10x across samples (23k-243k cells).

Usage
-----
  python 4_0_paper_figures.py                 # all figures
  python 4_0_paper_figures.py --figures 3 4   # a subset
"""

import argparse
from pathlib import Path

import anndata as ad
import matplotlib as mpl
import numpy as np
import pandas as pd

mpl.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# --------------------------------------------------------------------------- #
# Style
# --------------------------------------------------------------------------- #

# Okabe-Ito: a published colourblind-safe categorical set, assigned in fixed
# order so a series keeps its colour across every figure.
OKABE_ITO = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
             "#7A4E9E", "#8C6D31"]
GREY = "#B8B8B8"
INK = "#1A1A1A"
INK_MUTED = "#6E6E6E"
SEQ_CMAP = "Blues"  # single hue, light -> dark, for magnitude

DONOR_ORDER = ["ChHu", "ChMo", "ClOd", "PhSt", "SiGr", "ToLa"]
DONOR_COLOR = dict(zip(DONOR_ORDER, OKABE_ITO))

# Specificity labels of the nerve/GBS reference, in a fixed display order:
# clinical diagnoses first, then myelin autoantigens, then controls.
SPEC_ORDER = ["CIDP", "CIAP", "PPN", "DPN", "OIN", "ONIN", "VN",
              "P0", "P2", "PMP22", "CMV", "P0-CMV", "P2-CMV", "CMV-P0/P2", "CTRL"]
SPEC_COLOR = {
    "CIDP": OKABE_ITO[0], "CIAP": OKABE_ITO[1], "PPN": OKABE_ITO[2],
    "DPN": OKABE_ITO[3], "P0": OKABE_ITO[4], "P2": OKABE_ITO[5],
    "PMP22": OKABE_ITO[6], "OIN": OKABE_ITO[7],
}

CLINICAL_STAGE = {
    "ChHu_v1": "untreated", "ChHu_v2": "flare", "ChHu_v3": "post-IVIg",
    "ChMo_v1": "untreated", "ChMo_v2": "pre-IVIg", "ChMo_v3": "improved",
    "ClOd_v1": "flare", "ClOd_v2": "pre-IVIg", "ClOd_v3": "flare", "ClOd_v4": "post-IVIg",
    "PhSt_v1": "pre-IVIg (eq1)", "PhSt_v2": "pre-IVIg (eq2)",
    "SiGr": "untreated",
    "ToLa_v1": "pre-IVIg", "ToLa_v2": "post-IVIg",
}


def set_style():
    mpl.rcParams.update({
        "pdf.fonttype": 42,          # editable text in Illustrator
        "ps.fonttype": 42,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 7,
        "axes.titlesize": 8,
        "axes.labelsize": 7,
        "axes.labelcolor": INK,
        "axes.edgecolor": "#4D4D4D",
        "axes.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "legend.fontsize": 6.5,
        "legend.frameon": False,
        "legend.handlelength": 1.2,
        "legend.handletextpad": 0.5,
        "legend.labelspacing": 0.3,
        "lines.linewidth": 1.0,
        "grid.color": "#E6E6E6",
        "grid.linewidth": 0.5,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
    })


def panel_label(ax, letter, dx=-0.16, dy=1.06):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=9, fontweight="bold",
            va="top", ha="left", color=INK)


def donor_of(sample):
    return str(sample).split("_")[0]


def visit_of(sample):
    parts = str(sample).split("_")
    return int(parts[1][1:]) if len(parts) > 1 and parts[1].startswith("v") else 1


def sample_order():
    """Samples grouped by donor, ordered by visit."""
    return sorted(CLINICAL_STAGE, key=lambda s: (DONOR_ORDER.index(donor_of(s)), visit_of(s)))


# --------------------------------------------------------------------------- #
# Data loading
# --------------------------------------------------------------------------- #

CELL_OBS_CACHE = "cell_obs_slim.parquet"
CELL_OBS_COLS = ["individual", "clone_id", "motif", "UMI_total", "UMI_TRA", "UMI_TRB",
                 "cdr3_a_aa", "cdr3_b_aa", "v_a_gene", "v_b_gene", "j_b_gene",
                 "tcrfish_hits", "tcrfish_closest_match", "tcrfish_closest_match_distance"]


def load_cell_obs(out_dir, tcrfish_h5ad):
    """Cell-level obs, cached to parquet (the source h5ad is 458 MB on a slow FS)."""
    cache = out_dir / CELL_OBS_CACHE
    if cache.exists():
        return pd.read_parquet(cache)
    print(f"caching cell obs -> {cache}", flush=True)
    obs = ad.read_h5ad(tcrfish_h5ad, backed="r").obs
    slim = obs[[c for c in CELL_OBS_COLS if c in obs.columns]].copy()
    slim.to_parquet(cache)
    return slim


def load_clones(motifs_h5ad):
    """Clone-level AnnData with the precomputed UMAP."""
    return ad.read_h5ad(motifs_h5ad)


def load_nerve_fish(out_dir, mode="fixed"):
    p = out_dir / f"nerve_fish_clonotypes_{mode}.parquet"
    return pd.read_parquet(p) if p.exists() else None


def load_nerve_pairs(out_dir, mode="fixed"):
    p = out_dir / f"nerve_fish_pairs_{mode}.parquet"
    return pd.read_parquet(p) if p.exists() else None


def sample_totals(cells):
    """Total UMI and cell count per sample, for depth normalisation."""
    return (cells.groupby("individual", observed=True)
            .agg(total_umi=("UMI_total", "sum"), n_cells=("UMI_total", "size"),
                 n_clones=("clone_id", "nunique"))
            .reindex(sample_order()))


def clonotype_sample_abundance(cells):
    """UMI fraction of each beta clonotype within each sample."""
    g = (cells.groupby(["individual", "cdr3_b_aa", "v_b_gene"], observed=True)["UMI_total"]
         .sum().reset_index(name="umi"))
    tot = g.groupby("individual", observed=True)["umi"].transform("sum")
    g["umi_frac"] = g["umi"] / tot
    return g


# --------------------------------------------------------------------------- #
# Figure 1 - cohort and repertoire overview
# --------------------------------------------------------------------------- #

def fig1(cells, clones, fig_dir, src_dir):
    totals = sample_totals(cells)
    totals["donor"] = [donor_of(s) for s in totals.index]
    totals["visit"] = [visit_of(s) for s in totals.index]
    totals["stage"] = [CLINICAL_STAGE[s] for s in totals.index]
    totals.to_csv(src_dir / "fig1_sample_totals.csv")

    fig = plt.figure(figsize=(7.2, 6.2))
    gs = fig.add_gridspec(2, 2, hspace=0.55, wspace=0.42,
                          height_ratios=[1.0, 1.0], left=0.09, right=0.98)

    # (a) study design: one row per donor, samples along visit axis
    ax = fig.add_subplot(gs[0, 0])
    for i, donor in enumerate(DONOR_ORDER):
        sub = totals[totals["donor"] == donor]
        y = len(DONOR_ORDER) - 1 - i
        ax.plot(sub["visit"], [y] * len(sub), "-", color=GREY, lw=0.8, zorder=1)
        sizes = 14 + 60 * sub["n_cells"] / totals["n_cells"].max()
        ax.scatter(sub["visit"], [y] * len(sub), s=sizes, color=DONOR_COLOR[donor],
                   edgecolor="white", linewidth=0.8, zorder=3)
        for _, r in sub.iterrows():
            ax.annotate(r["stage"], (r["visit"], y), textcoords="offset points",
                        xytext=(0, -11), ha="center", fontsize=5.6, color=INK_MUTED)
    ax.set_yticks(range(len(DONOR_ORDER)))
    ax.set_yticklabels(DONOR_ORDER[::-1])
    ax.set_xticks([1, 2, 3, 4])
    ax.set_xticklabels([f"v{i}" for i in [1, 2, 3, 4]])
    ax.set_xlim(0.6, 4.4)
    ax.set_ylim(-0.55, len(DONOR_ORDER) - 0.35)
    ax.set_xlabel("Visit")
    ax.set_title("Cohort: 6 CIDP donors, 15 samples", loc="left")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.scatter([], [], s=14, color=INK_MUTED, label="fewer cells")
    ax.scatter([], [], s=74, color=INK_MUTED, label="more cells")
    ax.legend(loc="lower right", bbox_to_anchor=(1.02, -0.02), title=None)
    panel_label(ax, "a")

    # (b) depth: cells and clones per sample (separate axes, never a dual axis)
    ax = fig.add_subplot(gs[0, 1])
    order = list(totals.index)
    y = np.arange(len(order))
    h = 0.38
    colors = [DONOR_COLOR[donor_of(s)] for s in order]
    ax.barh(y - h / 2, totals["n_cells"], height=h, color=colors, edgecolor="white",
            linewidth=0.4, label="cells")
    ax.barh(y + h / 2, totals["n_clones"], height=h, color=colors, edgecolor="white",
            linewidth=0.4, alpha=0.45, label="clones")
    ax.set_yticks(y)
    ax.set_yticklabels(order)
    ax.invert_yaxis()
    ax.set_xscale("log")
    ax.set_xlabel("Count (log scale)")
    ax.set_title("Sequencing depth per sample", loc="left")
    ax.legend(handles=[
        mpl.patches.Patch(facecolor=INK_MUTED, label="cells"),
        mpl.patches.Patch(facecolor=INK_MUTED, alpha=0.45, label="clones"),
    ], loc="lower right")
    panel_label(ax, "b")

    # (c) rank-abundance of clonotypes per sample
    ax = fig.add_subplot(gs[1, 0])
    ab = clonotype_sample_abundance(cells)
    rank_rows = []
    for s in order:
        f = np.sort(ab.loc[ab["individual"] == s, "umi_frac"].to_numpy())[::-1]
        r = np.arange(1, len(f) + 1)
        ax.plot(r, f, color=DONOR_COLOR[donor_of(s)], lw=0.9,
                alpha=0.55 + 0.12 * (visit_of(s) - 1))
        rank_rows.append(pd.DataFrame({"sample": s, "rank": r, "umi_frac": f}))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Clonotype rank")
    ax.set_ylabel("Fraction of sample UMI")
    ax.set_title("Clonal size distribution", loc="left")
    ax.legend(handles=[Line2D([], [], color=DONOR_COLOR[d], label=d) for d in DONOR_ORDER],
              loc="lower left", ncol=2)
    pd.concat(rank_rows).to_csv(src_dir / "fig1_rank_abundance.csv", index=False)
    panel_label(ax, "c")

    # (d) clonality (1 - normalised Shannon entropy) per sample
    ax = fig.add_subplot(gs[1, 1])
    rows = []
    for s in order:
        p = ab.loc[ab["individual"] == s, "umi_frac"].to_numpy()
        p = p[p > 0]
        clonality = 1 - (-(p * np.log(p)).sum() / np.log(len(p)))
        rows.append({"sample": s, "donor": donor_of(s), "visit": visit_of(s),
                     "stage": CLINICAL_STAGE[s], "n_clonotypes": len(p),
                     "clonality": clonality})
    cl = pd.DataFrame(rows)
    cl.to_csv(src_dir / "fig1_clonality.csv", index=False)
    for donor, sub in cl.groupby("donor"):
        sub = sub.sort_values("visit")
        ax.plot(sub["visit"], sub["clonality"], "-o", color=DONOR_COLOR[donor],
                markersize=4, markeredgecolor="white", markeredgewidth=0.7, label=donor)
        last = sub.iloc[-1]
        ax.annotate(donor, (last["visit"], last["clonality"]), textcoords="offset points",
                    xytext=(7, 0), fontsize=6, color=DONOR_COLOR[donor], va="center",
                    path_effects=[pe.withStroke(linewidth=2, foreground="white")])
    ax.set_xticks([1, 2, 3, 4])
    ax.set_xticklabels([f"v{i}" for i in [1, 2, 3, 4]])
    ax.set_xlim(0.75, 4.6)
    ax.set_xlabel("Visit")
    ax.set_ylabel("Clonality (1 - Shannon evenness)")
    ax.set_title("Repertoire clonality per visit", loc="left")
    panel_label(ax, "d")

    out = fig_dir / "fig1_cohort_repertoire.pdf"
    fig.savefig(out)
    plt.close(fig)
    print("wrote", out, flush=True)


# --------------------------------------------------------------------------- #
# Figure 2 - motif landscape
# --------------------------------------------------------------------------- #

def fig2(cells, clones, fig_dir, src_dir):
    umap = clones.obsm["X_umap"]
    cobs = clones.obs.copy()
    cobs["donor"] = [donor_of(s) for s in cobs["sample"]]

    # motif composition: clones per motif, donors per motif
    motif_stats = (cobs.groupby("c2t_motif", observed=True)
                   .agg(n_clones=("count", "size"), n_cells=("count", "sum"),
                        n_donors=("donor", "nunique"))
                   .reset_index())
    motif_stats.to_csv(src_dir / "fig2_motif_stats.csv", index=False)
    public = set(motif_stats.loc[motif_stats["n_donors"] > 1, "c2t_motif"])
    cobs["is_public"] = cobs["c2t_motif"].isin(public)

    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(2, 2, hspace=0.35, wspace=0.3, left=0.08, right=0.97)

    def umap_ax(gs_slot, title):
        ax = fig.add_subplot(gs_slot)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(title, loc="left")
        ax.set_aspect("equal")
        return ax

    # (a) UMAP by donor
    ax = umap_ax(gs[0, 0], f"TCR similarity landscape ({clones.n_obs:,} clones)")
    for donor in DONOR_ORDER:
        m = (cobs["donor"] == donor).to_numpy()
        ax.scatter(umap[m, 0], umap[m, 1], s=1.2, color=DONOR_COLOR[donor], alpha=0.55,
                   linewidths=0, rasterized=True, label=donor)
    ax.legend(handles=[Line2D([], [], marker="o", linestyle="", markersize=3.5,
                              color=DONOR_COLOR[d], label=d) for d in DONOR_ORDER],
              loc="lower left", bbox_to_anchor=(0, 1.14), ncol=6,
              columnspacing=0.8, borderaxespad=0)
    panel_label(ax, "a", dx=-0.06)

    # (b) UMAP by clone size
    ax = umap_ax(gs[0, 1], "Clone size")
    size = cobs["count"].to_numpy()
    o = np.argsort(size)  # large clones drawn on top
    sc = ax.scatter(umap[o, 0], umap[o, 1], c=np.log10(size[o]), s=1.4, cmap=SEQ_CMAP,
                    alpha=0.9, linewidths=0, rasterized=True, vmin=0)
    cb = fig.colorbar(sc, ax=ax, fraction=0.035, pad=0.02)
    cb.set_label("log$_{10}$ cells per clone", fontsize=6.5)
    cb.ax.tick_params(labelsize=6)
    cb.outline.set_visible(False)
    panel_label(ax, "b", dx=-0.06)

    # (c) motif size distribution
    ax = fig.add_subplot(gs[1, 0])
    vc = motif_stats["n_clones"].value_counts().sort_index()
    ax.plot(vc.index, vc.values, "-", color=OKABE_ITO[0], lw=1.1)
    ax.scatter(vc.index, vc.values, s=8, color=OKABE_ITO[0], zorder=3, linewidths=0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Clones per motif")
    ax.set_ylabel("Number of motifs")
    n_multi = int((motif_stats["n_clones"] > 1).sum())
    ax.set_title(f"Motif sizes: {len(motif_stats):,} motifs, "
                 f"{n_multi:,} with >1 clone", loc="left")
    ax.annotate(f"{len(public):,} motifs span >1 donor",
                xy=(0.97, 0.92), xycoords="axes fraction", ha="right",
                fontsize=6.5, color=INK_MUTED)
    panel_label(ax, "c")

    # (d) UMAP: cross-donor (public) motifs
    ax = umap_ax(gs[1, 1], "Motifs shared across donors")
    m = cobs["is_public"].to_numpy()
    ax.scatter(umap[~m, 0], umap[~m, 1], s=1.0, color="#DCDCDC", alpha=0.7,
               linewidths=0, rasterized=True)
    ax.scatter(umap[m, 0], umap[m, 1], s=2.4, color=OKABE_ITO[1], alpha=0.85,
               linewidths=0, rasterized=True)
    ax.legend(handles=[
        Line2D([], [], marker="o", linestyle="", markersize=3.5, color="#DCDCDC",
               label="donor-private motif"),
        Line2D([], [], marker="o", linestyle="", markersize=3.5, color=OKABE_ITO[1],
               label=f"shared motif (n={len(public):,})"),
    ], loc="upper left")
    panel_label(ax, "d", dx=-0.06)

    out = fig_dir / "fig2_motif_landscape.pdf"
    fig.savefig(out)
    plt.close(fig)
    print("wrote", out, flush=True)


# --------------------------------------------------------------------------- #
# Figure 3 - disease-associated TCRs
# --------------------------------------------------------------------------- #

def spec_color(label):
    return SPEC_COLOR.get(label, GREY)


def fig3(cells, clones, fish_fixed, fish_raw, pairs, ref, fig_dir, src_dir):
    hit = fish_fixed[fish_fixed["nerve_hits"] > 0].copy()
    hit.to_csv(src_dir / "fig3_hit_clonotypes.csv", index=False)

    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(2, 2, hspace=0.5, wspace=0.4, left=0.1, right=0.97)

    # (a) hits per reference specificity label
    ax = fig.add_subplot(gs[0, 0])
    by_spec = (hit.groupby("nerve_closest_match", observed=True)
               .agg(n_clonotypes=("n_cells", "size"), n_cells=("n_cells", "sum"))
               .reset_index())
    order = [s for s in SPEC_ORDER if s in set(by_spec["nerve_closest_match"])]
    by_spec = by_spec.set_index("nerve_closest_match").reindex(order).reset_index()
    by_spec["ref_size"] = [int((ref["Specificity"] == s).sum()) for s in by_spec["nerve_closest_match"]]
    by_spec.to_csv(src_dir / "fig3_hits_by_specificity.csv", index=False)

    y = np.arange(len(by_spec))
    ax.barh(y, by_spec["n_clonotypes"], color=[spec_color(s) for s in by_spec["nerve_closest_match"]],
            height=0.62, edgecolor="white", linewidth=0.4)
    for yi, (n, nc) in enumerate(zip(by_spec["n_clonotypes"], by_spec["n_cells"])):
        ax.annotate(f"{n:,} ({nc:,} cells)", (n, yi), textcoords="offset points",
                    xytext=(3, 0), va="center", fontsize=6, color=INK_MUTED)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{s}  (ref n={r:,})" for s, r in
                        zip(by_spec["nerve_closest_match"], by_spec["ref_size"])])
    ax.invert_yaxis()
    ax.set_xlabel("Query clonotypes with a match")
    ax.set_xlim(0, by_spec["n_clonotypes"].max() * 1.45)
    ax.set_title("Nearest nerve/GBS reference label", loc="left")
    panel_label(ax, "a")

    # (b) match distance distribution, and the effect of the CDR3 fix
    ax = fig.add_subplot(gs[0, 1])
    bins = np.arange(-1.5, 30.5, 3)
    ax.hist(hit["nerve_closest_distance"], bins=bins, color=OKABE_ITO[0], alpha=0.85,
            edgecolor="white", linewidth=0.5, label=f"C-corrected (n={len(hit):,})")
    if fish_raw is not None:
        raw_hit = fish_raw[fish_raw["nerve_hits"] > 0]
        ax.hist(raw_hit["nerve_closest_distance"], bins=bins, histtype="step",
                color=OKABE_ITO[1], linewidth=1.2,
                label=f"uncorrected CDR3 (n={len(raw_hit):,})")
        pd.DataFrame({
            "distance": np.concatenate([hit["nerve_closest_distance"],
                                        raw_hit["nerve_closest_distance"]]),
            "mode": ["C-corrected"] * len(hit) + ["uncorrected"] * len(raw_hit),
        }).to_csv(src_dir / "fig3_match_distances.csv", index=False)
    ax.set_xlabel("TCRdist to nearest reference TCR")
    ax.set_ylabel("Query clonotypes")
    ax.set_title("Match distance", loc="left")
    ax.legend(loc="upper left")
    panel_label(ax, "b")

    # (c) motif x specificity: how many hit clonotypes
    ax = fig.add_subplot(gs[1, 0])
    hm = hit[hit["motif"].notna()].copy()
    piv = (hm.pivot_table(index="motif", columns="nerve_closest_match",
                          values="n_cells", aggfunc="size", fill_value=0))
    if piv.size:
        piv = piv.reindex(columns=[c for c in SPEC_ORDER if c in piv.columns])
        piv = piv.loc[piv.sum(axis=1).sort_values(ascending=False).index[:22]]
        piv.to_csv(src_dir / "fig3_motif_by_specificity.csv")
        im = ax.imshow(piv.to_numpy(), cmap=SEQ_CMAP, aspect="auto",
                       vmin=0, vmax=max(1, piv.to_numpy().max()))
        ax.set_xticks(range(piv.shape[1]))
        ax.set_xticklabels(piv.columns, rotation=45, ha="right")
        ax.set_yticks(range(piv.shape[0]))
        ax.set_yticklabels([f"motif {int(m)}" for m in piv.index], fontsize=5.6)
        for i in range(piv.shape[0]):
            for j in range(piv.shape[1]):
                v = piv.iat[i, j]
                if v:
                    ax.text(j, i, int(v), ha="center", va="center", fontsize=5,
                            color="white" if v > piv.to_numpy().max() * 0.6 else INK)
        cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
        cb.set_label("hit clonotypes", fontsize=6.5)
        cb.ax.tick_params(labelsize=6)
        cb.outline.set_visible(False)
        ax.set_title("Motifs carrying disease-associated TCRs", loc="left")
        for sp in ax.spines.values():
            sp.set_visible(False)
    panel_label(ax, "c")

    # (d) TRBV usage: hit clonotypes vs whole repertoire
    ax = fig.add_subplot(gs[1, 1])
    all_v = fish_fixed.groupby("v_b_gene", observed=True)["n_cells"].size()
    hit_v = hit.groupby("v_b_gene", observed=True)["n_cells"].size()
    vdf = pd.DataFrame({"all": all_v, "hit": hit_v}).fillna(0)
    vdf["all_frac"] = vdf["all"] / vdf["all"].sum()
    vdf["hit_frac"] = vdf["hit"] / max(vdf["hit"].sum(), 1)
    vdf = vdf.sort_values("hit_frac", ascending=False).head(12).iloc[::-1]
    vdf.to_csv(src_dir / "fig3_vgene_usage.csv")
    y = np.arange(len(vdf))
    ax.hlines(y, vdf["all_frac"], vdf["hit_frac"], color=GREY, lw=0.9, zorder=1)
    ax.scatter(vdf["all_frac"], y, s=16, color=GREY, zorder=3, linewidths=0,
               label="all clonotypes")
    ax.scatter(vdf["hit_frac"], y, s=18, color=OKABE_ITO[0], zorder=4,
               edgecolor="white", linewidth=0.5, label="hit clonotypes")
    ax.set_yticks(y)
    ax.set_yticklabels([str(v).replace("*01", "") for v in vdf.index], fontsize=6)
    ax.set_xlabel("Fraction of clonotypes")
    ax.set_title("TRBV usage of matched clonotypes", loc="left")
    ax.legend(loc="lower right")
    panel_label(ax, "d")

    out = fig_dir / "fig3_disease_tcrs.pdf"
    fig.savefig(out)
    plt.close(fig)
    print("wrote", out, flush=True)


# --------------------------------------------------------------------------- #
# Figure 4 - longitudinal dynamics
# --------------------------------------------------------------------------- #

def fig4(cells, fish_fixed, pairs, fig_dir, src_dir):
    hit = fish_fixed[fish_fixed["nerve_hits"] > 0][
        ["cdr3_b_aa", "v_b_gene", "motif", "nerve_closest_match", "nerve_closest_distance"]
    ].copy()

    ab = clonotype_sample_abundance(cells)
    ab = ab.merge(hit, on=["cdr3_b_aa", "v_b_gene"], how="inner")
    ab["donor"] = [donor_of(s) for s in ab["individual"]]
    ab["visit"] = [visit_of(s) for s in ab["individual"]]
    ab["stage"] = [CLINICAL_STAGE[s] for s in ab["individual"]]
    ab.to_csv(src_dir / "fig4_hit_clonotype_abundance.csv", index=False)

    # aggregate burden of disease-associated clonotypes per sample
    burden = (ab.groupby(["individual", "donor", "visit", "stage"], observed=True)
              .agg(umi_frac=("umi_frac", "sum"), n_clonotypes=("umi_frac", "size"))
              .reset_index())
    burden.to_csv(src_dir / "fig4_burden.csv", index=False)

    fig = plt.figure(figsize=(7.2, 7.4))
    gs = fig.add_gridspec(3, 2, hspace=0.62, wspace=0.35, left=0.1, right=0.97,
                          height_ratios=[1.0, 1.15, 1.0])

    # (a) total burden per sample across visits, one line per donor
    ax = fig.add_subplot(gs[0, 0])
    for donor, sub in burden.groupby("donor"):
        sub = sub.sort_values("visit")
        ax.plot(sub["visit"], sub["umi_frac"] * 100, "-o", color=DONOR_COLOR[donor],
                markersize=4, markeredgecolor="white", markeredgewidth=0.7)
        last = sub.iloc[-1]
        ax.annotate(donor, (last["visit"], last["umi_frac"] * 100),
                    textcoords="offset points", xytext=(7, 0), fontsize=6,
                    color=DONOR_COLOR[donor], va="center",
                    path_effects=[pe.withStroke(linewidth=2, foreground="white")])
    ax.set_xticks([1, 2, 3, 4])
    ax.set_xticklabels([f"v{i}" for i in [1, 2, 3, 4]])
    ax.set_xlim(0.75, 4.7)
    ax.set_xlabel("Visit")
    ax.set_ylabel("% of sample UMI")
    ax.set_title("Burden of nerve-reference-matched clonotypes", loc="left")
    panel_label(ax, "a")

    # (b) number of distinct matched clonotypes per sample, by clinical stage
    ax = fig.add_subplot(gs[0, 1])
    for donor, sub in burden.groupby("donor"):
        sub = sub.sort_values("visit")
        ax.plot(sub["visit"], sub["n_clonotypes"], "-o", color=DONOR_COLOR[donor],
                markersize=4, markeredgecolor="white", markeredgewidth=0.7)
        for _, r in sub.iterrows():
            ax.annotate(r["stage"], (r["visit"], r["n_clonotypes"]),
                        textcoords="offset points", xytext=(0, 6), ha="center",
                        fontsize=5.2, color=INK_MUTED, rotation=30)
    ax.set_xticks([1, 2, 3, 4])
    ax.set_xticklabels([f"v{i}" for i in [1, 2, 3, 4]])
    ax.set_xlim(0.75, 4.5)
    ax.set_xlabel("Visit")
    ax.set_ylabel("Matched clonotypes")
    ax.set_title("Distinct matched clonotypes per sample", loc="left")
    ax.legend(handles=[Line2D([], [], color=DONOR_COLOR[d], marker="o", markersize=3.5,
                              label=d) for d in DONOR_ORDER], loc="upper left", ncol=2)
    panel_label(ax, "b")

    # (c) per-donor trajectories of individual matched clonotypes, coloured by label
    donors_with = [d for d in DONOR_ORDER if (ab["donor"] == d).any() and
                   ab.loc[ab["donor"] == d, "visit"].nunique() > 1]
    inner = gs[1, :].subgridspec(1, max(len(donors_with), 1), wspace=0.35)
    for k, donor in enumerate(donors_with):
        ax = fig.add_subplot(inner[0, k])
        sub = ab[ab["donor"] == donor]
        visits = sorted(sub["visit"].unique())
        for (cdr3, v), g in sub.groupby(["cdr3_b_aa", "v_b_gene"], observed=True):
            g = g.sort_values("visit")
            if len(g) < 2:
                continue
            ax.plot(g["visit"], g["umi_frac"] * 100, "-",
                    color=spec_color(g["nerve_closest_match"].iloc[0]), lw=0.8, alpha=0.75)
        ax.set_yscale("log")
        ax.set_xticks(visits)
        ax.set_xticklabels([CLINICAL_STAGE[f"{donor}_v{v}"].replace(" ", "\n")
                            for v in visits], fontsize=5.2, rotation=0)
        ax.set_title(donor, loc="left", fontsize=7)
        if k == 0:
            ax.set_ylabel("% of sample UMI")
            panel_label(ax, "c", dx=-0.42)
    if donors_with:
        labels_present = [s for s in SPEC_ORDER if s in set(ab["nerve_closest_match"])]
        fig.legend(handles=[Line2D([], [], color=spec_color(s), label=s) for s in labels_present],
                   loc="center", bbox_to_anchor=(0.5, 0.415), ncol=len(labels_present),
                   fontsize=6.5)

    # (d) donor x matched-motif matrix (public disease-associated motifs)
    ax = fig.add_subplot(gs[2, 0])
    mm = ab[ab["motif"].notna()].copy()
    piv = mm.pivot_table(index="motif", columns="donor", values="umi_frac", aggfunc="max",
                         fill_value=0)
    if piv.size:
        piv = piv.reindex(columns=[d for d in DONOR_ORDER if d in piv.columns])
        n_donors = (piv > 0).sum(axis=1)
        piv = piv.loc[n_donors.sort_values(ascending=False).index[:20]]
        piv.to_csv(src_dir / "fig4_motif_by_donor.csv")
        im = ax.imshow(np.log10(piv.to_numpy() * 100 + 1e-4), cmap=SEQ_CMAP, aspect="auto")
        ax.set_xticks(range(piv.shape[1]))
        ax.set_xticklabels(piv.columns, rotation=45, ha="right")
        ax.set_yticks(range(piv.shape[0]))
        ax.set_yticklabels([f"motif {int(m)}" for m in piv.index], fontsize=5.6)
        cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
        cb.set_label("log$_{10}$ max % of UMI", fontsize=6.5)
        cb.ax.tick_params(labelsize=6)
        cb.outline.set_visible(False)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title("Matched motifs shared across donors", loc="left")
    panel_label(ax, "d")

    # (e) top matched clonotypes with their reference match
    ax = fig.add_subplot(gs[2, 1])
    ax.axis("off")
    top = (ab.groupby(["cdr3_b_aa", "v_b_gene", "nerve_closest_match",
                       "nerve_closest_distance"], observed=True)
           .agg(max_frac=("umi_frac", "max"), n_samples=("umi_frac", "size"),
                n_donors=("donor", "nunique"))
           .reset_index()
           .sort_values(["n_donors", "max_frac"], ascending=False)
           .head(10))
    if pairs is not None and len(pairs):
        best = (pairs.sort_values("distance")
                .drop_duplicates(subset=["cdr3_b_aa", "v_b_gene"])
                [["cdr3_b_aa", "v_b_gene", "ref_cdr3_b_aa", "Specificity"]])
        top = top.merge(best, on=["cdr3_b_aa", "v_b_gene"], how="left")
    top.to_csv(src_dir / "fig4_top_clonotypes.csv", index=False)

    ax.set_title("Top matched clonotypes", loc="left")
    cols = ["CDR3β", "TRBV", "label", "dist", "% UMI", "donors"]
    widths = [0.36, 0.19, 0.11, 0.08, 0.13, 0.13]
    xs = np.cumsum([0] + widths[:-1])
    for x, c in zip(xs, cols):
        ax.text(x, 0.96, c, fontsize=6, fontweight="bold", color=INK, va="top")
    for i, (_, r) in enumerate(top.iterrows()):
        yy = 0.87 - i * 0.088
        vals = [r["cdr3_b_aa"], str(r["v_b_gene"]).replace("*01", ""),
                r["nerve_closest_match"], f"{r['nerve_closest_distance']:.0f}",
                f"{r['max_frac'] * 100:.3f}", f"{int(r['n_donors'])}"]
        for x, v in zip(xs, vals):
            ax.text(x, yy, v, fontsize=5.8, va="top",
                    color=spec_color(r["nerve_closest_match"]) if v == r["nerve_closest_match"] else INK)
    panel_label(ax, "e", dx=-0.06)

    out = fig_dir / "fig4_longitudinal.pdf"
    fig.savefig(out)
    plt.close(fig)
    print("wrote", out, flush=True)


# --------------------------------------------------------------------------- #

def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out-dir", default="dt_out")
    p.add_argument("--fig-dir", default="figures")
    p.add_argument("--figures", nargs="+", type=int, default=[1, 2, 3, 4])
    return p.parse_args()


def main():
    args = parse_args()
    set_style()
    out_dir = Path(args.out_dir)
    fig_dir = Path(args.fig_dir)
    src_dir = fig_dir / "source_data"
    fig_dir.mkdir(parents=True, exist_ok=True)
    src_dir.mkdir(parents=True, exist_ok=True)

    cells = load_cell_obs(out_dir, out_dir / "combined_omniscope_dt_by_cell_cell2tcr_tcrfish.h5ad")
    print(f"cells: {len(cells):,}", flush=True)

    clones = None
    if any(f in args.figures for f in (1, 2)):
        clones = load_clones(out_dir / "combined_omniscope_dt_by_cell_cell2tcr_motifs.h5ad")
        print(f"clones: {clones.n_obs:,}", flush=True)

    fish_fixed = load_nerve_fish(out_dir, "fixed")
    fish_raw = load_nerve_fish(out_dir, "raw")
    pairs = load_nerve_pairs(out_dir, "fixed")
    ref = pd.read_csv(out_dir / "nerve_gbs_reference.csv")

    if 1 in args.figures:
        fig1(cells, clones, fig_dir, src_dir)
    if 2 in args.figures:
        fig2(cells, clones, fig_dir, src_dir)
    if 3 in args.figures or 4 in args.figures:
        if fish_fixed is None:
            raise SystemExit("Missing nerve_fish_clonotypes_fixed.parquet — "
                             "run 3_5_fish_nerve_clonotypes.py first.")
    if 3 in args.figures:
        fig3(cells, clones, fish_fixed, fish_raw, pairs, ref, fig_dir, src_dir)
    if 4 in args.figures:
        fig4(cells, fish_fixed, pairs, fig_dir, src_dir)


if __name__ == "__main__":
    main()
