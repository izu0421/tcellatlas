"""CDR3 logos for the largest disease-associated (nerve/GBS-matched) motifs.

"Disease-associated" = cell2tcr motifs (`c2t_motif`) that contain at least one
beta clonotype matched to the nerve/GBS reference (`nerve_fish_clonotypes_fixed.parquet`,
from `3_5_fish_nerve_clonotypes.py`).

Two donor-sharing checks, at two different resolutions:

  1. Motif level (cell2tcr clusters on alpha AND beta together): for each
     disease-associated motif, how many donors does it span?
  2. Exact beta-chain level (CDR3b + V gene only, the resolution TCRfish
     matched at): how many donors carry that exact matched beta chain, even if
     paired with a different alpha (and therefore landing in a different
     cell2tcr motif) in each donor?

These can disagree — a beta chain identical across two donors, each paired
with its own alpha, is invisible to check (1) but is exactly the "public
TCR" signal check (2) is built to catch. Both are reported.

Outputs
-------
  figures/disease_motif_logos/motif_<rank>_<id>.pdf   largest disease motifs
  figures/disease_motif_logos/shared_<n>_<cdr3>.pdf    beta chains shared across donors
  figures/source_data/motif_logos_disease_motifs.csv   size/donor/match table, all 132
  figures/source_data/motif_logos_shared_beta_chains.csv
"""

import argparse
from pathlib import Path

import anndata as ad
import logomaker
import matplotlib as mpl
import numpy as np
import pandas as pd

mpl.use("Agg")
import matplotlib.pyplot as plt

# --------------------------------------------------------------------------- #
# draw_cdr3, verbatim (only added `dpi` passthrough on savefig call site, not
# inside the function body itself)
# --------------------------------------------------------------------------- #

def draw_cdr3(df, skip_singletons=False, savefig_title=None, put_title=True, transparent=False):
    '''
    df : pd.DataFrame. Needs to have fields 'subject', 'clone_id', 'cdr3_a/g_aa', 'cdr3_b/d_aa'. Draws the CDR3 alpha and beta logo over all the entries in df, using the most common length. Can handle both alpha beta and gamma delta TCRs.
    skip_singletons : bool. Whether to skip motifs comprised of a single clone.
    savefig_title : None or str. If provided, save figure in savedir and using given title.
    put_title : bool. Whether to display the title.
    transparent : bool. Make background transparent (e.g. for saving the figure).
    '''
    if hasattr(df, 'cdr3_a_aa') and hasattr(df, 'cdr3_b_aa'):
        # Alpha beta TCR
        cdr3_vj_aa = 'cdr3_a_aa'
        cdr3_vdj_aa = 'cdr3_b_aa'
    elif hasattr(df, 'cdr3_g_aa') and hasattr(df, 'cdr3_d_aa'):
        # Gamma delta TCR
        cdr3_vj_aa = 'cdr3_g_aa'
        cdr3_vdj_aa = 'cdr3_d_aa'
    else:
        raise 'No cdr3_aa found.'
    n_shared, n_clones = df.nunique()[['subject','clone_id']].values
    if skip_singletons:
        if n_clones == 1:
            return
    fig, ax = plt.subplots(ncols=2, figsize=(10,1))
    title =  f'Shared by: {n_shared},  Unique clones: {n_clones}'
    for chain_ind, chain in enumerate([cdr3_vj_aa,cdr3_vdj_aa]):
        cdr3 = df[[cdr3_vj_aa,cdr3_vdj_aa]].copy()
        cdr3['length'] = cdr3[chain].apply(lambda x: len(x))
        n_rows = cdr3.length.mode()[0]
        cdr3 = cdr3[cdr3.length==n_rows]

        # AA frequencies for logo
        letters = np.unique(pd.DataFrame([list(x) for x in cdr3[chain]])).tolist()
        logo = pd.DataFrame(np.zeros((n_rows, len(letters))), columns=letters)
        for row in range(n_rows):
            vals = pd.DataFrame([list(x) for x in cdr3[chain]]).value_counts([row], normalize=True).reset_index(name='prop')
            logo.loc[row, vals[row]] = vals['prop'].values

        # plot logo
        logo_plt = logomaker.Logo(logo, color_scheme='chemistry', ax=ax[chain_ind])
        logo_plt.ax.grid(False)
        logo_plt.ax.axis(False)
    if put_title:
        plt.suptitle(title, y=1.2, x=0.6)
    if savefig_title is not None:
        # bbox_inches='tight': the figure canvas is only 1in tall and the
        # suptitle sits at y=1.2 (above it), so a bare savefig() silently
        # clips the title off every saved file.
        plt.savefig(savefig_title, transparent=transparent, bbox_inches='tight')
    plt.show()


# --------------------------------------------------------------------------- #

def donor_of(sample):
    return str(sample).split("_")[0]


def load_disease_clones(out_dir):
    """Clone-level obs (one row per unique alpha+beta+sample clone), plus a
    'donor' column and a flag for whether the motif it belongs to contains a
    nerve/GBS-matched beta clonotype."""
    motifs = ad.read_h5ad(out_dir / "combined_omniscope_dt_by_cell_cell2tcr_motifs.h5ad")
    obs = motifs.obs.copy()
    obs["donor"] = obs["sample"].astype(str).map(donor_of)

    hit = pd.read_parquet(out_dir / "nerve_fish_clonotypes_fixed.parquet")
    hit = hit[hit["nerve_hits"] > 0].copy()

    # (1) motif-level: which c2t_motif ids contain >=1 matched beta clonotype
    disease_motif_ids = set(hit["motif"].dropna().astype(int))
    obs["is_disease_motif"] = obs["c2t_motif"].isin(disease_motif_ids)

    # closest-match label(s) attached to each disease motif, for annotation
    motif_to_match = (
        hit.groupby("motif", observed=True)
        .agg(
            hit_diseases=("nerve_closest_match", lambda s: ", ".join(sorted(set(s)))),
            best_distance=("nerve_closest_distance", "min"),
            n_hit_clonotypes=("cdr3_b_aa", "size"),
        )
        .reset_index()
    )

    return obs, hit, motif_to_match


def rank_disease_motifs(obs, motif_to_match):
    """One row per disease-associated motif, with full-membership size and
    donor span, ranked by total cell count."""
    sub = obs[obs["is_disease_motif"]].copy()
    stats = (
        sub.groupby("c2t_motif", observed=True)
        .agg(
            n_clones=("c2t_clone_id", "size"),
            n_cells=("count", "sum"),
            n_donors=("donor", "nunique"),
            donors=("donor", lambda s: ", ".join(sorted(s.unique()))),
            n_samples=("sample", "nunique"),
        )
        .reset_index()
        .rename(columns={"c2t_motif": "motif"})
        .merge(motif_to_match, on="motif", how="left")
        .sort_values("n_cells", ascending=False)
        .reset_index(drop=True)
    )
    stats.insert(0, "rank", np.arange(1, len(stats) + 1))
    return stats


def shared_beta_chains(hit):
    """Exact (cdr3_b_aa, v_b_gene) matches present in more than one donor,
    independent of which cell2tcr motif each donor's copy landed in."""
    shared = hit[hit["n_donors"] > 1].copy()
    return shared.sort_values("n_cells", ascending=False).reset_index(drop=True)


def draw_motif(obs, motif_id, out_path, title_suffix=""):
    """draw_cdr3 over every clone in a cell2tcr motif, subject = donor."""
    sub = obs[obs["c2t_motif"] == motif_id].copy()
    sub = sub.rename(columns={"donor": "subject", "c2t_clone_id": "clone_id"})
    draw_cdr3(sub, skip_singletons=False, savefig_title=str(out_path), put_title=True)
    plt.close("all")


def draw_shared_beta(obs, cdr3_b_aa, v_b_gene, out_path):
    """draw_cdr3 over every clone carrying an exact matched beta chain,
    pooled across whichever cell2tcr motifs it fell into per donor."""
    sub = obs[(obs["cdr3_b_aa"] == cdr3_b_aa) & (obs["v_b_gene"] == v_b_gene)].copy()
    sub = sub.rename(columns={"donor": "subject", "c2t_clone_id": "clone_id"})
    draw_cdr3(sub, skip_singletons=False, savefig_title=str(out_path), put_title=True)
    plt.close("all")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out-dir", default="dt_out")
    p.add_argument("--fig-dir", default="figures")
    p.add_argument("--top-n", type=int, default=10, help="Largest disease motifs to draw")
    return p.parse_args()


def main():
    args = parse_args()
    out_dir = Path(args.out_dir)
    fig_dir = Path(args.fig_dir)
    logo_dir = fig_dir / "disease_motif_logos"
    src_dir = fig_dir / "source_data"
    logo_dir.mkdir(parents=True, exist_ok=True)
    src_dir.mkdir(parents=True, exist_ok=True)

    obs, hit, motif_to_match = load_disease_clones(out_dir)
    print(f"disease-associated motifs (>=1 nerve/GBS-matched beta clonotype): "
          f"{obs.loc[obs['is_disease_motif'], 'c2t_motif'].nunique()}", flush=True)

    stats = rank_disease_motifs(obs, motif_to_match)
    stats.to_csv(src_dir / "motif_logos_disease_motifs.csv", index=False)
    print(f"\nlargest {args.top_n} disease-associated motifs by cell count:")
    print(stats.head(args.top_n).to_string(index=False))

    print("\nmotif-level donor sharing (cell2tcr clusters on alpha+beta jointly):")
    cross_donor_motifs = stats[stats["n_donors"] > 1]
    if len(cross_donor_motifs):
        print(cross_donor_motifs.to_string(index=False))
    else:
        print(f"  none of the {len(stats)} disease-associated motifs span more than one donor.")

    shared = shared_beta_chains(hit)
    shared.to_csv(src_dir / "motif_logos_shared_beta_chains.csv", index=False)
    print(f"\nexact-beta-chain donor sharing (ignores alpha pairing, "
          f"{len(hit)} matched clonotypes checked):")
    if len(shared):
        print(shared[["cdr3_b_aa", "v_b_gene", "n_cells", "n_samples", "n_donors",
                      "motif", "nerve_closest_match", "nerve_closest_distance"]]
              .to_string(index=False))
    else:
        print("  none.")

    print(f"\ndrawing top {args.top_n} disease motifs -> {logo_dir}/", flush=True)
    for _, r in stats.head(args.top_n).iterrows():
        fname = (f"motif_{int(r['rank']):02d}_id{int(r['motif'])}_"
                 f"{str(r['hit_diseases']).replace(', ', '-')}_"
                 f"n{int(r['n_cells'])}cells.pdf")
        draw_motif(obs, int(r["motif"]), logo_dir / fname)
        print(f"  [{int(r['rank'])}] motif {int(r['motif'])}: "
              f"{int(r['n_clones'])} clones, {int(r['n_cells'])} cells, "
              f"{int(r['n_donors'])} donor(s) ({r['donors']}), "
              f"matched: {r['hit_diseases']} (dist {r['best_distance']:.0f}) -> {fname}")

    if len(shared):
        print(f"\ndrawing {len(shared)} donor-shared exact beta chains -> {logo_dir}/", flush=True)
        for _, r in shared.iterrows():
            fname = (f"shared_{int(r['n_donors'])}donors_{r['cdr3_b_aa']}_"
                     f"{str(r['v_b_gene']).replace('*', '')}.pdf")
            draw_shared_beta(obs, r["cdr3_b_aa"], r["v_b_gene"], logo_dir / fname)
            print(f"  {r['cdr3_b_aa']} / {r['v_b_gene']}: {int(r['n_donors'])} donors "
                  f"-> matched {r['nerve_closest_match']} (dist {r['nerve_closest_distance']:.0f}) -> {fname}")

    print("\ndone.")


if __name__ == "__main__":
    main()
