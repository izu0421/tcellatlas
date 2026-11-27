#!/usr/bin/env python3
import argparse
import pandas as pd
import igraph
import leidenalg
import pickle
from tcrdist.repertoire import TCRrep

'''
example: 
python run_tcr_motifs.py \
  --input_csv dt_out/pbmc/tcrdist_input.csv \
  --output_csv dt_out/pbmc/tcrdist_motifs_raw_output.csv \
  --output_pkl dt_out/pbmc/tcrdist_motifs_raw_output.pkl \
  --radius 25 \
  --chunk_size 100000 \
  --cpus 20
'''

def compute_tcr_motifs(
    df: pd.DataFrame,
    radius: int = 25,
    chunk_size: int = 3000,
    resolution: float = 1.0,
    cpus: int = 10
) -> TCRrep:
    """
    Compute TCR β-chain motif clusters using tcrdist3 and Leiden clustering,
    and identify 'fished motifs' (motifs shared between datasets).
    """
    required_cols = ["cdr3_b_aa", "v_b_gene", "dataset"]
    missing = [c for c in required_cols if c not in df.columns]
    if missing:
        raise ValueError(f"❌ Missing required columns: {missing}")

    # --- Initialize TCRrep (beta only) ---
    tr = TCRrep(
        cell_df=df,
        organism='human',
        chains=['beta'],
        compute_distances=False,
        deduplicate=False,
        infer_index_cols=False,
        index_cols=['dataset'],
        cpus=cpus
    )

    print(f"🔹 Computing sparse β-chain distances (radius={radius}, chunk_size={chunk_size})...")
    tr.compute_sparse_rect_distances(radius=radius, chunk_size=chunk_size)

    # --- Extract β distance matrix ---
    b = tr.rw_beta.copy()
    b.setdiag(0)
    b[b > radius] = 0
    b.eliminate_zeros()
    b[b != 0] = 1

    # --- Convert to igraph ---
    g = igraph.Graph.Adjacency(b)
    print("✅ Graph constructed:", g.summary())

    # --- Leiden clustering ---
    print(f"🔹 Running Leiden clustering (resolution={resolution})...")
    partition = leidenalg.find_partition(
        g,
        leidenalg.RBConfigurationVertexPartition,
        resolution_parameter=resolution,
        seed=1
    )

    tr.clone_df["motif"] = partition.membership
    tr.clone_df["dataset"] = df["dataset"].values

    # --- Identify "fished motifs" ---
    motif_datasets = (
        tr.clone_df.groupby("motif")["dataset"]
        .nunique()
        .reset_index(name="n_datasets")
    )
    motif_datasets["fished_motif"] = motif_datasets["n_datasets"] > 1

    tr.clone_df = tr.clone_df.merge(
        motif_datasets[["motif", "fished_motif"]],
        on="motif",
        how="left"
    )

    total_motifs = tr.clone_df["motif"].nunique()
    fished_count = tr.clone_df["fished_motif"].sum()
    print(f"✅ Assigned {total_motifs} motifs, with {fished_count} fished motifs shared between datasets.")

    return tr


def main():
    parser = argparse.ArgumentParser(
        description="Compute TCR β-chain motif clusters and identify shared (fished) motifs."
    )
    parser.add_argument("--input_csv", required=True, help="Path to input CSV file")
    parser.add_argument("--output_csv", required=True, help="Path to save output CSV with motifs")
    parser.add_argument("--output_pkl", required=True, help="Path to save pickled TCRrep object")
    parser.add_argument("--radius", type=int, default=25, help="TCRdist radius threshold")
    parser.add_argument("--chunk_size", type=int, default=3000, help="Chunk size for sparse computation")
    parser.add_argument("--resolution", type=float, default=1.0, help="Resolution parameter for Leiden clustering")
    parser.add_argument("--cpus", type=int, default=10, help="Number of CPUs to use")
    args = parser.parse_args()

    # --- Load input ---
    print(f"📂 Reading input: {args.input_csv}")
    df = pd.read_csv(args.input_csv)
    print(f"✅ Loaded {len(df):,} rows")

    # --- Run TCR motif computation ---
    tr = compute_tcr_motifs(
        df,
        radius=args.radius,
        chunk_size=args.chunk_size,
        resolution=args.resolution,
        cpus=args.cpus
    )

    # --- Save results ---
    print(f"💾 Saving clone_df → {args.output_csv}")
    tr.clone_df.to_csv(args.output_csv, index=False)

    print(f"💾 Saving full TCRrep object → {args.output_pkl}")
    with open(args.output_pkl, "wb") as f:
        pickle.dump(tr, f)

    print("🎯 Done!")


if __name__ == "__main__":
    main()