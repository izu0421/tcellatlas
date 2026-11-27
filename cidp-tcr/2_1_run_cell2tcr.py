"""
Explore omniscope data:
1. run cell2tcr and check treatment stages
2. run TCRfish
3. analyse CIDP vs atlas <-- anything enriched in CIDP?
"""

from pathlib import Path

import pandas as pd
import scipy.sparse as sp

import tcrfish as fish


OUTDIR = Path("dt_out")
OUTDIR.mkdir(exist_ok=True)


# Read data
dt = pd.read_csv(OUTDIR / "combined_omniscope_dt_by_cell.csv")

# Clean up gene calls by keeping only the first call when multiple options are pipe-separated
# e.g. TRBV7-6*01|TRBV7-6*02 -> TRBV7-6*01
for i, j in zip(
    [
        "individual",
        "IR_VDJ_1_junction_aa",
        "IR_VDJ_1_v_call",
        "IR_VDJ_1_j_call",
        "IR_VJ_1_junction_aa",
        "IR_VJ_1_v_call",
        "IR_VJ_1_j_call",
    ],
    ["id", "cdr3b", "TRBV", "TRBJ", "cdr3a", "TRAV", "TRAJ"],
):
    dt.loc[:, i] = dt.loc[:, j].astype("string").str.split("|").str[0]

# Fix specific allele mismatches
dt.loc[:, "IR_VDJ_1_v_call"] = dt.loc[:, "IR_VDJ_1_v_call"].astype("string").str.replace("TRBV21-1*02", "TRBV21-1*01", regex=False)
dt.loc[:, "IR_VDJ_1_v_call"] = dt.loc[:, "IR_VDJ_1_v_call"].astype("string").str.replace("TRBV30*03", "TRBV30*02", regex=False)
dt.loc[:, "IR_VJ_1_v_call"] = dt.loc[:, "IR_VJ_1_v_call"].astype("string").str.replace("TRAV29/DV5*04", "TRAV29/DV5*02", regex=False)
dt.loc[:, "IR_VJ_1_v_call"] = dt.loc[:, "IR_VJ_1_v_call"].astype("string").str.replace("TRAV36/DV7*05", "TRAV36/DV7*04", regex=False)
dt.loc[:, "IR_VJ_1_v_call"] = dt.loc[:, "IR_VJ_1_v_call"].astype("string").str.replace("TRAV30*05", "TRAV30*04", regex=False)
dt.loc[:, "IR_VJ_1_v_call"] = dt.loc[:, "IR_VJ_1_v_call"].astype("string").str.replace("TRAV1-2*03", "TRAV1-2*02", regex=False)
dt.loc[:, "IR_VJ_1_j_call"] = dt.loc[:, "IR_VJ_1_j_call"].astype("string").str.replace("TRAJ16*02", "TRAJ16*01", regex=False)
dt.loc[:, "IR_VJ_1_j_call"] = dt.loc[:, "IR_VJ_1_j_call"].astype("string").str.replace("TRAJ24*03", "TRAJ24*02", regex=False)

# Create the tcrfish input schema from the cleaned table
work = dt.copy()
for i, j in zip(
        ['sample', 'cdr3_b_aa', 'v_b_gene', 'j_b_gene', 'cdr3_a_aa', 'v_a_gene', 'j_a_gene'],
        ['individual','IR_VDJ_1_junction_aa','IR_VDJ_1_v_call','IR_VDJ_1_j_call','IR_VJ_1_junction_aa','IR_VJ_1_v_call','IR_VJ_1_j_call']):
        work.loc[:,i] = work.loc[:,j]

# Run motifs and also return graph artifacts for downstream KNN/UMAP work
result = fish.cell2tcr(
    work,
    add_suffix=False,
    return_graph=True,
    return_adjacency=True,
    return_adata=True,
    verbose=True,
)

out_df = result["df"].copy()

# Save a clean table plus adjacency / graph / UMAP artifacts
helper_cols = [
    "sample",
    "cdr3_b_aa",
    "v_b_gene",
    "j_b_gene",
    "cdr3_a_aa",
    "v_a_gene",
    "j_a_gene",
]
save_df = out_df.drop(columns=helper_cols, errors="ignore")
save_df.to_csv(OUTDIR / "combined_omniscope_dt_by_cell_cell2tcr.csv", index=False)

sp.save_npz(OUTDIR / "combined_omniscope_dt_by_cell_cell2tcr_adjacency.npz", result["adjacency"])
for col in result["adata"].obs.columns:
    if hasattr(result["adata"].obs[col], "dtype") and isinstance(result["adata"].obs[col].dtype, pd.StringDtype):
        result["adata"].obs[col] = result["adata"].obs[col].astype(object)
result["adata"].write_h5ad(OUTDIR / "combined_omniscope_dt_by_cell_cell2tcr_motifs.h5ad")

graph_edges = pd.DataFrame(result["graph"].get_edgelist(), columns=["source", "target"])
clone_ids = result["adata"].obs_names.to_list()
graph_edges["source_clone_id"] = graph_edges["source"].map(lambda i: clone_ids[i])
graph_edges["target_clone_id"] = graph_edges["target"].map(lambda i: clone_ids[i])
graph_edges.to_csv(OUTDIR / "combined_omniscope_dt_by_cell_cell2tcr_graph_edges.csv", index=False)

print("Done! Saved motif table, adjacency matrix, graph edge list, and UMAP-ready AnnData.")

