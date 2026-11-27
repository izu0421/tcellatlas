from pathlib import Path
import sys
import scanpy as sc
import pandas as pd
import numpy as np

import igraph
import leidenalg

import scipy.sparse
import mudata
import muon as mu
from tcrdist.repertoire import TCRrep
from tcrdist.breadth import get_safe_chunk
import scirpy as ir
import anndata as ad
from typing import List
import os 

'''

'''
def _ensure_safe_obs_index_name(adata, preferred_name="obs_id"):
    """Avoid AnnData write failures when obs index names collide with real columns."""
    obs = adata.obs.copy()
    obs.index = obs.index.astype(str)

    index_name = obs.index.name
    if index_name is not None and index_name in obs.columns:
        index_values = pd.Series(obs.index.astype(str), index=obs.index)
        column_values = obs[index_name].astype(str)

        if not index_values.equals(column_values):
            safe_name = preferred_name
            suffix = 1
            while safe_name in obs.columns:
                safe_name = f"{preferred_name}_{suffix}"
                suffix += 1
            obs.index.name = safe_name
            adata.obs = obs

    return adata


def read_airr_folder(folder_path):
    """
    Read a folder of AIRR/TCR CSV files into Scirpy AnnData objects.

    Parameters
    ----------
    folder_path : str or Path
        Path to the folder containing *.csv TCR files.
        Each file should be a per-sample filtered_contig_annotations.csv or similar.
    concatenate : bool, default=False
        If True, concatenates all AnnData objects into one combined object.

    Returns
    -------
    a single concatenated object
    
    """
    folder = Path(folder_path)
    if not folder.exists():
        raise FileNotFoundError(f"❌ Folder doesnt exist: {folder}")

    csv_files = sorted(folder.glob("*.csv"))
    if len(csv_files) == 0:
        raise FileNotFoundError(f"❌ No CSV files found in {folder}")

    adatas = []
    for f in csv_files:
        sample_name = f.stem
        print(f"📥 Reading: {f.name} (sample={sample_name})")

        # Read with scirpy
        adata = ir.io.read_10x_vdj(f)
        adata.obs_names_make_unique()
        adata.obs["sample"] = sample_name
        adatas.append(adata)

    print(f"✅ Loaded {len(adatas)} samples from {folder}")

    # Concatenation
    adata_combined = sc.concat(adatas, join="outer")
    
    adata_combined.obs['sample_bc'] = adata_combined.obs['sample'].astype(str) + "_" + adata_combined.obs.index.values

    adata_combined = _ensure_safe_obs_index_name(adata_combined)

    return adata_combined

def read_tcr_csv(file_path):
    """
    Read an Omniscope-style per-cell TCR CSV (e.g. combined_omniscope_dt_by_cell_cell2tcr.csv)
    into a Scirpy-compatible AnnData object (obsm['airr'] schema, scirpy >= 0.13).

    The CSV must contain at minimum:
        cell_id, individual,
        cdr3_b_aa, v_b_gene, j_b_gene,
        cdr3_a_aa, v_a_gene, j_a_gene

    Optional columns used when present:
        UMI_TRB, UMI_TRA, cdr3b_nt, cdr3a_nt

    Parameters
    ----------
    file_path : str or Path
        Path to the CSV file.

    Returns
    -------
    adata : AnnData
        Scirpy-compatible AnnData (obsm['airr'] populated).
        obs_names are '<individual>_<cell_id>'.
        obs['sample'] mirrors obs['individual'].
        obs['sample_bc'] mirrors obs_names.
        All original CSV columns are also kept in obs.
    """
    import tempfile

    file_path = Path(file_path)
    if not file_path.exists():
        raise FileNotFoundError(f"❌ File not found: {file_path}")

    print(f"📥 Reading: {file_path.name}")
    df = pd.read_csv(file_path)

    # cell2tcr output (2_1_run_cell2tcr.py) stores chains under IR_* names and drops the
    # tcrfish schema columns before saving; rebuild them from the same columns it used.
    aliases = {
        "subject": "individual",
        "cdr3_b_aa": "IR_VDJ_1_junction_aa",
        "v_b_gene": "IR_VDJ_1_v_call",
        "j_b_gene": "IR_VDJ_1_j_call",
        "cdr3_a_aa": "IR_VJ_1_junction_aa",
        "v_a_gene": "IR_VJ_1_v_call",
        "j_a_gene": "IR_VJ_1_j_call",
        "clone_id": "c2t_clone_id",
        "motif": "c2t_motif",
    }
    for new, old in aliases.items():
        if new not in df.columns and old in df.columns:
            df[new] = df[old]

    required = {"cell_id", "individual", "cdr3_b_aa", "v_b_gene", "cdr3_a_aa", "v_a_gene"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"❌ CSV is missing required columns: {missing}")

    # Build unique cell IDs
    df = df.copy()
    df["_obs_name"] = df["individual"].astype(str) + "_" + df["cell_id"].astype(str)

    # Expand each cell into one AIRR row per chain (TRB + TRA)
    airr_rows = []
    for _, row in df.iterrows():
        obs_name = row["_obs_name"]

        if pd.notna(row.get("cdr3_b_aa")):
            airr_rows.append({
                "cell_id":        obs_name,
                "locus":          "TRB",
                "junction_aa":    row["cdr3_b_aa"],
                "junction":       row.get("cdr3b_nt", ""),
                "v_call":         row.get("v_b_gene", ""),
                "j_call":         row.get("j_b_gene", ""),
                "productive":     "T",
                "consensus_count": int(row["UMI_TRB"]) if pd.notna(row.get("UMI_TRB")) else 1,
            })

        if pd.notna(row.get("cdr3_a_aa")):
            airr_rows.append({
                "cell_id":        obs_name,
                "locus":          "TRA",
                "junction_aa":    row["cdr3_a_aa"],
                "junction":       row.get("cdr3a_nt", ""),
                "v_call":         row.get("v_a_gene", ""),
                "j_call":         row.get("j_a_gene", ""),
                "productive":     "T",
                "consensus_count": int(row["UMI_TRA"]) if pd.notna(row.get("UMI_TRA")) else 1,
            })

    airr_df = pd.DataFrame(airr_rows)

    # Write AIRR TSV to temp file and load with scirpy
    with tempfile.NamedTemporaryFile(suffix=".tsv", mode="w", delete=False) as f:
        airr_df.to_csv(f, sep="\t", index=False)
        tmp_path = f.name

    try:
        adata = ir.io.read_airr(tmp_path)
    finally:
        os.unlink(tmp_path)

    # Merge original CSV metadata back into obs
    meta = df.drop(columns=["_obs_name"]).copy()
    meta["sample"]    = meta["individual"]
    meta["sample_bc"] = df["_obs_name"].values
    meta.index        = df["_obs_name"].values

    # align to adata obs order
    shared_idx = adata.obs_names[adata.obs_names.isin(meta.index)]
    adata = adata[shared_idx].copy()
    adata.obs = adata.obs.join(meta, how="left")
    adata = _ensure_safe_obs_index_name(adata)

    print(f"✅ Loaded {len(adata)} cells from {file_path.name}")
    return adata


def scirpy_pp(adata):
    """
    Run standard preprocessing steps for Scirpy TCR data.

    This function:
      1. Indexes chains for Scirpy analysis
      2. Ensures unique var and obs names
      3. Performs basic chain quality control

    Parameters
    ----------
    adata : AnnData
        Scirpy-compatible AnnData object containing TCR or BCR data.

    Returns
    -------
    adata : AnnData
        The processed AnnData object (modified in-place).
    """
    print("🔹 Starting Scirpy preprocessing...")

    # Index TCR/BCR chains
    ir.pp.index_chains(adata)
    print("✅ Indexed chains.")

    # Ensure unique identifiers
    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    print("✅ Ensured unique var/obs names.")

    # Run chain QC
    ir.tl.chain_qc(adata)
    print("✅ Chain QC complete.")

    print("🎯 Scirpy preprocessing finished successfully.")
    return adata

def pp_filter_single_chain(
    adata,
    output_path: str,
    collapse: bool = True
) -> pd.DataFrame:
    """
    Export a Scirpy AnnData object to AIRR format, re-import as DataFrame,
    and collapse to single-paired TCR entries (1 cell per row). --> input adata for fishing method

    Parameters
    ----------
    adata : AnnData
        Scirpy-processed AnnData object containing TCR data.
    output_path : str
        Path to save the AIRR .tsv file.
    collapse : bool, default=True
        Whether to collapse alpha/beta chains into one row per cell. <-- should always be true

    Returns
    -------
    adata with obs formatted
    """

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    print(f"💾 Exporting AIRR table to {output_path}")
    ir.io.write_airr(adata, output_path)

    print("📖 Reading AIRR back into pandas DataFrame...")
    airr = pd.read_csv(output_path, sep="\t")

    if not collapse:
        print(f"✅ Loaded {len(airr)} AIRR entries.")
        return airr

    print("🔹 Filtering for single-paired cells...")
    airr_single_pair = airr[airr["chain_pairing"] == "single pair"].copy()

    assert (
        airr_single_pair["cell_id"].value_counts() == 2
    ).all(), "❌ Not all single-paired cells have exactly 2 chains!"

    print("🔹 Collapsing paired alpha/beta chains...")

    # Sort and split
    df = airr_single_pair.sort_values(["cell_id", "locus"]).reset_index(drop=True)
    alpha = df[df["locus"].str.startswith("TRA")].copy()
    beta = df[df["locus"].str.startswith("TRB")].copy()

    # Deduplicate if needed
    if "umi_count" in df.columns:
        alpha = alpha.sort_values("umi_count", ascending=False).drop_duplicates("cell_id")
        beta = beta.sort_values("umi_count", ascending=False).drop_duplicates("cell_id")
    else:
        alpha = alpha.drop_duplicates("cell_id")
        beta = beta.drop_duplicates("cell_id")

    # Rename columns
    alpha_cols = {
        "v_call": "v_a_gene", "j_call": "j_a_gene",
        "cdr3": "cdr3_a", "cdr3_aa": "cdr3_a_aa",
        "sequence_id": "sequence_id_a"
    }
    beta_cols = {
        "v_call": "v_b_gene", "j_call": "j_b_gene",
        "cdr3": "cdr3_b", "cdr3_aa": "cdr3_b_aa",
        "sequence_id": "sequence_id_b"
    }
    alpha = alpha.rename(columns=alpha_cols)
    beta = beta.rename(columns=beta_cols)

    # Merge on cell_id
    merged = pd.merge(alpha, beta, on="cell_id", how="outer")

    used_cols = set(
        ["cell_id"] +
        list(alpha_cols.values()) +
        list(beta_cols.values()) +
        ["locus", "umi_count"]
    )

    meta_cols = [c for c in df.columns if c not in used_cols]

    cols_to_keep = ["cell_id"] + \
                   [c for c in alpha_cols.values() if c in merged.columns] + \
                   [c for c in beta_cols.values() if c in merged.columns] + \
                   [c for c in meta_cols if c in merged.columns]

    merged = merged[cols_to_keep].drop_duplicates("cell_id")

    print(f"✅ Collapsed from {len(df)} chains → {len(merged)} cells.")
    
    # Add the df back to the adata.obs
    adata_single = adata[adata.obs['chain_pairing'] == "single pair"]
    
    assert (
        set(adata_single.obs.index) == set(merged['cell_id'])
    ), "❌ cell ids and paired TCR ids don't match?!"
    adata_single.obs = adata_single.obs.merge(
        merged,
        left_index=True,
        right_on="cell_id",
        how="left"
    ).set_index(adata_single.obs.index)
    
    adata_single_complete = adata_single[~adata_single.obs["cdr3_b_aa"].isna()]
    adata_single_complete = adata_single_complete[~adata_single_complete.obs["cdr3_b_aa"].isna()]
    adata_single_complete = _ensure_safe_obs_index_name(adata_single_complete)
    
    return adata_single_complete

def run_fish_beta(
    adata,
    ref: pd.DataFrame,
    cpus: int = 10,
    radius: int = 25,
    verbose: bool = True,
    match_col: str = None  #column in ref to map closest match (e.g. "Specificity")
):
    """
    Compute TCRdist distances between a query AnnData object and a reference DataFrame,
    and annotate each cell with the number of hits and its closest match.

    Parameters
    ----------
    adata : AnnData
        Query AnnData object containing TCR chain info in `adata.obs`
        Must have ['cdr3_b_aa', 'v_b_gene', 'dataset'] columns.
    ref : pd.DataFrame
        Reference dataframe with the same columns as above.
    cpus : int, default=10
        Number of CPU threads to use for tcrdist.
    radius : int, default=25
        Distance radius for sparse matrix thresholding.
    verbose : bool, default=True
        Print progress messages.
    match_col : str, optional
        Column name in ref to transfer to adata.obs for the closest match
        (e.g. "Specificity", "epitope", "disease", etc.)

    Returns
    -------
    adata : AnnData
        Annotated query AnnData object with added columns:
            - 'tcrfish_hits' : number of close ref matches (within radius)
            - 'tcrfish_closest_match' : value of match_col for nearest ref
    """

    # --- Prepare dataframes ---
    tcrdist_query = adata.obs.copy()
    tcrdist_ref = ref.copy()
    tcrdist_query["dataset"] = "Query"
    tcrdist_ref["dataset"] = "Reference"

    # --- Detect and fix V-gene names ---
    def fix_v_gene_format(df, col="v_b_gene", label="Query"):
        """Ensure all V genes have IMGT-style allele suffix '*01' if missing."""
        vgenes = df[col].dropna().astype(str)
        if not any(vgenes.str.contains(r"\*")):
            df[col] = df[col].astype(str) + "*01"
            if verbose:
                print(f"🧬 Added '*01' to {label} V genes (none had alleles).")
        elif vgenes.str.contains(r"\*01").any() and not vgenes.str.contains(r"\*").all():
            if verbose:
                print(f"⚠️ Mixed allele annotation in {label} — some have *01, some not.")
        else:
            if verbose:
                print(f"✅ {label} V genes already have allele annotations.")
        return df

    tcrdist_query = fix_v_gene_format(tcrdist_query, "v_b_gene", "Query")
    tcrdist_ref = fix_v_gene_format(tcrdist_ref, "v_b_gene", "Reference")

    if verbose:
        print(f"✅ Query cells: {len(tcrdist_query)}, Reference cells: {len(tcrdist_ref)}")

    # --- Build TCRrep objects ---
    tr_query = TCRrep(
        cell_df=tcrdist_query,
        organism="human",
        chains=["beta"],
        compute_distances=False,
        deduplicate=False,
        infer_index_cols=False,
        index_cols=["dataset"],
        cpus=cpus
    )

    tr_ref = TCRrep(
        cell_df=tcrdist_ref,
        organism="human",
        chains=["beta"],
        compute_distances=False,
        deduplicate=False,
        infer_index_cols=False,
        index_cols=["dataset"],
        cpus=cpus
    )

    # --- Drop rows where tcrdist couldn't resolve V-gene CDR sequences ---
    # tcrdist silently stores None for CDR1/CDR2 of unrecognised V genes; numpy
    # can't sort mixed str/None arrays, causing TypeError in compute_pws_sparse.
    def _drop_none_cdr(clone_df, aligned_df, label):
        # Only the sequence columns tcrdist compares (cdr3/cdr1/cdr2/pmhc); obs also carries
        # metadata columns whose missing values must not drop a cell.
        seq_cols = [c for c in tr_query.metrics_b if c in clone_df.columns]
        if not seq_cols:
            return clone_df, aligned_df, np.ones(len(clone_df), dtype=bool)
        valid = clone_df[seq_cols].notna().all(axis=1).values
        n_bad = int((~valid).sum())
        if n_bad > 0 and verbose:
            print(f"⚠️  {label}: dropping {n_bad}/{len(clone_df)} rows with "
                  f"unresolvable V genes (None CDR sequences)")
        filtered = clone_df[valid].reset_index(drop=True)
        filtered_aligned = (aligned_df.iloc[valid].reset_index(drop=True)
                            if aligned_df is not None else None)
        return filtered, filtered_aligned, valid

    # Keep ref in sync with tr_ref.clone_df so closest-match indices remain correct
    ref = ref.reset_index(drop=True)
    tr_ref.clone_df, ref, _ = _drop_none_cdr(tr_ref.clone_df, ref, "Reference")
    # Query rows are cells: remember which survived so results map back to adata.obs
    tr_query.clone_df, _, query_valid = _drop_none_cdr(tr_query.clone_df, None, "Query")
    query_rows = np.flatnonzero(query_valid)

    # --- Determine chunk size ---
    chunk_size = get_safe_chunk(tr_query.clone_df.shape[0], tr_ref.clone_df.shape[0])
    if verbose:
        print(f"🔹 Using chunk size: {chunk_size}")

    # --- Compute rectangular β-chain distances ---
    if verbose:
        print(f"🔹 Computing sparse β-chain distances (radius={radius})...")
    tr_query.compute_sparse_rect_distances(
        df=tr_query.clone_df,
        df2=tr_ref.clone_df,
        radius=radius,
        chunk_size=chunk_size
    )

    if verbose:
        print(f"✅ Finished computing distances.")
        print(f"   Distance matrix shape: {tr_query.rw_beta.shape}")
        print(f"   Nonzero entries: {tr_query.rw_beta.nnz}")

    # Expand rw_beta back to one row per cell; cells dropped above get an empty row
    n_cells = len(query_valid)
    expand = scipy.sparse.csr_matrix(
        (np.ones(len(query_rows)), (query_rows, np.arange(len(query_rows)))),
        shape=(n_cells, len(query_rows)),
    )
    rw_beta_cells = (expand @ tr_query.rw_beta).tocsr()

    # --- Add 'tcrfish_hits' (number of reference TCRs within radius) ---
    # tcrdist's sparse output stores only pairs within the radius, and stores a
    # distance of 0 (exact match) as -1 so it isn't dropped as a sparse zero.
    # Every stored entry is therefore a hit, and -1 means distance 0.
    if hasattr(tr_query, "rw_beta"):
        rw = tr_query.rw_beta.tocsr()
        rw.eliminate_zeros()
        rw.sort_indices()  # ties resolve to the lowest reference index, as before
        hits_per_cell = np.diff(rw.indptr)
        # Cells dropped above were never searched: 0 hits, flagged in 'tcrfish_searched'
        hits_all = np.zeros(n_cells, dtype=hits_per_cell.dtype)
        hits_all[query_rows] = hits_per_cell
        adata.obs["tcrfish_hits"] = hits_all
        if len(query_rows) < n_cells:
            adata.obs["tcrfish_searched"] = query_valid

        # --- Add 'tcrfish_closest_match' (based on minimum distance) ---
        if verbose:
            print(f"🧩 Added 'tcrfish_hits' column to adata.obs, and there were {np.sum(hits_per_cell)} hits")

        if match_col and match_col in ref.columns:
            ref_labels = ref[match_col].to_numpy()
            closest_vals = np.full(rw.shape[0], np.nan, dtype=object)
            closest_vals_tcrdist_value = np.full(rw.shape[0], np.nan)
            for idx in np.flatnonzero(hits_per_cell):
                lo, hi = rw.indptr[idx], rw.indptr[idx + 1]
                dists = np.where(rw.data[lo:hi] < 0, 0, rw.data[lo:hi])
                j = int(np.argmin(dists))  # first minimum, as before
                closest_vals[idx] = ref_labels[rw.indices[lo + j]]
                closest_vals_tcrdist_value[idx] = dists[j]

            closest_all = np.full(n_cells, np.nan, dtype=object)
            closest_all[query_rows] = closest_vals
            dist_all = np.full(n_cells, np.nan)
            dist_all[query_rows] = closest_vals_tcrdist_value
            adata.obs["tcrfish_closest_match"] = list(closest_all)
            adata.obs["tcrfish_closest_match_distance"] = dist_all
            if verbose:
                print(f"🎯 Added 'tcrfish_closest_match' column using ref[{match_col!r}]")
    
    # Make a cool adata
    if verbose:
        print("🧬 Making a new adata with rw_beta as the adata.X and attaching reference info into adata.var")

    tdata = sc.AnnData(
        X=rw_beta_cells,
        obs=adata.obs.copy(),
        var=ref.copy().reset_index(drop=True)
    )
    tdata.var_names = tdata.var[match_col]
    tdata.var_names_make_unique()
    
    # Make a new column names since the varname is now the match_col
    match_col_renamed = match_col + "_group"
    
    tdata.var.rename(columns={match_col: match_col_renamed}, inplace=True)
    tdata = _ensure_safe_obs_index_name(tdata)
    # var_names came from match_col, so the index is named after it; anndata refuses to
    # write an index whose name matches a column with different values
    tdata.var.index.name = None

    # note - could consider del adata
    if verbose:
        print(f"   adata shape is now {tdata.shape} (cells × reference clones)")
    
    
    return tdata


def run_fish_ab(
    adata,
    ref: pd.DataFrame,
    cpus: int = 10,
    radius: int = 25,
    verbose: bool = True,
    match_col: str = None,
):
    """
    Compute TCRdist distances between query and reference using BOTH alpha and beta chains,
    requiring support from both chains for a retained edge.

    Parameters
    ----------
    adata : AnnData
        Query AnnData with chain columns in adata.obs.
    ref : pd.DataFrame
        Reference dataframe with matching chain columns.
    cpus : int, default=10
        Number of CPU threads for tcrdist.
    radius : int, default=25
        Maximum combined alpha+beta distance retained in sparse matrix.
    verbose : bool, default=True
        Print progress messages.
    match_col : str, optional
        Column in ref transferred as closest match annotation.

    Returns
    -------
    tdata : AnnData
        AnnData with combined alpha+beta sparse distances in X and transferred annotations in obs.
    """

    tcrdist_query = adata.obs.copy()
    tcrdist_ref = ref.copy()
    tcrdist_query["dataset"] = "Query"
    tcrdist_ref["dataset"] = "Reference"

    required_cols = ["cdr3_a_aa", "v_a_gene", "cdr3_b_aa", "v_b_gene"]
    missing_query = [c for c in required_cols if c not in tcrdist_query.columns]
    missing_ref = [c for c in required_cols if c not in tcrdist_ref.columns]
    if missing_query:
        raise ValueError(f"Query adata.obs missing required columns: {missing_query}")
    if missing_ref:
        raise ValueError(f"Reference df missing required columns: {missing_ref}")

    # Keep rows with complete alpha+beta chain definitions.
    query_before = len(tcrdist_query)
    ref_before = len(tcrdist_ref)
    tcrdist_query = tcrdist_query.dropna(subset=required_cols).copy()
    tcrdist_ref = tcrdist_ref.dropna(subset=required_cols).copy()
    if verbose and query_before != len(tcrdist_query):
        print(f"⚠️ Dropped {query_before - len(tcrdist_query)} query rows missing alpha/beta chain fields")
    if verbose and ref_before != len(tcrdist_ref):
        print(f"⚠️ Dropped {ref_before - len(tcrdist_ref)} reference rows missing alpha/beta chain fields")

    def fix_v_gene_format(df, col, label):
        vgenes = df[col].dropna().astype(str)
        if not any(vgenes.str.contains(r"\*")):
            df[col] = df[col].astype(str) + "*01"
            if verbose:
                print(f"🧬 Added '*01' to {label} {col} genes (none had alleles).")
        elif vgenes.str.contains(r"\*01").any() and not vgenes.str.contains(r"\*").all():
            if verbose:
                print(f"⚠️ Mixed allele annotation in {label} {col}.")
        else:
            if verbose:
                print(f"✅ {label} {col} genes already have allele annotations.")
        return df

    for col in ["v_a_gene", "v_b_gene"]:
        tcrdist_query = fix_v_gene_format(tcrdist_query, col, "Query")
        tcrdist_ref = fix_v_gene_format(tcrdist_ref, col, "Reference")

    if verbose:
        print(f"✅ Query cells (alpha+beta complete): {len(tcrdist_query)}, Reference cells: {len(tcrdist_ref)}")

    tr_query = TCRrep(
        cell_df=tcrdist_query,
        organism="human",
        chains=["alpha", "beta"],
        compute_distances=False,
        deduplicate=False,
        infer_index_cols=False,
        index_cols=["dataset"],
        cpus=cpus,
    )

    tr_ref = TCRrep(
        cell_df=tcrdist_ref,
        organism="human",
        chains=["alpha", "beta"],
        compute_distances=False,
        deduplicate=False,
        infer_index_cols=False,
        index_cols=["dataset"],
        cpus=cpus,
    )

    chunk_size = get_safe_chunk(tr_query.clone_df.shape[0], tr_ref.clone_df.shape[0])
    if verbose:
        print(f"🔹 Using chunk size: {chunk_size}")
        print(f"🔹 Computing sparse alpha+beta distances (radius={radius})...")

    tr_query.compute_sparse_rect_distances(
        df=tr_query.clone_df,
        df2=tr_ref.clone_df,
        radius=radius,
        chunk_size=chunk_size,
    )

    if not hasattr(tr_query, "rw_alpha") or not hasattr(tr_query, "rw_beta"):
        raise RuntimeError("Expected rw_alpha and rw_beta after sparse alpha+beta distance computation.")

    rw_alpha = tr_query.rw_alpha.tocsr().copy()
    rw_beta = tr_query.rw_beta.tocsr().copy()
    rw_alpha.eliminate_zeros()
    rw_beta.eliminate_zeros()

    # Stored entries are pairs within the radius; tcrdist stores distance 0 as -1.
    # Shift each chain to (distance + 1) so exact matches survive sparse arithmetic,
    # keep pairs present in BOTH chains, and sum: value = d_alpha + d_beta + 2.
    def _shifted(m):
        m = m.copy()
        m.data = np.where(m.data < 0, 0, m.data) + 1
        return m

    a1, b1 = _shifted(rw_alpha), _shifted(rw_beta)
    both_mask = (a1 > 0).multiply(b1 > 0)
    rw_ab = (a1 + b1).multiply(both_mask).tocsr()
    rw_ab.data = rw_ab.data - 2  # true alpha+beta distance
    rw_ab.data[rw_ab.data > radius] = -2  # mark out-of-radius pairs for removal
    keep = rw_ab.data != -2
    rw_ab.data = np.where(rw_ab.data == 0, -1, rw_ab.data)  # back to tcrdist's 0 -> -1 convention
    rw_ab.data[~keep] = 0
    rw_ab.eliminate_zeros()
    rw_ab.sort_indices()

    if verbose:
        print("✅ Finished computing distances.")
        print(f"   Combined matrix shape: {rw_ab.shape}")
        print(f"   Nonzero entries (both-chain supported): {rw_ab.nnz}")

    hits_per_cell = np.diff(rw_ab.indptr)  # every stored entry is a hit (incl. -1 = exact)
    closest_vals = [np.nan] * rw_ab.shape[0]
    closest_vals_tcrdist_value = [np.nan] * rw_ab.shape[0]

    if match_col and match_col in ref.columns:
        ref_reset = ref.reset_index(drop=True)
        for idx in range(rw_ab.shape[0]):
            row = rw_ab.getrow(idx)
            if row.nnz == 0:
                continue
            dists = np.where(row.data < 0, 0, row.data)
            local_min = int(np.argmin(dists))
            ref_idx = int(row.indices[local_min])
            closest_vals[idx] = ref_reset.iloc[ref_idx][match_col]
            closest_vals_tcrdist_value[idx] = float(dists[local_min])

    # Map clone-level query rows back to original adata row order.
    hits_map = pd.Series(hits_per_cell, index=tr_query.clone_df.index)
    adata.obs["tcrfish_hits_ab"] = adata.obs.index.map(hits_map).fillna(0).astype(np.int32)

    if match_col and match_col in ref.columns:
        closest_map = pd.Series(closest_vals, index=tr_query.clone_df.index)
        closest_dist_map = pd.Series(closest_vals_tcrdist_value, index=tr_query.clone_df.index)
        adata.obs["tcrfish_closest_match_ab"] = adata.obs.index.map(closest_map)
        adata.obs["tcrfish_closest_match_distance_ab"] = adata.obs.index.map(closest_dist_map)
        if verbose:
            print(f"🎯 Added closest-match annotations from ref[{match_col!r}] using both chains")

    if verbose:
        print("🧬 Making a new adata with alpha+beta sparse distances as adata.X")

    tdata = sc.AnnData(
        X=rw_ab,
        obs=tr_query.clone_df.copy(),
        var=ref.reset_index(drop=True).copy(),
    )

    if match_col and match_col in tdata.var.columns:
        tdata.var_names = tdata.var[match_col].astype(str)
    else:
        tdata.var_names = tdata.var.index.astype(str)
    tdata.var_names_make_unique()

    if match_col and match_col in tdata.var.columns:
        tdata.var.rename(columns={match_col: f"{match_col}_group"}, inplace=True)

    tdata = _ensure_safe_obs_index_name(tdata)

    if verbose:
        print(f"   adata shape is now {tdata.shape} (query clones × reference clones)")

    return tdata

def tdata2mdata(tdata, rna, verbose=True):
    """
    Create a MuData object with RNA expression + TCR-distance modality,
    and propagate TCR annotations (e.g., tcrfish_closest_match) to RNA obs.

    Parameters
    ----------
    tdata : AnnData
        Contains TCRdist matrix in X and annotations in .obs.
    rna : AnnData
        RNA expression AnnData.
    verbose : bool

    Returns
    -------
    mdata : MuData
        With mdata["rna"] and mdata["tcr"],
        and mdata["rna"].obs containing tcrfish_closest_match.
    """

    # --- Validate types ---
    if not isinstance(tdata, ad.AnnData):
        raise TypeError("tdata must be an AnnData object.")
    if not isinstance(rna, ad.AnnData):
        raise TypeError("rna must be an AnnData object.")
    
    # --- Ensure cell overlap ---
    shared = tdata.obs_names.intersection(rna.obs_names)
    if len(shared) == 0:
        raise ValueError("❌ No overlapping cell IDs between tdata and rna.")

    if verbose:
        print(f"🔗 Found {len(shared)} shared cells. Aligning...")

    # --- Subset + reorder ---
    tdata = tdata[shared].copy()
    rna = rna[shared].copy()

    # --- Transfer TCR annotations to RNA obs ---
    for col in tdata.obs.columns:
        if verbose:
            print(f"🧬 Copying annotation '{col}' → rna.obs")
        rna.obs[col] = tdata.obs[col].copy()

    # --- Construct MuData ---
    mdata = mu.MuData({"rna": rna, "tcr": tdata})

    if verbose:
        print("✅ Created MuData:")
        print("   • RNA: ", mdata['rna'].shape)
        print("   • TCR: ", mdata['tcr'].shape)

    return mdata

# Get HLA

def common_hlas(
    donors: List[str],
    genotype_tsv: str,
    n_top: int = 2,
) -> pd.DataFrame:
    """
    Identify the most frequent HLA alleles among a set of donors.

    Parameters
    ----------
    donors : list of str
        Donor/subject IDs to include.
    genotype_tsv : str
        Path to genotype.tsv produced by arcasHLA.
    n_top : int, default=2
        Number of most frequent alleles to return per HLA locus.

    Returns
    -------
    pd.DataFrame
        Columns:
            locus, allele, count
        Sorted by locus and descending frequency.
    """

    # Load genotype table
    df = pd.read_csv(genotype_tsv, sep="\t")

    # Filter donors
    df = df[df['subject'].isin(donors)]
    if df.empty:
        raise ValueError("❌ No matching donors found in genotype.tsv")

    # All HLA columns (every column except 'subject')
    hla_cols = [c for c in df.columns if c != "subject"]

    # Melt long format: subject, locus, allele
    long = df.melt(id_vars="subject", value_vars=hla_cols,
                   var_name="locus", value_name="allele")

    # Drop NA and blanks
    long = long.dropna(subset=["allele"])
    long = long[long["allele"].astype(str).str.strip() != ""]

    # Count allele occurrences per locus
    counts = (
        long.groupby(["locus", "allele"])
            .size()
            .reset_index(name="count")
    )

    # Pick top N per locus
    top = (
        counts.sort_values(["locus", "count"], ascending=[True, False])
              .groupby("locus")
              .head(n_top)
              .reset_index(drop=True)
    )

    return top

def cell2tcr(
    df: pd.DataFrame,
    sparse: bool = True, #dont change
    threshold: int = 35,
    chunk_size: int = None, #dont change --> computed below
    return_distances: bool = False,
    add_suffix: bool = False, #dont change --> done with fish already
    cpu: int = 11,
    verbose: bool = True,
    return_graph: bool = False,
    return_adjacency: bool = False,
    return_adata: bool = False,
    umap_n_neighbors: int = 15,
    umap_min_dist: float = 0.3,
    umap_random_state: int = 1,
):
    """
    Compute TCRdist (α+β) graph and Leiden clusters ("motifs").
    
    Parameters
    ----------
    df : pd.DataFrame
        Must contain:
        ['subject','cdr3_b_aa','v_b_gene','j_b_gene','cdr3_a_aa','v_a_gene','j_a_gene']
    sparse : bool
        Use sparse rectangular TCRdist if >~1000 clones.
    threshold : int
        TCRdist threshold to connect edges.
    chunk_size : int or None
        If None → automatically computed using get_safe_chunk()
    return_distances : bool
        If True, return TCRrep object instead of modifying df.
    add_suffix : bool
        Append "*01" to V/J gene names if no allele present.
    cpu : int
        Number of CPU threads for TCRdist.
    verbose : bool
        Print progress messages.
    return_graph : bool
        If True, include the igraph graph in the return payload.
    return_adjacency : bool
        If True, include the sparse adjacency matrix in the return payload.
    return_adata : bool
        If True, include a clone-level AnnData with adjacency and UMAP.
    umap_n_neighbors : int
        Stored in the AnnData neighbor metadata for downstream UMAP/knn use.
    umap_min_dist : float
        Min distance used when computing the optional UMAP embedding.
    umap_random_state : int
        Random seed used for the optional UMAP embedding.
    """

    required = [
        'sample','cdr3_b_aa','v_b_gene','j_b_gene',
        'cdr3_a_aa','v_a_gene','j_a_gene'
    ]
    missing_cols = [c for c in required if c not in df.columns]
    if missing_cols:
        raise ValueError(f"Input df missing required columns: {missing_cols}")
    
    # --- Assign clone_id ---
    df["c2t_clone_id"] = df.groupby(
        ["sample","cdr3_b_aa","v_b_gene","j_b_gene",
         "cdr3_a_aa","v_a_gene","j_a_gene"],
        sort=False
    ).ngroup()

    if verbose:
        print(f"🔹 {df['c2t_clone_id'].nunique()} unique TCR clones")
        
    # --- Filter + sanitize rows before TCRdist ---
    clean_df = df.copy()

    # Convert common string sentinels to NA so dropna can catch them.
    clean_df = clean_df.replace({
        "": np.nan,
        "NA": np.nan,
        "N/A": np.nan,
        "None": np.nan,
        "none": np.nan,
        "nan": np.nan,
    })

    # TCRdist expects a single V/J call per chain. Keep the first call if multi-call.
    gene_cols = ["v_b_gene", "j_b_gene", "v_a_gene", "j_a_gene"]
    for col in gene_cols:
        clean_df[col] = (
            clean_df[col]
            .astype("string")
            .str.strip()
            .str.split("|")
            .str[0]
            .str.strip()
        )

    # Normalize CDR3 AA fields as strings and trim whitespace.
    for col in ["cdr3_b_aa", "cdr3_a_aa"]:
        clean_df[col] = clean_df[col].astype("string").str.strip()

    before_drop = len(clean_df)
    clean_df = clean_df.dropna(subset=required).copy()
    if verbose and before_drop != len(clean_df):
        print(f"⚠️ Dropped {before_drop - len(clean_df)} rows with missing/invalid TCR fields before TCRdist")

    # --- Fix allele formatting ---
    def fix_genes(col):
        genes = clean_df[col].astype("string")
        if add_suffix:
            needs_suffix = genes.notna() & ~genes.str.contains(r"\*", na=False)
            clean_df.loc[needs_suffix, col] = genes[needs_suffix] + "*01"
            if verbose and needs_suffix.any():
                print(f"🧬 Appended *01 to {needs_suffix.sum()} rows in {col}")

    for c in gene_cols:
        fix_genes(c)

    # If any NA slipped through as pandas string NA, hard-drop them now.
    clean_df = clean_df.dropna(subset=required).copy()

    # Run TCRdist on unique clone definitions only; duplicates are remapped later.
    clone_key_cols = [
        "c2t_clone_id",
        "sample",
        "cdr3_b_aa",
        "v_b_gene",
        "j_b_gene",
        "cdr3_a_aa",
        "v_a_gene",
        "j_a_gene",
    ]
    clone_df_input = (
        clean_df[clone_key_cols]
        .drop_duplicates(subset=["c2t_clone_id"], keep="first")
        .copy()
    )
    clone_sizes = clean_df.groupby("c2t_clone_id", sort=False).size().astype(np.int32)
    clone_df_input["count"] = (
        clone_df_input["c2t_clone_id"].map(clone_sizes).fillna(1).astype(np.int32)
    )
    if verbose:
        print(
            "🔹 Running TCRdist on "
            f"{clone_df_input.shape[0]} unique clones "
            f"(from {clean_df.shape[0]} input rows)"
        )

    # === Build TCRrep object ===
    tr = TCRrep(
        cell_df = clone_df_input.copy(),
        organism = "human",
        chains = ["alpha", "beta"],
        deduplicate = False,
        infer_index_cols = False,
        compute_distances = False,
        index_cols = ["c2t_clone_id"],
        cpus = cpu,
    )

    # Some unrecognized V/J calls can propagate to missing inferred CDR fields.
    # pwseqdist expects homogeneous string arrays, so remove clones with missing
    # values in any sequence columns used by tcrdist metrics.
    metric_cols = []
    for metric_dict in (getattr(tr, "metrics_a", {}), getattr(tr, "metrics_b", {})):
        for col in metric_dict.keys():
            if col in tr.clone_df.columns:
                metric_cols.append(col)
    metric_cols = list(dict.fromkeys(metric_cols))

    if metric_cols:
        clone_df = tr.clone_df.copy()
        clone_df = clone_df.replace({
            "": np.nan,
            "NA": np.nan,
            "N/A": np.nan,
            "None": np.nan,
            "none": np.nan,
            "nan": np.nan,
        })

        for col in metric_cols:
            clone_df[col] = clone_df[col].astype("string").str.strip()

        valid_mask = clone_df[metric_cols].notna().all(axis=1)
        dropped = int((~valid_mask).sum())
        if dropped > 0 and verbose:
            print(f"⚠️ Dropped {dropped} clones with unresolved sequence fields before TCRdist")

        tr.clone_df = clone_df.loc[valid_mask].copy()

        if tr.clone_df.empty:
            raise ValueError(
                "No valid clones remain after sequence sanitization. "
                "Check V/J gene formatting and missing CDR fields."
            )

    # === Choose chunk size ===
    if sparse:
        if chunk_size is None:
            chunk_size = get_safe_chunk(
                tr.clone_df.shape[0], 
                tr.clone_df.shape[0]
            )
            if verbose:
                print(f"🔹 Using safe chunk size: {chunk_size}")

        if verbose:
            print(f"🔹 Computing sparse TCRdist (threshold={threshold})")

        tr.compute_sparse_rect_distances(
            radius = threshold,
            chunk_size = chunk_size,
            df = tr.clone_df,
            df2 = tr.clone_df
        )

        # Extract sparse α and β matrices
        a = tr.rw_alpha.copy(); a.setdiag(0)
        b = tr.rw_beta.copy();  b.setdiag(0)

        # Create boolean masks for nonzero
        a_mask = (a != 0).astype(int)
        b_mask = (b != 0).astype(int)

        # Only keep edges where both α and β matched
        ab_mask = a_mask + b_mask
        c = a + b
        c.data[ab_mask.data != 2] = 0

        # Apply distance threshold
        c[c > threshold] = 0
        c.eliminate_zeros()

        # Keep weighted distances for UMAP (smaller = closer) before binarizing.
        distances_graph = c.copy().astype(np.float32).tocsr()

        # Binarize
        c[c != 0] = 1
        adjacency = c.tocsr()
        graph = igraph.Graph.Adjacency(adjacency)

    else:
        if verbose:
            print("⚠️ Using *dense* TCRdist — expect heavy RAM use")

        tr.compute_distances()
        full = tr.pw_alpha + tr.pw_beta
        full = np.asarray(full, dtype=np.float32)
        np.fill_diagonal(full, 0)
        within = (full > 0) & (full < threshold)
        distances_graph = scipy.sparse.csr_matrix(np.where(within, full, 0.0))
        adjacency = scipy.sparse.csr_matrix(within.astype(np.int8))
        graph = igraph.Graph.Adjacency(adjacency)

    # === Leiden clustering ===
    if verbose:
        print("🔹 Running Leiden clustering...")
    partition = leidenalg.find_partition(
        graph,
        leidenalg.RBConfigurationVertexPartition,
        resolution_parameter=1,
        seed=1,
    )

    tr.clone_df["c2t_motif"] = partition.membership

    if return_distances:
        return tr

    # Map back to original df
    motif_map = tr.clone_df.set_index("c2t_clone_id")["c2t_motif"].to_dict()
    df["c2t_motif"] = df["c2t_clone_id"].map(motif_map)

    artifact_adata = None
    if return_adjacency or return_graph or return_adata:
        clone_obs = tr.clone_df.copy()
        clone_obs["c2t_clone_id"] = clone_obs["c2t_clone_id"].astype(str)
        clone_obs = clone_obs.set_index("c2t_clone_id", drop=False)

        artifact_adata = ad.AnnData(
            X=scipy.sparse.csr_matrix((clone_obs.shape[0], 1), dtype=np.float32),
            obs=clone_obs,
        )
        connectivities = adjacency.tocsr().astype(np.float32)
        artifact_adata.obsp["connectivities"] = connectivities
        # Keep adjacency as a backwards-compatible alias used by downstream code.
        artifact_adata.obsp["adjacency"] = connectivities
        artifact_adata.obsp["distances"] = distances_graph.tocsr()
        artifact_adata.uns["neighbors"] = {
            "connectivities_key": "connectivities",
            "distances_key": "distances",
            "params": {
                "n_neighbors": umap_n_neighbors,
                "method": "umap",
                "metric": "precomputed",
            },
        }

        if return_adata:
            if artifact_adata.n_obs >= 2:
                try:
                    sc.tl.umap(
                        artifact_adata,
                        neighbors_key="neighbors",
                        min_dist=umap_min_dist,
                        random_state=umap_random_state,
                    )
                except Exception as exc:
                    if verbose:
                        print(f"⚠️ UMAP spectral init failed ({exc}); retrying with random init")
                    try:
                        sc.tl.umap(
                            artifact_adata,
                            neighbors_key="neighbors",
                            min_dist=umap_min_dist,
                            random_state=umap_random_state,
                            init_pos="random",
                        )
                    except Exception as exc2:
                        if verbose:
                            print(f"⚠️ UMAP retry failed, leaving graph-only AnnData: {exc2}")
            else:
                artifact_adata.obsm["X_umap"] = np.zeros((artifact_adata.n_obs, 2))

#     # Merge back into original df without losing rows
#     merged_df = df.merge(
#         clean_df[["c2t_clone_id","c2t_motif"]],
#         how="left",
#         left_on="c2t_clone_id",
#         right_on="c2t_clone_id"
#     )

    if return_distances:
        return tr

    if return_graph or return_adjacency or return_adata:
        result = {"df": df}
        if return_graph:
            result["graph"] = graph
        if return_adjacency:
            result["adjacency"] = adjacency
        if return_adata:
            result["adata"] = artifact_adata
        return result

    return df



# def cell2tcr(df, sparse=True, threshold=35, chunk_size=3000, return_distances=False, add_suffix=True, cpu = 11):
#     '''
#     Compute and cluster the TCR distance matrix.
    
#     df : pd.DataFrame. Needs to have fields 'subject', 'cdr3_b_aa', 'v_b_gene', 'j_b_gene', 'cdr3_a_aa', 'v_a_gene', 'j_a_gene'.
#     sparse : bool. Select sparse=True implementation if more than ~1000 TCR clones are given.
#     threshold : int. Threshold used to connect TCR distance matrix.
#     chunk_size : int. Number of rows loaded into memory for sparse implementation.
#     return_distances: bool. Whether to return the tcrdist object that also holds the distances, or modify the initial dataframe with the new column 'motif' in-place.
#     add_suffix: bool. Whether to add generic *01 suffix to gene names. 
#     '''

#     # compute unique clone_id
#     df.loc[:,'clone_id'] = df.groupby(['subject','cdr3_b_aa', 'v_b_gene', 'j_b_gene', 'cdr3_a_aa', 'v_a_gene', 'j_a_gene'], sort=False).ngroup()
    
#     r = threshold # distance threshold
    
#     if sparse:
#         tr = TCRrep(
# #             cell_df = df.drop_duplicates(subset = 'clone_id'),
#             cell_df = df.dropna(subset=['subject','cdr3_b_aa', 'v_b_gene', 'j_b_gene', 'cdr3_a_aa', 'v_a_gene', 'j_a_gene']).copy(),
#             organism = 'human', 
#             chains = ['alpha', 'beta'], 
#             compute_distances = False, # sparse
#             deduplicate = False,
#             infer_index_cols = False,
#             index_cols = ['clone_id'],
#             cpus=11)


#         # modify chunk_size depending on RAM
#         tr.compute_sparse_rect_distances(radius = r, chunk_size = chunk_size)

#         # get chains and set diagonal to 0
#         a = tr.rw_alpha.copy()
#         b = tr.rw_beta.copy()
#         a.setdiag(0)
#         b.setdiag(0)

#         # get indices of summed chains which lie within threshold*2
#         # (these will equal 2 in c_inds)
#         a_inds = a.copy()
#         a_inds[a_inds!=0] = 1
#         b_inds = b.copy()
#         b_inds[b_inds!=0] = 1
#         c_inds = a_inds+b_inds

#         # sum chains
#         c = a+b
#         # subset to allowed indices
#         c.data[c_inds.data != 2] = 0
#         # apply threshold
#         c[c>r] = 0
#         c.eliminate_zeros()
#         # binarize
#         c[c!=0] = 1
#         # create graph
#         g = igraph.Graph.Adjacency(c)
        
#     else:
#         tr = TCRrep(
#             cell_df = df.drop_duplicates(subset = 'clone_id'),
#             organism = 'human', 
#             chains = ['alpha', 'beta'], 
#             compute_distances = True, # dense
#             deduplicate = False,
#             infer_index_cols = False,
#             index_cols = ['clone_id'],
#             cpus=24)
#         g = igraph.Graph.Adjacency((tr.pw_alpha+tr.pw_beta) < r)
    
#     # Leiden clustering
#     partition = leidenalg.find_partition(g, leidenalg.RBConfigurationVertexPartition, resolution_parameter=1, seed=1)
#     tr.clone_df['motif'] = pd.DataFrame(partition.membership).values
    
#     if return_distances:
#         return tr
#     else:
#         # assign motif to each original cell
#         df['motif'] = df.clone_id.map(tr.clone_df[['clone_id','motif']].set_index('clone_id').motif.to_dict())
