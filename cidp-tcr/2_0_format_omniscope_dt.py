from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def load_table(path: Path) -> pd.DataFrame:
    suffix = path.suffix.lower()

    if suffix == ".csv":
        return pd.read_csv(path)
    if suffix in {".tsv", ".txt"}:
        return pd.read_csv(path, sep="\t")
    if suffix == ".parquet":
        return pd.read_parquet(path)
    if suffix in {".feather", ".ftr"}:
        return pd.read_feather(path)

    try:
        return pd.read_csv(path)
    except Exception:
        return pd.read_csv(path, sep="\t")


def collapse_by_umi(df: pd.DataFrame, value_col: str, umi_col: str = "umi_count"):
    if value_col not in df.columns:
        return pd.NA

    values = df[[value_col, umi_col]].dropna(subset=[value_col]).copy()
    if values.empty:
        return pd.NA

    values[value_col] = values[value_col].astype(str)
    ranked = (
        values.groupby(value_col, dropna=False)[umi_col]
        .sum()
        .sort_values(ascending=False)
    )
    return "|".join(ranked.index.tolist())


def summarize_locus(cell_df: pd.DataFrame, locus: str) -> pd.Series:
    locus_df = cell_df[cell_df["locus"].eq(locus)].copy()

    if locus_df.empty:
        return pd.Series(
            {
                "cdr3": pd.NA,
                "cdr3_nt": pd.NA,
                "V": pd.NA,
                "D": pd.NA,
                "J": pd.NA,
                "UMI": 0,
                "n_contigs": 0,
            }
        )

    return pd.Series(
        {
            "cdr3": collapse_by_umi(locus_df, "cdr3_aa"),
            "cdr3_nt": collapse_by_umi(locus_df, "cdr3"),
            "V": collapse_by_umi(locus_df, "v_call"),
            "D": collapse_by_umi(locus_df, "d_call"),
            "J": collapse_by_umi(locus_df, "j_call"),
            "UMI": locus_df["umi_count"].sum(),
            "n_contigs": len(locus_df),
        }
    )


def build_combined_table(dt_dir: Path) -> tuple[pd.DataFrame, list[Path]]:
    # dt/ also holds references and other cohorts' inputs; OmniScope exports are the *.csv.zip files
    files = sorted(dt_dir.glob("*.csv.zip"))
    if not files:
        raise FileNotFoundError(f"No files found in {dt_dir.resolve()}")

    frames: list[pd.DataFrame] = []
    for path in files:
        df = load_table(path)
        file_id = path.name.removesuffix(".csv").split(".")[0]
        df.insert(0, "id", file_id)
        frames.append(df)

    combined_df = pd.concat(frames, ignore_index=True, sort=False)
    return combined_df, files


def build_cell_level_table(combined_df: pd.DataFrame) -> tuple[pd.DataFrame, pd.Index]:
    agg_df = combined_df.copy()
    agg_df["umi_count"] = pd.to_numeric(agg_df["umi_count"], errors="coerce").fillna(0)

    if "productive" in agg_df.columns:
        agg_df = agg_df[agg_df["productive"].astype(str).str.upper().eq("T")].copy()

    paired_cells = (
        agg_df[agg_df["locus"].isin(["TRA", "TRB"])]
        .groupby(["id", "cell_id"])["locus"]
        .nunique()
        .eq(2)
        .rename("has_paired_chain")
    )

    paired_cell_index = paired_cells[paired_cells].index
    agg_df = agg_df.set_index(["id", "cell_id"]).loc[paired_cell_index].reset_index()

    records = []
    for (sample_id, cell_id), cell_df in agg_df.groupby(["id", "cell_id"], sort=False):
        tra = summarize_locus(cell_df, "TRA")
        trb = summarize_locus(cell_df, "TRB")

        records.append(
            {
                "id": sample_id,
                "cell_id": cell_id,
                "cdr3a": tra["cdr3"],
                "cdr3a_nt": tra["cdr3_nt"],
                "TRAV": tra["V"],
                "TRAJ": tra["J"],
                "UMI_TRA": tra["UMI"],
                "n_TRA_contigs": tra["n_contigs"],
                "cdr3b": trb["cdr3"],
                "cdr3b_nt": trb["cdr3_nt"],
                "TRBV": trb["V"],
                "TRBD": trb["D"],
                "TRBJ": trb["J"],
                "UMI_TRB": trb["UMI"],
                "n_TRB_contigs": trb["n_contigs"],
                "UMI_total": tra["UMI"] + trb["UMI"],
            }
        )

    return pd.DataFrame(records), paired_cell_index


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Combine OmniScope dt tables and generate paired TRA/TRB cell summaries."
    )
    parser.add_argument(
        "--dt-dir",
        type=Path,
        default=Path("dt"),
        help="Directory containing OmniScope dt files.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("dt_out"),
        help="Directory where combined outputs will be written.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    dt_dir = args.dt_dir.resolve()
    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    combined_df, files = build_combined_table(dt_dir)
    combined_out_path = out_dir / "combined_omniscope_dt.csv"
    combined_df.to_csv(combined_out_path, index=False)

    cell_level_df, paired_cell_index = build_cell_level_table(combined_df)
    cell_level_out_path = out_dir / "combined_omniscope_dt_by_cell.csv"
    cell_level_df.to_csv(cell_level_out_path, index=False)

    print(f"Loaded {len(files)} files from {dt_dir}")
    print(f"Combined shape: {combined_df.shape}")
    print(f"Saved: {combined_out_path}")
    print(f"Paired TRA/TRB cells retained: {len(paired_cell_index)}")
    print(f"Cell-level shape: {cell_level_df.shape}")
    print(f"Saved: {cell_level_out_path}")


if __name__ == "__main__":
    main()
