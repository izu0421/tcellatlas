"""Build the nerve/GBS beta-chain reference used by TCRfish.

Concatenates
  dt_out/gbs_analysis/1_GBS_ST2_completeTRB_tcrdist_output.csv               (ref_2, GBS antigen-specific TCRs)
  dt_out/trust4_analysis/3_trust4_reports_withMeta_completeTRB_tcrdist_output.csv  (ref_1, nerve TRUST4 TCRs)
into dt_out/nerve_gbs_reference.csv (cdr3_b_aa, v_b_gene, Specificity), which is read by
3_0_setup_tcrfish.ipynb, 3_5_fish_nerve_clonotypes.py and 4_0_paper_figures.py.

Same logic as the inline cells in 5_3_cellranger_run_tcrfish.ipynb; the nerve `diagnosis`
column becomes `Specificity`.
"""
import argparse
from pathlib import Path

import pandas as pd


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--gbs", default="dt_out/gbs_analysis/1_GBS_ST2_completeTRB_tcrdist_output.csv")
    p.add_argument("--nerve", default="dt_out/trust4_analysis/3_trust4_reports_withMeta_completeTRB_tcrdist_output.csv")
    p.add_argument("--out", default="dt_out/nerve_gbs_reference.csv")
    args = p.parse_args()

    gbs = pd.read_csv(args.gbs)[["cdr3_b_aa", "v_b_gene", "Specificity"]]
    nerve = (
        pd.read_csv(args.nerve)[["cdr3_b_aa", "v_b_gene", "diagnosis"]]
        .rename(columns={"diagnosis": "Specificity"})
    )
    ref = pd.concat([gbs, nerve], ignore_index=True)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    ref.to_csv(out, index=False)
    print(f"Wrote {len(ref):,} rows ({len(gbs):,} GBS + {len(nerve):,} nerve) to {out}")
    print(ref["Specificity"].value_counts().to_string())


if __name__ == "__main__":
    main()
