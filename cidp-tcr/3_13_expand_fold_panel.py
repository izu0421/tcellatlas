"""Widen the fold panel from the 309 strong binders to the 812 worth folding.

Two kinds of evidence make a complex worth folding, and they are independent:

  the peptide is the one the matched GBS clone was shown to respond to (tier 1 or 2, i.e.
  the clone's epitope was mapped) -- worth folding even if the predicted binding is only
  weak, because the epitope evidence does not come from NetMHCIIpan at all;

  the peptide is predicted to bind the donor's own molecule well (%Rank_EL <= 2), wherever
  in the antigen it sits.

So the panel is (tier in {1,2}) OR (rank_EL <= 2). That keeps 812 of the 1,949 complexes in
`af3_panel.csv` and drops the 1,137 that are weak binders to a peptide the GBS clone was
never shown to respond to -- 929 of them tier 4, the weakest category on both axes.

The 309 strong-binder complexes already running (af3_strong309/) are carried over verbatim:
job names depend only on the search radius, so they are stable across panels, and preserving
the exact rows means no input JSON in flight is renamed or deleted. Where the union holds two
15-mer windows of the same binding core, the one already running wins.

Out: dt_out/paired_10x/af3_panel_c812.csv
"""

import pandas as pd

OUT = "dt_out/paired_10x"
full = pd.read_csv(f"{OUT}/af3_panel.csv")           # radius 28, %Rank_EL <= 5, uncapped
flight = pd.read_csv(f"{OUT}/af3_panel_strong.csv")  # the 309 already submitted

sel = full[(full.tier.isin([1, 2])) | (full.rank_EL <= 2)].copy()
sel["in_flight"] = False
flight = flight.copy()
flight["in_flight"] = True

both = pd.concat([flight, sel], ignore_index=True)
# prefer the complex already running, then the better rank, then collapse by binding core
both = both.sort_values(["in_flight", "rank_EL"], ascending=[False, True])
both = both.drop_duplicates(["tcr_name", "net_allele", "protein", "core"])
both = both.drop_duplicates(["tcr_name", "net_allele", "peptide"])
both = both.sort_values(["tier", "rank_EL", "dist"]).reset_index(drop=True)

both.to_csv(f"{OUT}/af3_panel_c812.csv", index=False)
print(f"panel: {len(both)} complexes, {both.tcr_name.nunique()} TCRs, "
      f"{both.donor.nunique()} donors, {both.net_allele.nunique()} alleles, "
      f"{both.peptide.nunique()} peptides")
print(f"  carried over from the running 309: {int(both.in_flight.sum())}  "
      f"new: {int((~both.in_flight).sum())}")
print(both.groupby(["tier", "bind"]).size().unstack(fill_value=0).to_string())
