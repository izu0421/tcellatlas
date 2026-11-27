"""Reproduce the headline of Woods et al. 2026 (Sci Adv eaef5674).

Claim under test: AF3-PTI-PAE = 31 - mean_p_tcr_interface_pae gives median
per-antigen AUC 0.92 (class I) and 0.81 (class II) on held-out validation triads,
and median per-TCR AUC 0.86 / 0.94.

We recompute the AUCs from their own per-triad tables and compare with the
per-antigen AUCs they shipped.
"""
import sys, csv, statistics as st
from collections import defaultdict

RAW = sys.argv[1]   # their data/ directory, passed as an argument (untrusted tree)

def load(fn):
    with open(f"{RAW}/{fn}", newline="") as fh:
        return list(csv.DictReader(fh))

def auc(pos, neg):
    """Mann-Whitney AUC with ties counted as 0.5."""
    if not pos or not neg:
        return None
    n = 0.0
    for p in pos:
        for q in neg:
            n += 1.0 if p > q else (0.5 if p == q else 0.0)
    return n / (len(pos) * len(neg))

def report(cls, triad_fn, auc_fn, group_key, label, paper_median):
    rows = load(triad_fn)
    for r in rows:
        r["score"] = 31.0 - float(r["mean_p_tcr_interface_pae"])   # AF3-PTI-PAE
        r["cog"] = r["cognate"].strip().lower() == "true"
    g = defaultdict(lambda: ([], []))
    for r in rows:
        (g[r[group_key]][0] if r["cog"] else g[r[group_key]][1]).append(r["score"])
    mine = {k: auc(p, n) for k, (p, n) in g.items() if auc(p, n) is not None}

    print(f"\n{'='*74}\n{cls} -- {label}  (group = {group_key})")
    print(f"  triads {len(rows)}   cognate {sum(r['cog'] for r in rows)}   "
          f"noncognate {sum(not r['cog'] for r in rows)}   groups scored {len(mine)}")
    med = st.median(mine.values())
    print(f"  RECOMPUTED median AUC = {med:.4f}      paper reports {paper_median}")

    if auc_fn:
        theirs = {r[list(r)[0]]: float(r["AUC_AF3_PTI_PAE"]) for r in load(auc_fn)}
        print(f"  their shipped table: {len(theirs)} groups, median {st.median(theirs.values()):.4f}")
        common = set(mine) & set(theirs)
        print(f"  overlap {len(common)} groups")
        bad = [(k, mine[k], theirs[k]) for k in common if abs(mine[k]-theirs[k]) > 1e-6]
        if bad:
            print(f"  MISMATCH in {len(bad)}:")
            for k, a, b in bad[:8]:
                print(f"     {k[:46]:<46} mine {a:.4f}  theirs {b:.4f}")
        else:
            print(f"  exact match on all {len(common)} shared groups")
        only_mine = set(mine) - set(theirs)
        if only_mine:
            print(f"  groups I score that they do not ({len(only_mine)}): "
                  f"{[ (k[:34], round(mine[k],3)) for k in list(only_mine)[:6] ]}")
    return mine

print(__doc__)
cI  = report("CLASS I",  "classI_per_triad_long.csv",  "classI_per_antigen_AUC.csv",
             "pmhc", "antigen-centric", "0.92")
cII = report("CLASS II", "classII_per_triad_long.csv", "classII_per_antigen_AUC.csv",
             "pmhc", "antigen-centric", "0.81")
tI  = report("CLASS I",  "classI_per_triad_long.csv",  "classI_per_TCR_AUC.csv",
             "pdbid", "TCR-centric", "0.86")
