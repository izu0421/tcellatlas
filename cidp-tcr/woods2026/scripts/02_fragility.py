"""How solid is the class I headline? It rests on 12 cognate triads."""
import sys, csv, random, statistics as st
from collections import defaultdict
RAW = sys.argv[1]
def load(fn):
    with open(f"{RAW}/{fn}", newline="") as fh: return list(csv.DictReader(fh))
def auc(p, n):
    if not p or not n: return None
    s = sum(1.0 if a > b else (0.5 if a == b else 0.0) for a in p for b in n)
    return s/(len(p)*len(n))

for cls, fn, paper in [("CLASS I","classI_per_triad_long.csv","0.92"),
                       ("CLASS II","classII_per_triad_long.csv","0.81")]:
    rows = load(fn)
    for r in rows:
        r["score"]=31.0-float(r["mean_p_tcr_interface_pae"]); r["cog"]=r["cognate"].lower()=="true"
    g=defaultdict(lambda:([],[]))
    for r in rows: (g[r["pmhc"]][0] if r["cog"] else g[r["pmhc"]][1]).append(r["score"])
    per={k:auc(*v) for k,v in g.items() if auc(*v) is not None}
    print(f"\n{cls}: {len(per)} antigens, median {st.median(per.values()):.4f} (paper {paper})")
    print("   cognate / noncognate per antigen:")
    for k,(p,n) in sorted(g.items(), key=lambda x:-len(x[1][0]))[:14]:
        print(f"     {k[:44]:<44} pos {len(p):>4}  neg {len(n):>5}  AUC {per.get(k, float('nan')):.3f}")
    # bootstrap the median over antigens
    rng=random.Random(0); ks=list(per)
    boot=[st.median([per[rng.choice(ks)] for _ in ks]) for _ in range(10000)]
    boot.sort()
    print(f"   median AUC 95% CI over antigens: [{boot[250]:.3f}, {boot[9750]:.3f}]")
    # how many distinct AUC values can a single-positive antigen take?
    singles=[k for k,(p,n) in g.items() if len(p)==1]
    print(f"   antigens with exactly ONE cognate triad: {len(singles)}/{len(g)}")
