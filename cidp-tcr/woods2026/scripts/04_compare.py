"""Does the paper's exact feature beat what we already had on IMMREP25?"""
import csv, sys, math, random, statistics as st
from collections import defaultdict

PTI  = sys.argv[1]
PANEL= sys.argv[2]   # immrep35/auc_scores.csv (labels + our features)

pti  = {r["name"]: r for r in csv.DictReader(open(PTI))}
base = [r for r in csv.DictReader(open(PANEL)) if r["condition"] == "af3_native"]
for r in base:
    r.update({k: v for k, v in pti.get(r["name"], {}).items() if k != "name"})

def auc(p, n):
    if not p or not n: return None
    return sum(1.0 if a > b else (0.5 if a == b else 0.0) for a in p for b in n)/(len(p)*len(n))

peps = sorted({r["peptide"] for r in base})
def macro(feat, sign=+1):
    per = {}
    for pep in peps:
        s = [r for r in base if r["peptide"] == pep and r.get(feat) not in (None, "", "NA")]
        p = [sign*float(r[feat]) for r in s if r["label"] == "1"]
        n = [sign*float(r[feat]) for r in s if r["label"] == "0"]
        a = auc(p, n)
        if a is not None: per[pep] = a
    return per

FEATS = [
    ("pti_pae",       +1, "AF3-PTI-PAE  (paper: mean p->tcr, 8A iface)"),
    ("pti_pae_rev",   +1, "   .. reversed orientation (tcr->p)"),
    ("pae_sym_iface", +1, "   .. symmetrised"),
    ("pti_pae_min",   +1, "   .. min instead of mean"),
    ("pae_p_tcr_all", +1, "   .. no 8A restriction (all TCR tokens)"),
    ("pti_cp_mean",   +1, "   .. contact probability at same interface"),
    ("pae_iface",     -1, "OUR existing pae_iface"),
    ("iptm",          +1, "OUR iPTM"),
]
print(f"IMMREP25 af3_native: {len(base)} complexes, {len(peps)} peptides, "
      f"{sum(r['label']=='1' for r in base)} positive\n")
print(f"{'feature':<48} {'median':>8} {'mean':>8} {'cells':>6}")
res = {}
for f, s, lab in FEATS:
    per = macro(f, s)
    if not per: print(f"{lab:<48}   (absent)"); continue
    res[f] = per
    print(f"{lab:<48} {st.median(per.values()):>8.4f} {st.mean(per.values()):>8.4f} {len(per):>6}")

# paired test: paper's feature vs our best existing, across the 20 peptide cells
rng = random.Random(0)
for a, b in [("pti_pae", "pae_iface"), ("pti_pae", "iptm")]:
    if a in res and b in res:
        common = sorted(set(res[a]) & set(res[b]))
        d = [res[a][p] - res[b][p] for p in common]
        m, sd = st.mean(d), st.stdev(d); sem = sd/math.sqrt(len(d))
        boot = sorted(st.mean([rng.choice(d) for _ in d]) for _ in range(10000))
        print(f"\n{a} - {b}: paired mean {m:+.4f}  sem {sem:.4f}  t {m/sem:+.2f}  "
              f"up in {sum(x>0 for x in d)}/{len(d)}  95%CI [{boot[250]:+.4f}, {boot[9750]:+.4f}]")

print("\nper-peptide AUROC, paper feature vs ours:")
print(f"  {'peptide':<12} {'PTI-PAE':>9} {'pae_iface':>10} {'iPTM':>8}")
for p in peps:
    print(f"  {p:<12} {res['pti_pae'].get(p,float('nan')):>9.3f} "
          f"{res['pae_iface'].get(p,float('nan')):>10.3f} {res['iptm'].get(p,float('nan')):>8.3f}")
