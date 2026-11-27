"""What do OUR PAE features score on their CRESTA class II validation set?

Our definitions (immrep35/score_auc.py):
  pae_iface      = min( chain_pair_pae_min[A,C], chain_pair_pae_min[B,C] )   MIN-based
  pae_iface_full = min over chain t in {A,B} of mean(PAE[t block, C block])  MEAN-based, no 8A

Their shipped CRESTA columns, nearest equivalents (both pool TCRa+TCRb instead of
taking the min over the two chains, so these are near-equivalents, not identical):
  min_p_tcr_pae / min_tcr_p_pae     ~ our pae_iface
  mean_p_tcr_pae / mean_tcr_p_pae   ~ our pae_iface_full
"""
import csv, sys, bisect, math, random, statistics as st
from collections import defaultdict

rows = list(csv.DictReader(open(sys.argv[1])))
for r in rows:
    r["cog"] = r["cognate"].strip().lower() in ("true", "1")
    r["ag"]  = f'{r["mhc_1_name"]},{r["mhc_2_name"]}:{r["peptide"]}'

def auc(p, n):
    if not p or not n: return None
    p = sorted(p); tot = 0.0
    for x in n:
        lo, hi = bisect.bisect_left(p, x), bisect.bisect_right(p, x)
        tot += (len(p) - hi) + 0.5*(hi - lo)
    return tot/(len(p)*len(n))

def macro(feat, sign):
    g = defaultdict(lambda: ([], []))
    for r in rows:
        v = r.get(feat, "")
        try: x = sign*float(v)
        except (TypeError, ValueError): continue
        (g[r["ag"]][0] if r["cog"] else g[r["ag"]][1]).append(x)
    return {k: auc(*v) for k, v in g.items() if auc(*v) is not None}

FE = [("min_p_tcr_pae",            -1, "~OUR pae_iface      (min p->tcr PAE)"),
      ("min_tcr_p_pae",            -1, "~OUR pae_iface      (min tcr->p PAE)"),
      ("mean_p_tcr_pae",           -1, "~OUR pae_iface_full (mean p->tcr, no 8A)"),
      ("mean_tcr_p_pae",           -1, "~OUR pae_iface_full (mean tcr->p, no 8A)"),
      ("iptm",                     +1, "OUR iPTM"),
      ("ptm",                      +1, "OUR pTM"),
      ("mean_p_tcr_interface_pae", -1, "THEIR AF3-PTI-PAE"),
      ("mean_tcr_p_interface_pae", -1, "  their reverse orientation"),
      ("min_mhc_tcr_pae",          -1, "  min mhc->tcr PAE")]

print(f"CRESTA class II: {len(rows)} triads, {sum(r['cog'] for r in rows)} cognate, "
      f"{len({r['ag'] for r in rows})} antigens\n")
print(f"{'feature':<42} {'median':>8} {'mean':>8} {'min':>7} {'max':>7}")
res = {}
for f, s, lab in FE:
    per = macro(f, s)
    if not per: print(f"{lab:<42}  (absent)"); continue
    res[lab] = per
    v = list(per.values())
    print(f"{lab:<42} {st.median(v):>8.4f} {st.mean(v):>8.4f} {min(v):>7.3f} {max(v):>7.3f}")

rng = random.Random(0)
TH = "THEIR AF3-PTI-PAE"
print()
for lab in ["~OUR pae_iface      (min p->tcr PAE)", "~OUR pae_iface_full (mean p->tcr, no 8A)", "OUR iPTM"]:
    if lab not in res: continue
    common = sorted(set(res[TH]) & set(res[lab]))
    d = [res[TH][k] - res[lab][k] for k in common]
    boot = sorted(st.mean([rng.choice(d) for _ in d]) for _ in range(10000))
    sem = st.stdev(d)/math.sqrt(len(d))
    print(f"theirs - [{lab.strip()}]: {st.mean(d):+.4f}  sem {sem:.4f}  "
          f"up {sum(x>0 for x in d)}/{len(d)}  95%CI [{boot[250]:+.4f}, {boot[9750]:+.4f}]")
