"""Is the paper's advantage the FEATURE or the DATA?

Test: on their CRESTA class II validation set, score every triad with the plain
AF3 outputs we already use (iPTM, pTM) as well as their PTI-PAE. If our ordinary
features also reach ~0.8 there, the difference from our 0.62 on IMMREP25 is the
dataset, not the metric.
"""
import csv, sys, statistics as st
from collections import defaultdict
F = sys.argv[1]
rows = list(csv.DictReader(open(F)))
for r in rows:
    r["cog"] = r["cognate"].strip().lower() in ("true", "1")
    r["ag"]  = f'{r["mhc_1_name"]},{r["mhc_2_name"]}:{r["peptide"]}'

def auc(p, n):
    if not p or not n: return None
    return sum(1.0 if a > b else (0.5 if a == b else 0.0) for a in p for b in n)/(len(p)*len(n))

def macro(feat, sign):
    g = defaultdict(lambda: ([], []))
    for r in rows:
        v = r.get(feat, "")
        if v in ("", "NA", None): continue
        try: x = sign*float(v)
        except ValueError: continue
        (g[r["ag"]][0] if r["cog"] else g[r["ag"]][1]).append(x)
    per = {k: auc(*v) for k, v in g.items() if auc(*v) is not None}
    return per

print(f"CRESTA class II validation: {len(rows)} triads, "
      f"{sum(r['cog'] for r in rows)} cognate, {len({r['ag'] for r in rows})} antigens\n")
print(f"{'feature':<42} {'median':>8} {'mean':>8} {'min':>7} {'max':>7}")
FE = [("mean_p_tcr_interface_pae", -1, "AF3-PTI-PAE (the paper's model)"),
      ("iptm",                     +1, "iPTM            <- our usual feature"),
      ("ptm",                      +1, "pTM             <- our usual feature"),
      ("ranking_score",            +1, "AF3 ranking score"),
      ("mean_tcr_p_interface_pae", -1, "tcr->p interface PAE"),
      ("mean_p_tcr_interface_contact_prob", +1, "p:TCR interface contact prob"),
      ("fraction_disordered",      -1, "fraction disordered"),
      ("has_clash",                -1, "has_clash")]
out = {}
for f, s, lab in FE:
    if f not in rows[0]: print(f"{lab:<42}   (absent)"); continue
    per = macro(f, s)
    if not per: print(f"{lab:<42}   (unscorable)"); continue
    out[f] = per
    v = list(per.values())
    print(f"{lab:<42} {st.median(v):>8.4f} {st.mean(v):>8.4f} {min(v):>7.3f} {max(v):>7.3f}")

print("\nper-antigen, PTI-PAE vs iPTM:")
print(f"  {'antigen':<46} {'PTI-PAE':>9} {'iPTM':>8} {'n_cog':>6}")
ncog = defaultdict(int)
for r in rows:
    if r["cog"]: ncog[r["ag"]] += 1
for k in sorted(out["mean_p_tcr_interface_pae"], key=lambda x: -ncog[x]):
    print(f"  {k[:46]:<46} {out['mean_p_tcr_interface_pae'][k]:>9.3f} "
          f"{out.get('iptm',{}).get(k,float('nan')):>8.3f} {ncog[k]:>6}")
