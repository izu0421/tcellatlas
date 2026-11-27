"""Within MHC class I alone: does the paper's feature reach 0.8 on the big IEDB set,
or only on the small high-quality validation sets? This removes the class I vs II
confound between our IMMREP25 benchmark and their CRESTA validation."""
import sys, statistics as st
from collections import defaultdict
import openpyxl

XL = sys.argv[1]
wb = openpyxl.load_workbook(XL, read_only=True)
ws = wb.worksheets[0]
it = ws.iter_rows(values_only=True)
hdr = list(next(it))
ix = {h: i for i, h in enumerate(hdr)}
need = ["source", "cognate", "peptide", "mhc_class", "mhc_1_name", "mhc_2_name",
        "mean_p_tcr_interface_pae"]
missing = [k for k in need if k not in ix]
if missing: sys.exit(f"missing columns: {missing}")

g = defaultdict(lambda: defaultdict(lambda: ([], [])))   # (src,class) -> antigen -> (pos,neg)
nrow = 0
for row in it:
    v = row[ix["mean_p_tcr_interface_pae"]]
    if v is None: continue
    try: s = -float(v)                      # higher = more cognate
    except (TypeError, ValueError): continue
    nrow += 1
    cls = str(row[ix["mhc_class"]])
    src = str(row[ix["source"]])
    ag  = f'{row[ix["mhc_1_name"]]},{row[ix["mhc_2_name"]]}:{row[ix["peptide"]]}'
    cog = str(row[ix["cognate"]]).strip().lower() in ("true", "1")
    (g[(src, cls)][ag][0] if cog else g[(src, cls)][ag][1]).append(s)
print(f"scored rows: {nrow}\n")

def auc(p, n):
    if not p or not n: return None
    p = sorted(p); import bisect
    tot = 0.0
    for x in n:
        lo = bisect.bisect_left(p, x); hi = bisect.bisect_right(p, x)
        tot += (len(p) - hi) + 0.5*(hi - lo)
    return tot/(len(p)*len(n))

print(f"{'source':<22} {'class':<10} {'antigens':>9} {'cognate':>9} {'medianAUC':>10}")
for k in sorted(g, key=lambda x: (x[1], x[0])):
    per = {a: auc(*v) for a, v in g[k].items()}
    per = {a: x for a, x in per.items() if x is not None}
    if not per: continue
    ncog = sum(len(v[0]) for v in g[k].values())
    print(f"{k[0][:22]:<22} {k[1]:<10} {len(per):>9} {ncog:>9} {st.median(per.values()):>10.4f}")
