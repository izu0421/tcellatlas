"""Pick the camera for render_panels.py by measurement.
  pymol -cq angle_sweep.py -- <outdir> <top.cif> <low.cif> [align] [angles] [tilts]
    angles/tilts: comma-separated degrees, e.g. 230,240,250 and -40,-30,...

Two different quantities, deliberately kept apart:
  occlusion fraction = chain's pixels in the full scene / its pixels rendered ALONE.
      Says how much of a chain is hidden behind the rest. Used as a CONSTRAINT so
      neither TCR chain disappears.
  prominence        = chain's pixels in the full scene / the whole panel's pixels.
      Says how much of the picture that chain occupies. This is what "see the
      peptide better" means - a peptide can be 90% un-occluded and still a sliver
      if it is viewed end-on - so it is the OBJECTIVE, maximised for the peptide.
"""
import sys, os, json
import numpy as np
import matplotlib.image as mpimg
from pymol import cmd

outdir, f_top, f_low = sys.argv[1], sys.argv[2], sys.argv[3]
ALIGN = sys.argv[4] if len(sys.argv) > 4 else "mhc"
ANGLES = [float(x) for x in sys.argv[5].split(",")] if len(sys.argv) > 5 else list(range(0, 360, 15))
TILTS = [float(x) for x in sys.argv[6].split(",")] if len(sys.argv) > 6 else [-12, 0, 12]
ASEL = {"mhc": "chain D+E", "tcr": "chain A+B"}[ALIGN]
os.makedirs(outdir, exist_ok=True)

CUT = {"A": "1-115", "B": "1-120", "D": "1-84", "E": "1-95"}
KEEP = "chain C or " + " or ".join(f"(chain {c} and resi {r})" for c, r in CUT.items())

cmd.set("ray_opaque_background", 0); cmd.set("orthoscopic", 1)
cmd.set("ray_shadows", 0); cmd.set("specular", 0); cmd.set("antialias", 0)
cmd.set("ambient", 1.0); cmd.set("direct", 0.0); cmd.set("reflect", 0.0)
cmd.set("ambient_occlusion_mode", 0); cmd.set("cartoon_sampling", 6)
cmd.set("stick_radius", 0.45)

cmd.load(f_top, "ft"); cmd.load(f_low, "fl")
rms = cmd.super(f"fl and {ASEL} and polymer", f"ft and {ASEL} and polymer")
print(f"align={ALIGN}: RMSD {rms[0]:.2f} A over {rms[1]} atoms")
for o, s in (("top", "ft"), ("low", "fl")):
    cmd.create(o, f"{s} and ({KEEP})")
cmd.delete("ft"); cmd.delete("fl")

FLAT = {"A": (1, 0, 0), "B": (0, 1, 0), "C": (0, 0, 1), "D+E": (1, 1, 0)}
for ch, rgb in FLAT.items():
    cmd.set_color("f" + ch.replace("+", ""), list(rgb))

def com(s): return np.array(cmd.centerofmass(s))
def ca(s): return np.array([a.coord for a in cmd.get_model(f"{s} and name CA").atom])
up = com("top and chain A+B") - com("top and chain D+E"); up /= np.linalg.norm(up)
pep = ca("top and chain C")
ac = pep[-1] - pep[0]; ac -= np.dot(ac, up) * up; ac /= np.linalg.norm(ac)
R0 = np.vstack([ac, up, np.cross(ac, up)])
v0 = list(cmd.get_view()); v0[0:9] = [float(x) for x in R0.ravel()]

W, H = 420, 392
tmp = os.path.join(outdir, "_sweep.png")
HUE = {"TCRa": ("A", 0), "TCRb": ("B", 1), "peptide": ("C", 2)}

def shoot(obj, only=None):
    cmd.hide("everything")
    sel = "all" if only is None else f"chain {only}"
    cmd.show("cartoon", f"{obj} and polymer and ({sel}) and not chain C")
    cmd.show("sticks", f"{obj} and chain C and ({sel})")
    for ch in FLAT:
        cmd.color("f" + ch.replace("+", ""), f"chain {ch}")
    cmd.ray(W, H); cmd.png(tmp, dpi=72)
    return mpimg.imread(tmp)

def measure(obj):
    cmd.disable("all"); cmd.enable(obj)
    full = shoot(obj); a = full[..., 3] > .5; tot = max(int(a.sum()), 1)
    occ, prom = {}, {}
    for key, (ch, idx) in HUE.items():
        alone = shoot(obj, ch)
        n_alone = max(int((alone[..., 3] > .5).sum()), 1)
        oth = [j for j in range(3) if j != idx]
        seen = int(((full[..., idx] > .5) & (full[..., oth[0]] < .5)
                    & (full[..., oth[1]] < .5) & a).sum())
        occ[key] = seen / n_alone; prom[key] = seen / tot
    return occ, prom

rows = []
for tilt in TILTS:
    for ang in ANGLES:
        cmd.set_view(v0); cmd.turn("y", ang); cmd.turn("x", tilt)
        cmd.zoom("top or low", 4)
        ot, pt = measure("top"); ol, pl = measure("low")
        ok = min(ot["TCRa"], ot["TCRb"], ol["TCRa"], ol["TCRb"]) >= 0.25
        rows.append(dict(ang=ang, tilt=tilt, ok=bool(ok),
                         pep_prom=min(pt["peptide"], pl["peptide"]),
                         pep_occ=min(ot["peptide"], ol["peptide"]),
                         tcr_occ=min(ot["TCRa"], ot["TCRb"], ol["TCRa"], ol["TCRb"])))
os.remove(tmp)
good = [r for r in rows if r["ok"]]
good.sort(key=lambda r: -r["pep_prom"])
print(f"\n{len(good)}/{len(rows)} views keep both TCR chains >=0.25 un-occluded")
print(f"{'ang':>5s} {'tilt':>5s} | {'peptide prominence':>19s} {'peptide unocc':>14s} {'min TCR unocc':>14s}")
for r in good[:12]:
    print(f"{r['ang']:5.0f} {r['tilt']:5.0f} | {r['pep_prom']:19.4f} {r['pep_occ']:14.3f} "
          f"{r['tcr_occ']:14.3f}")
if good:
    json.dump(good[0], open(os.path.join(outdir, "sweep_best.json"), "w"), indent=1)
    b = good[0]
    print(f"\nbest: angle {b['ang']:.0f}, tilt {b['tilt']:.0f} "
          f"(peptide prominence {b['pep_prom']:.4f})")
