"""Entity / pLDDT panels for two AF3 TCR-peptide-MHC-II complexes.
  pymol -cq render_panels.py -- <outdir> <top.cif> <low.cif> [angle] [tilt] [align]

- trimmed to the binding module (TCR V domains + peptide + MHC a1/b1); the cut is
  asserted to lose no peptide-contacting residue
- the second model is superposed on the first (default: on the MHC a1/b1, which for
  an allele-matched pair is exact, so the grey scaffold is pixel-identical between
  columns and the TCR is the only thing that moves; pass `tcr` to hold the receptor
  instead) and BOTH PANELS USE ONE CAMERA, asserted unchanged before every ray
- visibility is a true OCCLUSION fraction: each chain is rendered alone through the
  same camera to get its unobstructed footprint, then counted in the full scene
- the inset is a real zoom - the overview camera scaled to a fixed field of view
  about the peptide - so the callout box is exact and the magnification is honest
"""
import sys, os, json
import numpy as np
import matplotlib.image as mpimg
from matplotlib import colormaps
from matplotlib.colors import to_hex
from pymol import cmd

outdir, f_top, f_low = sys.argv[1], sys.argv[2], sys.argv[3]
ANG = float(sys.argv[4]) if len(sys.argv) > 4 else 60.0
TILT = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
ALIGN = sys.argv[6] if len(sys.argv) > 6 else "mhc"
ASEL = {"mhc": "chain D+E", "tcr": "chain A+B"}[ALIGN]
INSET_HALF_H = 15.0                      # A; sets the real magnification
os.makedirs(outdir, exist_ok=True)

CUT = {"A": "1-115", "B": "1-120", "D": "1-84", "E": "1-95"}
KEEP = "chain C or " + " or ".join(f"(chain {c} and resi {r})" for c, r in CUT.items())
RDPU = [to_hex(colormaps["RdPu"](x)) for x in np.linspace(0.0, 1.0, 9)]
PLDDT_PALETTE = "_".join(f"pl{i}" for i in range(len(RDPU)))
ENTITY = {"MHC": "#b9b9b4", "TCRa": "#16635c", "TCRb": "#8a63c4", "peptide": "#e07b39"}
CHAIN_OF = {"TCRa": "chain A", "TCRb": "chain B", "peptide": "chain C", "MHC": "chain D+E"}
W, H_OV = 1500, 1400

def look(flat=False):
    cmd.set("ray_opaque_background", 0); cmd.set("orthoscopic", 1)
    cmd.set("ray_shadows", 0); cmd.set("specular", 0)
    cmd.set("antialias", 0 if flat else 2)
    cmd.set("ambient", 1.0 if flat else 0.17)
    cmd.set("direct", 0.0 if flat else 0.58)
    cmd.set("reflect", 0.0 if flat else 0.33)
    cmd.set("ambient_occlusion_mode", 0 if flat else 1)
    cmd.set("ambient_occlusion_scale", 25); cmd.set("light_count", 2)
    cmd.set("cartoon_flat_sheets", 1); cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_smooth_loops", 1); cmd.set("cartoon_discrete_colors", 0)
    cmd.set("cartoon_sampling", 6 if flat else 20); cmd.set("stick_radius", 0.30)

look()
cmd.load(f_top, "full_top"); cmd.load(f_low, "full_low")
rms = cmd.super(f"full_low and {ASEL} and polymer", f"full_top and {ASEL} and polymer")
print(f"super(low->top, on {ALIGN.upper()}) RMSD = {rms[0]:.2f} A over {rms[1]} atoms")
for o in ("top", "low"):
    cmd.create(o, f"full_{o} and ({KEEP})")
    lost = cmd.select("_l", f"byres (full_{o} and polymer and not chain C) "
                            f"within 5 of (full_{o} and chain C)")
    assert lost == cmd.select("_k", f"_l and ({KEEP})"), f"{o}: cut drops contacts"
cmd.delete("full_top"); cmd.delete("full_low")

cmd.hide("everything"); cmd.show("cartoon", "polymer"); cmd.cartoon("automatic")
cmd.hide("cartoon", "chain C"); cmd.show("sticks", "chain C")
for nm, hx in ENTITY.items():
    cmd.set_color(f"ent_{nm}", [int(hx[i:i+2], 16) / 255 for i in (1, 3, 5)])
for i, hx in enumerate(RDPU):
    cmd.set_color(f"pl{i}", [int(hx[j:j+2], 16) / 255 for j in (1, 3, 5)])
for o in ("top", "low"):
    n_t = cmd.select("_t", f"({o} and chain C) within 4.5 of ({o} and chain A+B)")
    pl = [a.b for a in cmd.get_model(f"{o} and chain C").atom]
    print(f"{o}: peptide atoms contacting TCR = {n_t}, peptide mean pLDDT = {np.mean(pl):.1f}")

def com(s): return np.array(cmd.centerofmass(s))
def ca(s): return np.array([a.coord for a in cmd.get_model(f"{s} and name CA").atom])
def project(points, view, w, h):
    R = np.array(view[0:9]).reshape(3, 3)
    half_h = abs(view[11]) * np.tan(np.radians(float(cmd.get("field_of_view"))) / 2)
    d = (np.asarray(points) - np.array(view[12:15])) @ R.T
    return np.c_[(d[:, 0] / (half_h * w / h) + 1) / 2 * w, (1 - d[:, 1] / half_h) / 2 * h]

up = com("top and chain A+B") - com("top and chain D+E"); up /= np.linalg.norm(up)
pep = ca("top and chain C")
across = pep[-1] - pep[0]; across -= np.dot(across, up) * up; across /= np.linalg.norm(across)
R0 = np.vstack([across, up, np.cross(across, up)])
assert np.isclose(np.linalg.det(R0), 1.0, atol=1e-6)
v = list(cmd.get_view()); v[0:9] = [float(x) for x in R0.ravel()]
cmd.set_view(v); cmd.turn("y", ANG); cmd.turn("x", TILT)
cmd.zoom("top or low", 4)
OV = tuple(cmd.get_view())

_half_h = abs(OV[11]) * np.tan(np.radians(float(cmd.get("field_of_view"))) / 2)
_bb = project(np.vstack([np.array([a.coord for a in cmd.get_model(f"{o} and polymer").atom])
                         for o in ("top", "low")]), OV, W, H_OV)
_cen = project(np.array([com("top and chain C")]), OV, W, H_OV)[0]
K = float(min(INSET_HALF_H / _half_h,
              0.95 * 2 * min(_cen[0] - _bb[:, 0].min(), _bb[:, 0].max() - _cen[0]) / W,
              0.95 * 2 * min(_cen[1] - _bb[:, 1].min(), _bb[:, 1].max() - _cen[1]) / H_OV))
INS = list(OV); INS[11] = OV[11] * K; INS[12:15] = list(com("top and chain C"))
INS[15], INS[16] = max(0.5, abs(INS[11]) - 300), abs(INS[11]) + 300
INS = tuple(INS)
print(f"inset: K={K:.3f}  half-height {_half_h:.1f} -> {_half_h*K:.1f} A  "
      f"({1/K:.2f}x linear zoom)")

# ---- occlusion audit: each chain alone vs the same chain in the full scene ----
look(flat=True)
FLAT = {"A": (1, 0, 0), "B": (0, 1, 0), "C": (0, 0, 1), "D+E": (1, 1, 0)}
for ch, rgb in FLAT.items():
    cmd.set_color("f" + ch.replace("+", ""), list(rgb))
HUE = {"TCRa": ("A", 0), "TCRb": ("B", 1), "peptide": ("C", 2)}
tmp = os.path.join(outdir, "_flat.png")
SW, SH = W // 3, H_OV // 3

def shoot(sel_show, obj):
    cmd.hide("everything")
    cmd.show("cartoon", f"{obj} and polymer and ({sel_show}) and not chain C")
    cmd.show("sticks", f"{obj} and chain C and ({sel_show})")
    for ch in FLAT:
        cmd.color("f" + ch.replace("+", ""), f"chain {ch}")
    cmd.set_view(OV); cmd.ray(SW, SH); cmd.png(tmp, dpi=72)
    return mpimg.imread(tmp)

vis, share = {}, {}
for o in ("top", "low"):
    cmd.disable("all"); cmd.enable(o)
    full = shoot("all", o)
    a = full[..., 3] > .5
    vis[o], share[o] = {}, {}
    for key, (ch, idx) in HUE.items():
        alone = shoot(f"chain {ch}", o)
        n_alone = int((alone[..., 3] > .5).sum())
        other = [j for j in range(3) if j != idx]
        seen = int(((full[..., idx] > .5) & (full[..., other[0]] < .5)
                    & (full[..., other[1]] < .5) & a).sum())
        vis[o][key] = round(seen / max(n_alone, 1), 3)
        share[o][key] = round(seen / max(int(a.sum()), 1), 3)
    print(f"{o}: UNOCCLUDED fraction  Va {vis[o]['TCRa']:.3f}  Vb {vis[o]['TCRb']:.3f}  "
          f"peptide {vis[o]['peptide']:.3f}   (panel share: Va {share[o]['TCRa']:.3f} "
          f"Vb {share[o]['TCRb']:.3f})")
os.remove(tmp)
assert min(v2["TCRa"] for v2 in vis.values()) > .25 and \
       min(v2["TCRb"] for v2 in vis.values()) > .25, "a TCR chain is largely occluded"

# ---- the real panels ---------------------------------------------------------
look()
def style(tag):
    cmd.hide("everything"); cmd.show("cartoon", "polymer")
    cmd.hide("cartoon", "chain C"); cmd.show("sticks", "chain C")
    for o in ("top", "low"):
        cmd.set("cartoon_transparency", 0.50 if tag == "inset" else 0.0, o)
    if tag == "inset":
        # Whole complex on the pLDDT ramp - TCR and MHC as ribbon, peptide as
        # thick sticks. Separation is by REPRESENTATION and opacity, not colour:
        # colouring the contacting side chains as sticks was what drowned the
        # peptide before, so everything but the peptide stays ribbon.
        for o in ("top", "low"):
            cmd.hide("sticks", f"{o} and not chain C")
            cmd.spectrum("b", PLDDT_PALETTE, f"{o} and polymer", 50, 90)
            cmd.set_bond("stick_radius", 0.45, f"{o} and chain C", f"{o} and chain C")
    else:
        for nm, sel in CHAIN_OF.items():
            cmd.color(f"ent_{nm}", sel)

for tag, view in (("overview", OV), ("inset", INS)):
    style(tag)
    for obj in ("top", "low"):
        cmd.disable("all"); cmd.enable(obj)
        cmd.set_view(view)
        assert np.allclose(tuple(cmd.get_view())[:12], view[:12], atol=1e-6), "camera drift"
        cmd.ray(W, H_OV); cmd.png(os.path.join(outdir, f"{obj}_{tag}.png"), dpi=300)

cen = project(np.array([com("top and chain C")]), OV, W, H_OV)[0]
al = project(np.vstack([com(f"{o} and {ASEL}") for o in ("top", "low")]), OV, W, H_OV)
print(f"{ALIGN.upper()} centroid in overview px: top {al[0].round(1)} low {al[1].round(1)} "
      f"(delta {np.abs(al[0]-al[1]).round(2)})")
json.dump({"angle": ANG, "tilt": TILT, "align_on": ALIGN, "align_rmsd": float(rms[0]),
           "entity_colours": ENTITY, "plddt_ramp": RDPU,
           "visible_fraction": vis, "area_share": share,
           "overview_size": [W, H_OV], "inset_size": [W, H_OV],
           "inset_scale": K, "zoom_x": round(1 / K, 2),
           "align_centroid_px": al.tolist(),
           "inset_box_px": [cen[0] - K * W / 2, cen[0] + K * W / 2,
                            cen[1] - K * H_OV / 2, cen[1] + K * H_OV / 2]},
          open(os.path.join(outdir, "panels.json"), "w"), indent=1)
print("wrote panels.json")
