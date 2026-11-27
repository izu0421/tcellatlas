"""Apply Woods et al.'s AF3-PTI-PAE to our IMMREP25 panel (af3_native runs).

AF3-PTI-PAE = 31 - mean_p_tcr_interface_pae
  rows = peptide tokens
  cols = TCR V-region tokens whose residue lies within 8 A of any peptide atom
  (paper Methods: "Whenever the 'interface' keyword is present, nonpeptide
   regions are collapsed to only the residues within 8 A of the peptide";
   TCR = V-regions by IMGT -- our panel chains are already trimmed V-regions)

Ablations isolate what each design choice is worth.
"""
import os, sys, json, gzip, math
import numpy as np
from concurrent.futures import ProcessPoolExecutor

RUNS = sys.argv[1]
OUT  = sys.argv[2]
PEP, MHC, TCR = "C", "D", ("A", "B")

def cif_atoms(path):
    """-> dict (chain,resid) -> (n,3) coords. Minimal ATOM-record CIF parser."""
    cols, inloop, recs = {}, False, {}
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("_atom_site."):
                cols[ln.strip().split(".")[1]] = len(cols); inloop = True; continue
            if inloop:
                if ln.startswith(("#", "loop_", "_")) or not ln.strip():
                    if recs: break
                    continue
                f = ln.split()
                if len(f) < len(cols): continue
                try:
                    ch = f[cols["label_asym_id"]]
                    ri = int(f[cols["label_seq_id"]])
                    xyz = (float(f[cols["Cartn_x"]]), float(f[cols["Cartn_y"]]), float(f[cols["Cartn_z"]]))
                except (KeyError, ValueError):
                    continue
                recs.setdefault((ch, ri), []).append(xyz)
    return {k: np.asarray(v) for k, v in recs.items()}

def one(d):
    name = os.path.basename(d.rstrip("/"))
    cj = os.path.join(d, f"{name}_confidences.json")
    cf = os.path.join(d, f"{name}_model.cif")
    if not (os.path.exists(cj) and os.path.exists(cf)):
        return None
    try:
        c = json.load(open(cj))
        pae = np.asarray(c["pae"], dtype=np.float32)
        tc  = np.asarray(c["token_chain_ids"])
        tr  = np.asarray(c["token_res_ids"])
        cp  = np.asarray(c["contact_probs"], dtype=np.float32)
        at  = cif_atoms(cf)
    except Exception as e:
        return {"name": name, "err": str(e)[:80]}

    pi  = np.where(tc == PEP)[0]
    ti  = np.where(np.isin(tc, TCR))[0]
    if pi.size == 0 or ti.size == 0:
        return {"name": name, "err": "missing chain"}

    pxyz = np.vstack([at[(PEP, int(tr[i]))] for i in pi if (PEP, int(tr[i])) in at])
    keep = []
    for i in ti:
        k = (str(tc[i]), int(tr[i]))
        if k in at and np.sqrt(((at[k][:, None, :] - pxyz[None, :, :])**2).sum(-1)).min() <= 8.0:
            keep.append(i)
    ifc = np.asarray(keep, dtype=int)

    r = {"name": name, "n_tcr": int(ti.size), "n_iface": int(ifc.size)}
    # the paper's feature, and the choices it makes
    if ifc.size:
        r["pti_pae"]        = 31.0 - float(pae[np.ix_(pi, ifc)].mean())   # rows=p, cols=tcr
        r["pti_pae_rev"]    = 31.0 - float(pae[np.ix_(ifc, pi)].mean())   # rows=tcr, cols=p
        r["pti_pae_min"]    = 31.0 - float(pae[np.ix_(pi, ifc)].min())
        r["pti_cp_mean"]    = float(cp[np.ix_(pi, ifc)].mean())
    r["pae_p_tcr_all"]      = 31.0 - float(pae[np.ix_(pi, ti)].mean())    # no 8 A restriction
    r["pae_sym_iface"]      = 31.0 - float((pae[np.ix_(pi, ifc)].mean() +
                                            pae[np.ix_(ifc, pi)].mean())/2) if ifc.size else None
    return r

if __name__ == "__main__":
    dirs = sorted(os.path.join(RUNS, d) for d in os.listdir(RUNS)
                  if os.path.isdir(os.path.join(RUNS, d)) and d not in ("logs", "msa_output"))
    print(f"{len(dirs)} run directories", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=16) as ex:
        for i, r in enumerate(ex.map(one, dirs, chunksize=8)):
            if r: rows.append(r)
            if (i+1) % 200 == 0: print(f"  {i+1}/{len(dirs)}", flush=True)
    keys = sorted({k for r in rows for k in r})
    import csv
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    errs = [r for r in rows if r.get("err")]
    print(f"wrote {OUT}: {len(rows)} rows, {len(errs)} errors")
    if errs: print("  first errors:", [(e['name'], e['err']) for e in errs[:3]])
