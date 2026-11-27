"""Turn the 3_11 panel into AlphaFold 3 / alphaAIRR input JSONs.

The panel rows are not foldable as they stand: `TRA_aa`/`TRB_aa` from stitchr carry the
signal peptide, and the MHC is named but not sequenced. This script fixes both.

  TCR chains   re-stitched with thimble -nl, so each chain starts at the mature N terminus
               (GQQLNQSPQSM... / KAGVTQTPRYLI...), then truncated to the ectodomain. stitchr
               returns the whole chain and alphaAIRR's test inputs keep it, but its last 25-34
               residues are the transmembrane helix and cytoplasmic tail, which cannot fold
               sensibly in a soluble complex. The cut comes from UniProt's own TRANSMEM
               annotation of the constant regions (cached in dt/uniprot/): TRAC P01848 TM
               116-138, TRBC1 P01850 TM 150-170, TRBC2 A0A5B9 TM 145-167. The last 30
               residues before each TM are used as an anchor to locate the boundary in the
               stitched chain, so no fixed offset is assumed. --tcr full keeps the whole chain.
  MHC chains   class II alpha and beta ectodomains pulled from the local IMGT/HLA protein
               fasta. Per locus the signal peptide is a fixed length (verified against the
               reference alleles below), and the ectodomain is cut at the end of the
               alpha-2 / beta-2 domain as in the DR1 crystal structure 1DLH:
               alpha = mature[:181], beta = mature[:190].
               DR pairs the donor's DRB1 with DRA*01:01 (essentially invariant).
  Peptide      the predicted 15-mer, as a third protein chain.

Each complex is one JSON in the native `alphafold3` dialect: five protein chains
(A TRA, B TRB, C peptide, D MHC-alpha, E MHC-beta), one model seed. The native dialect is
used rather than `alphafoldserver` because it allows a free-text `description` per chain,
which is where this script records the provenance of the complex - what the chain is, which
clonotype and donor it came from, which GBS clone it matched and how far, how the peptide and
the restricting allele were chosen, and which pipeline step produced each. `alphafoldserver`
rejects any key it does not know, so nothing can be recorded in it. Template search behaves
the same: `useStructureTemplate: true` was only restating the default, and omitting
`templates` in the native dialect also means "search".

Outputs:
  dt_out/paired_10x/af3_input/<name>.json   one per panel row
  dt_out/paired_10x/af3_manifest.csv        name -> metadata + every chain sequence
  dt_out/paired_10x/mhc_class2_sequences.csv
"""

import argparse
import json
import os
import re
import subprocess
from collections import Counter
from pathlib import Path

import pandas as pd

OUT = Path("dt_out/paired_10x")
ENV = Path("/rfs/project/rfs-iCNyzSAaucw/yzy21/micromamba/envs/scanpy")
HLA_FASTA = Path("/rds/project/rds-C9woKbOCf2Y/yzy21/yy/esm/source_data/reference/hla_prot.fasta")

# signal-peptide length per locus; constant within a locus (exon 1), checked by MATURE_START
LEADER = {"DRA": 25, "DRB1": 29, "DQA1": 23, "DQB1": 32, "DPA1": 31, "DPB1": 29}
# mature N terminus of each locus' reference allele; up to 2 mismatches are tolerated,
# since the first residues of the beta-1/alpha-1 domain are themselves polymorphic
MATURE_START = {"DRA": "IKEEHVII", "DRB1": "GDTRPRFL", "DQA1": "EDIVADHV", "DQB1": "RDSPEDFV",
                "DPA1": "IKADHVST", "DPB1": "RATPENYL"}
ALPHA_LEN, BETA_LEN = 181, 190  # 1DLH: DRA 1-181, DRB1 1-190
DRA_ALLELE = "DRA*01:01"
AA = set("ACDEFGHIKLMNPQRSTVWY")


def log(m):
    print(m, flush=True)


UNIPROT = {"TRAC": ("P01848", 116), "TRBC1": ("P01850", 150), "TRBC2": ("A0A5B9", 145)}
UNIPROT_DIR = Path("dt/uniprot")


def uniprot_ectodomains():
    """{name: last 30 residues of the ectodomain} from the cached UniProt flat files."""
    out = {}
    for name, (acc, tm_start) in UNIPROT.items():
        txt = (UNIPROT_DIR / f"{acc}.txt").read_text()
        seq = "".join(l.strip().replace(" ", "") for l in
                      txt.split("SQ   SEQUENCE")[1].split("\n")[1:] if not l.startswith("//"))
        ecto = seq[:tm_start - 1]
        out[name] = {"anchor": ecto[-30:], "tail_len": len(seq) - len(ecto), "seq": seq}
    return out


def ectodomain(seq, anchors):
    """Cut the stitched chain at the end of the constant region's extracellular part."""
    for name, a in anchors.items():
        i = seq.rfind(a["anchor"])
        if i >= 0:
            cut = i + len(a["anchor"])
            return seq[:cut], seq[cut:], name
    return seq, "", None


# ------------------------------------------------------------------ IMGT/HLA
def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line.split()[1], []
        else:
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def allele_sequences(seqs, needed):
    """Mature ectodomain for each two-field allele, from the locus' full-length entries."""
    by_locus = {}
    for k, v in seqs.items():
        by_locus.setdefault(k.split("*")[0], []).append((k, v))
    modal = {loc: Counter(len(v) for _, v in rows if len(v) > 150).most_common(1)[0][0]
             for loc, rows in by_locus.items() if any(len(v) > 150 for _, v in rows)}

    out = {}
    for a in needed:
        loc = a.split("*")[0]
        lead, want = LEADER[loc], modal[loc]
        cands = [(k, v) for k, v in by_locus[loc]
                 if (k.startswith(a + ":") or k == a) and len(v) == want]
        if not cands:  # no full-length entry for this allele: fall back to the longest
            cands = [(k, v) for k, v in by_locus[loc] if k.startswith(a + ":") or k == a]
            if not cands:
                out[a] = None
                continue
            cands = [max(cands, key=lambda x: len(x[1]))]
        k, v = sorted(cands)[0]
        mature = v[lead:]
        ref = MATURE_START[loc]
        mism = sum(x != y for x, y in zip(mature[:len(ref)], ref))
        if len(mature) < 150 or mism > 2:  # allelic variation at the N terminus is normal
            log(f"  !! {a} ({k}): mature start {mature[:10]!r} vs {ref!r}, {mism} mismatches")
            out[a] = None
            continue
        if mism:
            log(f"  {a}: mature starts {mature[:len(ref)]!r} (ref {ref!r}) - allelic variant, kept")
        n = ALPHA_LEN if loc.endswith("A") or loc.endswith("A1") else BETA_LEN
        ecto = mature[:n]
        out[a] = {"imgt": k, "full_len": len(v), "mature_len": len(mature),
                  "ecto_len": len(ecto), "sequence": ecto}
    return out


def mhc_pair(allele_str):
    """'DRB1*07:01' or 'DQA1*05:01/DQB1*02:01' -> (alpha allele, beta allele)."""
    parts = allele_str.split("/")
    if len(parts) == 2:
        return parts[0], parts[1]
    return DRA_ALLELE, parts[0]


# ------------------------------------------------------------------ TCR chains
def stitch_mature(tcrs, mode):
    """thimble -nl: variable + constant, no signal peptide."""
    tin = tcrs[["tcr_name", "v_gene_a", "j_gene_a", "cdr3_a",
                "v_b", "j_gene_b", "cdr3_b_aa"]].copy()
    tin.columns = ["TCR_name", "TRAV", "TRAJ", "TRA_CDR3", "TRBV", "TRBJ", "TRB_CDR3"]
    for c in ["TRAC", "TRBC", "TRA_leader", "TRB_leader", "Linker", "Link_order",
              "TRA_5_prime_seq", "TRA_3_prime_seq", "TRB_5_prime_seq", "TRB_3_prime_seq"]:
        tin[c] = ""
    fi, fo = OUT / "thimble_in_noleader.tsv", OUT / "thimble_out_noleader.tsv"
    tin.to_csv(fi, sep="\t", index=False)
    env = dict(os.environ, PATH=f"{ENV}/bin:" + os.environ["PATH"])
    env.pop("LD_LIBRARY_PATH", None)
    r = subprocess.run([str(ENV / "bin" / "thimble"), "-i", str(fi), "-o", str(fo),
                        "-r", "AB", "-nl"], capture_output=True, text=True, env=env)
    if not fo.exists():
        raise RuntimeError(r.stderr[-2000:])
    th = pd.read_csv(fo, sep="\t").rename(columns={"TCR_name": "tcr_name"})
    log(f"stitched without leader: {len(th)} TCRs")
    th = th[["tcr_name", "TRA_aa", "TRB_aa"]].copy()
    if mode == "ectodomain":
        up = uniprot_ectodomains()
        for c, which in (("TRA_aa", ["TRAC"]), ("TRB_aa", ["TRBC2", "TRBC1"])):
            anchors = {k: up[k] for k in which}
            cut = th[c].apply(lambda x: ectodomain(x, anchors))
            removed, used = cut.str[1], cut.str[2]
            th[c] = cut.str[0]
            log(f"  {c}: {int(th[c].str.len().median())} aa after removing "
                f"{int(removed.str.len().median())} aa; constant region "
                f"{used.value_counts().to_dict()}; removed e.g. {removed.iloc[0]!r}")
            if used.isna().any():
                raise RuntimeError(f"no constant-region anchor found in "
                                   f"{int(used.isna().sum())} {c} chains")
    return th


# ------------------------------------------------------------------ provenance
PROVENANCE = ("3_9 fished 147,676 paired 10x PBMC clonotypes against the nerve/GBS reference; "
              "3_11 kept those within tcrdist 28 of a GBS myelin-specific beta chain, mapped "
              "each to its donor's arcasHLA class II genotype and predicted peptides with "
              "NetMHCIIpan 4.2; 3_12 built the chains.")


def describe(r, a_al, b_al, mhc):
    """Free-text provenance for each of the five chains (native dialect only)."""
    tcr = (f"{r.tcr_name} | donor {r.donor} | {int(r.n_cells)} cell(s) | "
           f"tcrdist {int(r.dist)} from GBS myelin-specific clone {r.ref_v_b} "
           f"{r.ref_cdr3_b_aa} (Sukenikova 2024 ST2) | tier {int(r.tier)}")
    how_pep = ("15-mer overlapping the epitope the GBS clone responded to by >=12 residues"
               if r.peptide_from == "epitope" else
               "the GBS clone's epitope is N.D., so this is a best-binding 15-mer of the "
               "annotated antigen on this donor's own allele")
    how_mhc = (f"restriction annotated as {r.gbs_restriction} for the matched GBS clone; "
               f"this is the donor's own allele at that locus (arcasHLA)"
               if r.restriction_mapped else
               "restriction N.D. for the matched GBS clone, so HLA-DR was assumed (the paper "
               "maps 321 clones to DR, 36 to DP, 22 to DQ); allele is the donor's own")
    def src(al):
        m = mhc.get(al) or {}
        return (f"IMGT/HLA {m.get('imgt', '?')}, mature ectodomain {m.get('ecto_len', '?')} aa "
                f"of {m.get('mature_len', '?')} (cut as in PDB 1DLH)")
    return {
        "TRA": (f"TCR alpha ectodomain (mature N terminus to the TRAC transmembrane helix, "
                f"UniProt P01848). {r.v_gene_a} / {r.j_gene_a} / CDR3 {r.cdr3_a}. {tcr}. "
                f"{PROVENANCE}"),
        "TRB": (f"TCR beta ectodomain (mature N terminus to the TRBC transmembrane helix, "
                f"UniProt P01850 / A0A5B9). {r.v_b} / {r.j_gene_b} / CDR3 {r.cdr3_b_aa}. {tcr}"),
        "peptide": (f"{r.antigen} ({r.protein}) {r.peptide}, residues "
                    f"{int(r.pep_pos)}-{int(r.pep_pos) + len(r.peptide) - 1}"
                    + (f", GBS-annotated epitope {r.epitope}" if r.epitope_mapped else "")
                    + f". {how_pep}. NetMHCIIpan 4.2 on {r.allele}: %Rank_EL {r.rank_EL} "
                    f"({r.bind}), %Rank_BA {r.rank_BA}, {r.affinity_nM} nM, core {r.core}"),
        "MHC_alpha": f"HLA class II alpha chain {a_al}. {src(a_al)}. {how_mhc}",
        "MHC_beta": f"HLA class II beta chain {b_al}. {src(b_al)}. {how_mhc}",
    }


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--panel", default=str(OUT / "af3_panel.csv"))
    ap.add_argument("--out-dir", default=str(OUT / "af3_input"))
    ap.add_argument("--seed", default="1")
    ap.add_argument("--tcr", choices=["ectodomain", "full"], default="ectodomain")
    ap.add_argument("--dialect", choices=["alphafold3", "alphafoldserver"],
                    default="alphafold3")
    ap.add_argument("--tag", default="", help="suffix for the manifest, e.g. _r12")
    args = ap.parse_args()

    panel = pd.read_csv(args.panel)
    log(f"panel: {len(panel):,} rows, {panel.tcr_name.nunique():,} TCRs")

    # --- MHC
    seqs = read_fasta(HLA_FASTA)
    needed = sorted({a for s in panel.allele.unique() for a in mhc_pair(s)} | {DRA_ALLELE})
    mhc = allele_sequences(seqs, needed)
    bad = [a for a, v in mhc.items() if v is None]
    log(f"class II alleles needed: {len(needed)}  resolved: {len(needed) - len(bad)}"
        + (f"  FAILED: {bad}" if bad else ""))
    pd.DataFrame([{"allele": a, **v} for a, v in mhc.items() if v]).to_csv(
        OUT / "mhc_class2_sequences.csv", index=False)

    # --- TCR chains without the signal peptide
    tcrs = panel.drop_duplicates("tcr_name")
    th = stitch_mature(tcrs, args.tcr)
    panel = panel.drop(columns=["TRA_aa", "TRB_aa"]).merge(th, on="tcr_name", how="left")

    # --- write one JSON per complex
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rows, skipped = [], Counter()
    for r in panel.itertuples():
        a_al, b_al = mhc_pair(r.allele)
        chains = {"TRA": r.TRA_aa, "TRB": r.TRB_aa, "peptide": r.peptide,
                  "MHC_alpha": (mhc.get(a_al) or {}).get("sequence"),
                  "MHC_beta": (mhc.get(b_al) or {}).get("sequence")}
        bad_chain = next((k for k, v in chains.items()
                          if not isinstance(v, str) or not v or set(v) - AA), None)
        if bad_chain:
            skipped[bad_chain] += 1
            continue
        name = re.sub(r"[^A-Za-z0-9_.-]", "", f"{r.tcr_name}__{r.allele}__{r.peptide}"
                      .replace("*", "").replace(":", "").replace("/", "-"))
        order = [("A", "TRA"), ("B", "TRB"), ("C", "peptide"),
                 ("D", "MHC_alpha"), ("E", "MHC_beta")]
        if args.dialect == "alphafold3":
            desc = describe(r, a_al, b_al, mhc)
            job = {"name": name, "modelSeeds": [int(args.seed)],
                   "sequences": [{"protein": {"id": cid, "sequence": chains[k],
                                              "description": desc[k]}}
                                 for cid, k in order],
                   "dialect": "alphafold3", "version": 1}
        else:
            job = [{"name": name, "modelSeeds": [args.seed],
                    "sequences": [{"proteinChain": {"sequence": chains[k], "count": 1,
                                                    "useStructureTemplate": True}}
                                  for _, k in order],
                    "dialect": "alphafoldserver", "version": 1}]
        (out_dir / f"{name}.json").write_text(json.dumps(job, indent=2))
        rows.append({"name": name, "json": str(out_dir / f"{name}.json"),
                     "tcr_name": r.tcr_name, "donor": r.donor, "tier": r.tier,
                     "dist": r.dist, "cdr3_b_aa": r.cdr3_b_aa, "cdr3_a": r.cdr3_a,
                     "ref_cdr3_b_aa": r.ref_cdr3_b_aa, "antigen": r.antigen,
                     "epitope": r.epitope, "peptide_from": r.peptide_from,
                     "allele": r.allele, "mhc_alpha_allele": a_al, "mhc_beta_allele": b_al,
                     "peptide": r.peptide, "rank_EL": r.rank_EL, "bind": r.bind,
                     "n_cells": r.n_cells,
                     "TRA_aa": chains["TRA"], "TRB_aa": chains["TRB"],
                     "MHC_alpha_aa": chains["MHC_alpha"], "MHC_beta_aa": chains["MHC_beta"],
                     "n_residues": sum(len(v) for v in chains.values())})
    man = pd.DataFrame(rows)

    # the panel changes between runs, so drop JSONs left over from an earlier one: the
    # directory must contain this panel and nothing else, or a batch run folds stale complexes
    written = {f"{n}.json" for n in man["name"]} if len(man) else set()
    stale = [f for f in out_dir.glob("*.json") if f.name not in written]
    for f in stale:
        f.unlink()
    if stale:
        log(f"removed {len(stale):,} JSONs from a previous panel, e.g. {stale[0].name}")

    man.to_csv(OUT / f"af3_manifest{args.tag}.csv", index=False)
    log(f"wrote {len(man):,} JSONs -> {out_dir}" + (f"  skipped {dict(skipped)}" if skipped else ""))
    if len(man):
        log(f"  complex size: median {int(man.n_residues.median())} residues, "
            f"max {int(man.n_residues.max())}")
        print(man.groupby("tier").agg(jobs=("name", "size"), TCRs=("tcr_name", "nunique"),
                                      residues=("n_residues", "median")).to_string(), flush=True)
        r0 = man.iloc[0]
        log(f"  example {r0['name']}: TRA {len(r0.TRA_aa)} TRB {len(r0.TRB_aa)} "
            f"pep {len(r0.peptide)} MHCa {len(r0.MHC_alpha_aa)} MHCb {len(r0.MHC_beta_aa)}")


if __name__ == "__main__":
    main()
