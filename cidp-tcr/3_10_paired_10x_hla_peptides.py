"""HLA restriction and predicted peptides for the 46 GBS-matched paired 10x candidates.

What this does
--------------
`dt_out/paired_10x/gbs_matches_within12.csv` (3_9) holds the paired alpha/beta clonotypes
from the 10x cohort whose beta chain is within tcrdist 12 of a GBS myelin-specific beta
chain. Sukenikova et al. annotate each of their clones with the antigen (P0/MPZ, P2/PMP2,
PMP22), the epitope (residue range) and the restricting class II *locus* (HLA-DR/DQ/DP) --
locus only, never the allele. This script:

  1. maps each candidate to its donor and to that donor's arcasHLA class II genotype
     (`dt_out/pbmc/arcashla_pbmc_.genotypes.tsv`, keyed by CellRanger library);
  2. takes the GBS-annotated locus as the locus that must present the peptide and reads the
     donor's own alleles at that locus -- that pair (or, for DQ, the four alpha/beta
     combinations) is the inferred restricting molecule. Where the paper reports N.D. the
     donor's DR, DQ and DP alleles are all carried forward and flagged;
  3. runs NetMHCIIpan 4.2 over MPZ/PMP2/PMP22 for every allele these donors carry
     (DPA1 is not typed by arcasHLA, so DP assumes DPA1*01:03);
  4. scores the annotated epitope on the inferred molecule, requiring a predicted 15-mer to
     share >= 12 residues with the epitope (an overlap of a few residues says nothing about
     the epitope, which was the bug in the earlier OmniScope list), and also reports the
     protein's best binder per allele;
  5. stitches full-length TRA/TRB with stitchr/thimble so the survivors can go into AF3.

Outputs (dt_out/paired_10x/):
  donor_hla.csv                per donor: class II genotype and which libraries it came from
  candidate_hla.csv            one row per candidate x inferred restricting molecule
  candidate_peptides.csv       one row per candidate x molecule x predicted epitope 15-mer
  protein_best_binders.csv     best 15-mer per allele x protein, for context
  af3_shortlist.csv            candidates with a full TRA/TRB and a strong/weak epitope binder
  thimble_in.tsv / thimble_out.tsv
"""

import os
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(".")
OUT = ROOT / "dt_out" / "paired_10x"
PEP = ROOT / "dt_out" / "peptide_mhc_10x"
NET = "/rfs/project/rfs-iCNyzSAaucw/yzy21/yy/mhc/netMHCIIpan-4.2/netMHCIIpan"
FA = ROOT / "dt" / "peptide_mhc_nerve" / "run_files"
ENV = Path("/rfs/project/rfs-iCNyzSAaucw/yzy21/micromamba/envs/scanpy")
PROT = {"P0": "MPZ", "P2": "PMP2", "PMP22": "PMP22"}
DPA1_ASSUMED = "01:03"  # arcasHLA does not type DPA1; DPA1*01:03 is the common European allele


def log(m):
    print(m, flush=True)


# ---------------------------------------------------------------- donors and genotypes
def donor_of_library(lib, meta):
    row = meta[(meta.mapping_ID == lib) | (meta.SAMPLE_NAME == lib) | (meta.TCR_library == lib)]
    if len(row):
        return row.donor.iloc[0]
    return None


def load_donors():
    meta = pd.read_csv("../pbmc/dt/meta_29Jan2026.txt", sep="\t")
    meta["donor"] = meta.patientID.astype(str).str.upper().str.replace(r"_V[0-9]+", "", regex=True)
    for c in ("mapping_ID", "SAMPLE_NAME", "TCR_library"):
        meta[c] = meta[c].astype(str)
    # TCR libraries are named _T where the gex mapping_ID says _G
    alt = meta.copy()
    alt["mapping_ID"] = alt.mapping_ID.str.replace("_G$", "_T", regex=True)
    meta = pd.concat([meta, alt], ignore_index=True)
    return meta


def genotype_table(meta):
    gt = pd.read_csv("dt_out/pbmc/arcashla_pbmc_.genotypes.tsv", sep="\t")
    gt["donor"] = [donor_of_library(s, meta) for s in gt.subject]
    gt = gt[gt.donor.notna()].copy()
    cls2 = ["DRB11", "DRB12", "DQA11", "DQA12", "DQB11", "DQB12", "DPB11", "DPB12"]
    for c in cls2:
        # arcasHLA reports three fields (DRB1*01:01:01); NetMHCIIpan only knows two
        gt[c] = (gt[c].astype(str).str.replace(r"^[A-Z0-9]+\*", "", regex=True)
                 .str.split(":").str[:2].str.join(":"))

    rows = []
    for d, g in gt.groupby("donor"):
        rec = {"donor": d, "libraries": ";".join(sorted(g.subject)), "n_libraries": len(g)}
        for c in cls2:
            vals = sorted(set(g[c].dropna()) - {"nan", ""})
            rec[c] = ";".join(vals)
            rec[c + "_consistent"] = len(vals) <= 1
        rows.append(rec)
    return pd.DataFrame(rows), cls2


def alleles_at_locus(row, locus):
    """NetMHCIIpan allele names for one donor at one class II locus."""
    def pick(col):
        return [v for v in str(row.get(col, "")).split(";") if v and v != "nan"]

    out = []
    if locus == "DR":
        for a in dict.fromkeys(pick("DRB11") + pick("DRB12")):
            out.append(("DRB1*" + a, "DRB1_" + a.replace(":", "")))
    elif locus == "DQ":
        a_list = dict.fromkeys(pick("DQA11") + pick("DQA12"))
        b_list = dict.fromkeys(pick("DQB11") + pick("DQB12"))
        for a in a_list:
            for b in b_list:
                out.append((f"DQA1*{a}/DQB1*{b}",
                            f"HLA-DQA1{a.replace(':','')}-DQB1{b.replace(':','')}"))
    elif locus == "DP":
        for b in dict.fromkeys(pick("DPB11") + pick("DPB12")):
            out.append((f"DPA1*{DPA1_ASSUMED}/DPB1*{b}",
                        f"HLA-DPA1{DPA1_ASSUMED.replace(':','')}-DPB1{b.replace(':','')}"))
    return out


# ---------------------------------------------------------------- GBS annotation
def load_gbs():
    cols = ["PT", "clone_no", "clone_id", "clonotype_id", "Source", "Specificity", "cdr3b",
            "TRBV", "n_c1", "in_CSF", "n_c2", "n_c3", "Epitope", "Restriction", "public", "n_c4"]
    d = pd.read_excel("dt/GBS_ST2.xlsx", header=None, skiprows=1, names=cols)
    d["TRBV"] = d.TRBV.astype(str).str.strip().replace({"TRBV20": "TRBV20-1", "TRBV3": "TRBV3-1"})
    d["cdr3b"] = d.cdr3b.astype(str).str.strip()
    d["Specificity"] = d.Specificity.astype(str).str.strip()
    d["Epitope"] = d.Epitope.apply(fix_epitope)
    d["Restriction"] = (d.Restriction.astype(str).str.strip()
                        .replace({"HLADR/DQ": "HLA-DR/DQ"}))
    return d


def fix_epitope(v):
    """Excel reads the epitope '1-15' as a date; everything else is one or more ranges."""
    if pd.isna(v):
        return ""
    if hasattr(v, "year"):
        return "1-15"
    return str(v).strip()


def epitope_ranges(s):
    return [(int(a), int(b)) for a, b in re.findall(r"(\d+)\s*-\s*(\d+)", str(s))]


def loci_of(restriction):
    r = str(restriction).upper()
    out = [l for l in ("DR", "DQ", "DP") if "HLA-" + l in r or "/" + l in r]
    return out or (["DR", "DQ", "DP"] if "N.D" in r else [])


# ---------------------------------------------------------------- NetMHCIIpan
def run_net(allele_files):
    PEP.mkdir(parents=True, exist_ok=True)
    for _, _, o in allele_files:  # an "ERROR: Could not find allele" file must not be cached
        if o.exists() and o.stat().st_size < 4000:
            o.unlink()
    todo = [(a, p, o) for a, p, o in allele_files if not (o.exists() and o.stat().st_size > 0)]
    log(f"NetMHCIIpan: {len(allele_files)} allele x protein runs, {len(todo)} to do")
    for i, (a, p, o) in enumerate(todo, 1):
        with open(o, "w") as fh:
            r = subprocess.run([NET, "-f", str(FA / f"{p}.fasta"), "-a", a,
                                "-length", "15", "-BA"],
                               stdout=fh, stderr=subprocess.PIPE, text=True)
        bad = o.stat().st_size == 0 or open(o).read(200).startswith("ERROR")
        if r.returncode != 0 or bad:
            log(f"  FAILED {a} {p}: {r.stderr.strip()[:200]}")
            o.unlink(missing_ok=True)
        if i % 20 == 0:
            log(f"  {i}/{len(todo)}")


NUMCOL = re.compile(r"^\s*\d+\s+\S+")


def parse_net(path, allele, protein):
    """Column order differs with/without -BA, so the header line decides the indices."""
    idx, rows = None, []
    for line in open(path):
        f = line.split()
        if f[:2] == ["Pos", "MHC"]:
            idx = {name: i for i, name in enumerate(f)}
            continue
        if idx is None or not NUMCOL.match(line) or "---" in line:
            continue
        try:
            rows.append({
                "net_allele": allele, "protein": protein,
                "pos": int(f[idx["Pos"]]), "peptide": f[idx["Peptide"]],
                "core": f[idx["Core"]], "rank_EL": float(f[idx["%Rank_EL"]]),
                "rank_BA": float(f[idx["%Rank_BA"]]) if "%Rank_BA" in idx else float("nan"),
                "affinity_nM": float(f[idx["Affinity(nM)"]]) if "Affinity(nM)" in idx else float("nan")})
        except (ValueError, IndexError, KeyError):
            continue
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- stitchr
def j_terminal():
    p = next(ENV.glob("lib/python*/site-packages/Data/HUMAN/J-region-motifs.tsv"))
    d = pd.read_csv(p, sep="\t")
    col = [c for c in d.columns if "gene" in c.lower()][0]
    res = [c for c in d.columns if c != col][-1]
    return dict(zip(d[col].astype(str), d[res].astype(str).str[-1]))


def stitch(cand):
    tin = cand[["tcr_name", "v_gene_a", "j_gene_a", "cdr3_a", "v_b", "j_gene_b", "cdr3_b_aa"]].copy()
    tin.columns = ["TCR_name", "TRAV", "TRAJ", "TRA_CDR3", "TRBV", "TRBJ", "TRB_CDR3"]
    for c in ["TRAC", "TRBC", "TRA_leader", "TRB_leader", "Linker", "Link_order",
              "TRA_5_prime_seq", "TRA_3_prime_seq", "TRB_5_prime_seq", "TRB_3_prime_seq"]:
        tin[c] = ""
    req = ["TRAV", "TRAJ", "TRA_CDR3", "TRBV", "TRBJ", "TRB_CDR3"]
    ok = ~tin[req].astype(str).isin(["", "None", "nan", "NaN"]).any(axis=1)
    tin = tin[ok]
    fi, fo = OUT / "thimble_in.tsv", OUT / "thimble_out.tsv"
    tin.to_csv(fi, sep="\t", index=False)
    log(f"thimble: {len(tin)} TCRs with both chains")
    env = dict(os.environ, PATH=f"{ENV}/bin:" + os.environ["PATH"])
    env.pop("LD_LIBRARY_PATH", None)
    r = subprocess.run([str(ENV / "bin" / "thimble"), "-i", str(fi), "-o", str(fo), "-r", "AB"],
                       capture_output=True, text=True, env=env)
    log(r.stdout.strip()[-500:] or r.stderr.strip()[-500:])
    return pd.read_csv(fo, sep="\t") if fo.exists() else pd.DataFrame()


# ---------------------------------------------------------------- figure
def figure(st, peps, pred):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    fig = plt.figure(figsize=(12.5, 8.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.25], hspace=0.45, wspace=0.3)

    # A: what happens to the 46 candidates
    ax = fig.add_subplot(gs[0, 0])
    order = ["testable", "no predicted binder on the donor's own allele",
             "donor not HLA-typed", "GBS epitope not mapped"]
    vc = st.status.value_counts().reindex(order).fillna(0)
    cols = ["#2f7d4f", "#9aa0a6", "#c9a227", "#b0b0b0"]
    ax.barh(range(len(vc))[::-1], vc.values, color=cols, height=0.62)
    ax.set_yticks(range(len(vc))[::-1])
    ax.set_yticklabels([t.replace("no predicted binder on the donor's own allele",
                                  "no binder on donor's allele") for t in vc.index], fontsize=9)
    for i, v in zip(range(len(vc))[::-1], vc.values):
        ax.text(v + 0.4, i, int(v), va="center", fontsize=9)
    ax.set_xlabel("candidates (of 46)")
    ax.set_title("A  paired 10x clonotypes within tcrdist 12\nof a GBS myelin-specific beta chain",
                 fontsize=10, loc="left")
    ax.spines[["top", "right"]].set_visible(False)

    # B: epitope 15-mers on the inferred restricting allele
    ax = fig.add_subplot(gs[0, 1])
    sub = peps[peps.tcr_name.isin(st.index[st.status == "testable"])].copy()
    names = (sub.sort_values("rank_EL").drop_duplicates("tcr_name").tcr_name.tolist())
    ypos = {n: i for i, n in enumerate(names[::-1])}
    for _, r in sub.iterrows():
        c = "#2f7d4f" if r.rank_EL <= 1 else ("#c9a227" if r.rank_EL <= 5 else "#d0d0d0")
        ax.scatter(r.rank_EL, ypos[r.tcr_name], s=34, color=c,
                   edgecolor="white", linewidth=0.4, zorder=3)
    ax.axvline(1, color="#2f7d4f", ls="--", lw=0.8)
    ax.axvline(5, color="#c9a227", ls="--", lw=0.8)
    ax.set_xscale("log")
    ax.set_yticks(list(ypos.values()))
    ax.set_yticklabels([f"{n.split('_')[2]}  {st.loc[n, 'cdr3_b_aa']}\n"
                        f"{st.loc[n, 'gbs_specificity']} {st.loc[n, 'gbs_epitope']}"
                        for n in ypos], fontsize=7.5)
    ax.set_xlabel("NetMHCIIpan 4.2 %Rank_EL\n(15-mers sharing >=12 aa with the GBS epitope)",
                  fontsize=9)
    ax.set_title("B  predicted binding on the donor's own allele\nat the GBS-annotated locus",
                 fontsize=10, loc="left")
    ax.spines[["top", "right"]].set_visible(False)

    # C: binding profile along the antigen for the three best candidates
    best = (peps.sort_values("rank_EL").drop_duplicates("tcr_name").head(2))
    for k, (_, r) in enumerate(best.iterrows()):
        ax = fig.add_subplot(gs[1, k])
        pr = pred[(pred.net_allele == r.net_allele) & (pred.protein == r.protein)].sort_values("pos")
        ax.plot(pr.pos + 7, pr.rank_EL, color="#4a4a4a", lw=0.9)
        lo, hi = (int(x) for x in r.epitope.split("-"))
        ax.axvspan(lo, hi, color="#2f7d4f", alpha=0.18, label=f"GBS epitope {r.epitope}")
        ax.scatter([r.pep_pos + 7], [r.rank_EL], color="#2f7d4f", zorder=4, s=40)
        ax.set_yscale("log")
        ax.invert_yaxis()
        ax.axhline(1, color="#2f7d4f", ls="--", lw=0.8)
        ax.axhline(5, color="#c9a227", ls="--", lw=0.8)
        ax.set_xlabel(f"{r.protein} residue")
        ax.set_ylabel("%Rank_EL")
        ax.set_title(f"{'C' if k == 0 else 'D'}  {r.donor} {r.cdr3_b_aa}  {r.allele}",
                     fontsize=10, loc="left")
        ax.legend(fontsize=8, frameon=False)
        ax.spines[["top", "right"]].set_visible(False)

    fig.suptitle("GBS myelin-matched paired TCRs in the 10x cohort: inferred class II restriction "
                 "and predicted peptides", fontsize=11.5, x=0.01, ha="left")
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig_paired10x_hla_peptides.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)
    log(f"figure -> {OUT}/fig_paired10x_hla_peptides.png")


# ---------------------------------------------------------------- main
def main():
    meta = load_donors()
    don, cls2 = genotype_table(meta)
    don.to_csv(OUT / "donor_hla.csv", index=False)
    log(f"donors with a class II genotype: {len(don)}")

    cand = pd.read_csv(OUT / "gbs_matches_within12.csv")
    cand["library"] = cand.samples.astype(str).str.split(";").str[0]
    cand["donor"] = [donor_of_library(l, meta) for l in cand.library]
    cand["tcr_name"] = [f"c10x_{i:03d}_{d}" for i, d in enumerate(cand.donor.fillna("NA"), 1)]
    log(f"candidates: {len(cand)}  donors: {cand.donor.nunique()}  "
        f"with genotype: {cand.donor.isin(don.donor).sum()}")

    # --- GBS annotation of the matched reference clone
    gbs = load_gbs()
    ann = (gbs.groupby(["TRBV", "cdr3b"])
              .agg(gbs_specificity=("Specificity", lambda s: ";".join(sorted(set(s)))),
                   gbs_epitope=("Epitope", lambda s: ";".join(sorted({x for x in s if x and x != "N.D."}))),
                   gbs_restriction=("Restriction", lambda s: ";".join(sorted({x for x in s if x != "N.D."}))),
                   gbs_n_clones=("clone_no", "size"))
              .reset_index())
    cand = cand.merge(ann, left_on=["ref_v_b", "ref_cdr3_b_aa"], right_on=["TRBV", "cdr3b"], how="left")
    log(f"annotated from ST2: {cand.gbs_specificity.notna().sum()}/{len(cand)}")

    # --- inferred restricting molecules
    dmap = don.set_index("donor")
    rows = []
    for _, c in cand.iterrows():
        loci = loci_of(c.gbs_restriction if isinstance(c.gbs_restriction, str) and c.gbs_restriction
                       else "N.D.")
        nd = not (isinstance(c.gbs_restriction, str) and c.gbs_restriction)
        if c.donor not in dmap.index:
            rows.append({**c.to_dict(), "locus": ";".join(loci), "restriction_nd": nd,
                         "allele": None, "net_allele": None, "hla_status": "donor not typed"})
            continue
        g = dmap.loc[c.donor]
        for locus in loci:
            als = alleles_at_locus(g, locus)
            if not als:
                rows.append({**c.to_dict(), "locus": locus, "restriction_nd": nd, "allele": None,
                             "net_allele": None, "hla_status": f"{locus} not typed"})
            for pretty, net in als:
                rows.append({**c.to_dict(), "locus": locus, "restriction_nd": nd,
                             "allele": pretty, "net_allele": net, "hla_status": "ok"})
    chla = pd.DataFrame(rows)
    chla.to_csv(OUT / "candidate_hla.csv", index=False)
    log(f"candidate x molecule rows: {len(chla)}  unique alleles: {chla.net_allele.nunique()}")

    # --- NetMHCIIpan over every allele these donors carry
    needed = sorted(chla.net_allele.dropna().unique())
    jobs = [(a, p, PEP / f"{a}__{p}.txt") for a in needed for p in PROT.values()]
    run_net(jobs)
    pred = pd.concat([parse_net(o, a, p) for a, p, o in jobs if o.exists()], ignore_index=True)
    log(f"predictions: {len(pred):,} rows, {pred.net_allele.nunique()} alleles")
    best = (pred.sort_values("rank_EL").groupby(["net_allele", "protein"], as_index=False).head(3))
    best.to_csv(OUT / "protein_best_binders.csv", index=False)

    # --- score the annotated epitope on the inferred molecule
    pep_rows = []
    for _, c in chla[chla.net_allele.notna()].iterrows():
        # "P0-CMV"/"CMV-P0/P2" mean the clone responds to the myelin antigen and to CMV
        spec = [t for t in re.split(r"[;/\-]", str(c.gbs_specificity)) if t in PROT]
        spec = list(dict.fromkeys(spec))
        rngs = epitope_ranges(c.gbs_epitope)
        if not spec or not rngs:
            continue
        for s in spec:
            prot = PROT[s]
            sub = pred[(pred.net_allele == c.net_allele) & (pred.protein == prot)]
            for lo, hi in rngs:
                for _, p in sub.iterrows():
                    s0, s1 = p.pos, p.pos + len(p.peptide) - 1  # NetMHCIIpan pos is 1-based
                    ov = min(s1, hi) - max(s0, lo) + 1
                    if ov < 12:
                        continue
                    pep_rows.append({
                        "tcr_name": c.tcr_name, "donor": c.donor, "cdr3_b_aa": c.cdr3_b_aa,
                        "v_b": c.v_b, "cdr3_a": c.cdr3_a, "v_gene_a": c.v_gene_a,
                        "dist": c.dist, "ref_cdr3_b_aa": c.ref_cdr3_b_aa, "ref_v_b": c.ref_v_b,
                        "antigen": s, "protein": prot, "epitope": f"{lo}-{hi}",
                        "locus": c.locus, "restriction_nd": c.restriction_nd,
                        "gbs_restriction": c.gbs_restriction, "allele": c.allele,
                        "net_allele": c.net_allele, "peptide": p.peptide, "pep_pos": p.pos,
                        "core": p.core, "overlap_aa": ov,
                        "rank_EL": p.rank_EL, "rank_BA": p.rank_BA,
                        "affinity_nM": p.affinity_nM,
                        "bind": "strong" if p.rank_EL <= 1 else ("weak" if p.rank_EL <= 5 else "-")})
    peps = pd.DataFrame(pep_rows).sort_values(["tcr_name", "rank_EL"])
    peps.to_csv(OUT / "candidate_peptides.csv", index=False)
    log(f"epitope 15-mers (>=12 aa overlap): {len(peps):,} rows, "
        f"{peps.tcr_name.nunique()} candidates, "
        f"strong {int((peps.bind == 'strong').sum())}, weak {int((peps.bind == 'weak').sum())}")

    # --- full-length chains
    th = stitch(cand)
    if len(th):
        th = th.rename(columns={"TCR_name": "tcr_name"})
        keep = [c for c in ["tcr_name", "TRA_nt", "TRB_nt", "TRA_aa", "TRB_aa", "Warnings/Errors"]
                if c in th.columns]
        th = th[keep]
        log(f"stitched: {th.TRA_aa.notna().sum()} TRA, {th.TRB_aa.notna().sum()} TRB")
        peps = peps.merge(th, on="tcr_name", how="left")

    short = peps[(peps.bind != "-") & peps.get("TRA_aa", pd.Series(dtype=object)).notna()] \
        if "TRA_aa" in peps.columns else peps[peps.bind != "-"]
    short.to_csv(OUT / "af3_shortlist.csv", index=False)
    log(f"AF3 shortlist: {len(short)} TCR-peptide-MHC rows, {short.tcr_name.nunique()} TCRs")

    # --- why each candidate is or is not testable
    one = chla.drop_duplicates("tcr_name").set_index("tcr_name")
    best_pep = (peps.sort_values("rank_EL").drop_duplicates("tcr_name")
                .set_index("tcr_name")[["allele", "peptide", "core", "rank_EL",
                                        "affinity_nM", "bind", "epitope", "antigen"]])
    st = pd.DataFrame(index=one.index)
    st["donor"] = one.donor
    st["v_b"], st["cdr3_b_aa"] = one.v_b, one.cdr3_b_aa
    st["v_gene_a"], st["cdr3_a"] = one.v_gene_a, one.cdr3_a
    st["dist"] = one.dist
    st["ref_cdr3_b_aa"], st["gbs_specificity"] = one.ref_cdr3_b_aa, one.gbs_specificity
    st["gbs_epitope"], st["gbs_restriction"] = one.gbs_epitope, one.gbs_restriction
    st["donor_typed"] = one.hla_status.eq("ok")
    st["epitope_annotated"] = one.gbs_epitope.fillna("").astype(str).apply(
        lambda x: bool(re.findall(r"\d+\s*-\s*\d+", x)))
    st["inferred_alleles"] = (chla[chla.allele.notna()].groupby("tcr_name")
                              .allele.apply(lambda s: ";".join(sorted(set(s)))))
    st = st.join(best_pep.add_prefix("best_"))
    st["status"] = [
        "testable" if r.best_bind in ("strong", "weak") else
        ("no predicted binder on the donor's own allele" if pd.notna(r.best_bind) else
         ("GBS epitope not mapped" if not r.epitope_annotated else
          "donor not HLA-typed" if not r.donor_typed else "no prediction"))
        for r in st.itertuples()]
    st.reset_index().to_csv(OUT / "candidate_status.csv", index=False)
    log("status of all 46 candidates:")
    print(st.status.value_counts().to_string(), flush=True)

    figure(st, peps, pred)


if __name__ == "__main__":
    main()
