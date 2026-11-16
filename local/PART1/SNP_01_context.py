#!/usr/bin/env python3
"""Evolved lines: substitution class, sequence context and TE overlap of the new SNPs (v2 SNP calls).

Inputs (HPC PacBio pipeline v2, data/09_PacBio/FINAL):
  final_snps_all.tsv     every new SNP per evolved sample (Mutect2 PASS + read-count criteria; see methods)
  pacbio_samples.tsv     all samples (type: population / single colony / parents), incl. samples without SNPs
  pacbio_strains.tsv     reference (WT-parent assembly) and excluded regions per strain
  WT-parent assemblies   data/00_genomes/post_evol_assemblies/ragtag/<strain>_WT_parent.clean.fasta
  Earl Grey TEs          lib5mc.ANNOTATIONS (filteredRepeats.gff; simple / low-complexity / RNA classes excluded)

Definitions
  class        C>T/G>A (ts_CT_GA), T>C/A>G (ts_TC_AG), transversion (tv)
  context      for C>T/G>A: the mutated C read on its own strand (G>A = C>T on the minus strand);
               3' context CpN = base 3' of the C; trinucleotide = 5'-N C N-3'
  expected     genome-wide fraction of C sites (both strands = C on + and G on +) in each context, over the
               nuclear chromosomes minus the excluded regions of pacbio_strains.tsv
  TE overlap   SNP inside an Earl Grey TE; expected = fraction of C/G bases of the genome inside TEs
  obs/exp      (k / n) / expected fraction; two-sided binomial test, k of n C>T/G>A SNPs in that context
  Every SNP of a sample is counted (shared SNPs appear in each sample that carries them).

Outputs (local/out):
  SNP_annotated.tsv                every SNP x sample with class, 3' context, trinucleotide, in_TE
  SNP_per_sample_classes.tsv       every evolved sample (also those with 0 SNPs): n per class
  SNP_context_per_sample.tsv       sample x 3' context (CpA/CpC/CpG/CpT): n, %, expected %, obs/exp, p
  SNP_trinuc_per_sample.tsv        sample x 16 trinucleotides: n, %, expected %, obs/exp, p
  SNP_TE_per_sample.tsv            sample: n C>T/G>A, n in TEs, %, expected %, obs/exp, p
  SNP_expected_context.tsv         strain: expected fractions (3' context, trinucleotide, C/G in TEs)
Run: python SNP_01_context.py      (~2-4 min; reads four assemblies)
"""
import os
import re
import numpy as np
import pandas as pd
from scipy.stats import binomtest
import lib5mc as L

PB = f"{L.WP2}/data/09_PacBio/FINAL"
IN_SNPS = f"{PB}/final_snps_all.tsv"
IN_SAMPLES = f"{PB}/pacbio_samples.tsv"
IN_STRAINS = f"{PB}/pacbio_strains.tsv"
FASTA = f"{L.WP2}/data/00_genomes/post_evol_assemblies/ragtag/{{ref}}"
EVOLVED_TYPES = {"population", "single colony"}
TE_EXCLUDE = {"Simple_repeat", "Low_complexity", "Satellite", "rRNA", "tRNA", "snRNA", "scRNA", "srpRNA",
              "RNA", "ARTEFACT"}
CONTEXTS = ["CpA", "CpC", "CpG", "CpT"]
TRINUCS = [f"{a}C{b}" for b in "ACGT" for a in "ACGT"]          # grouped by 3' base
COMP = str.maketrans("ACGTN", "TGCAN")
OUT = {k: os.path.join(L.LOCAL_OUT, f"SNP_{k}.tsv") for k in
       ("annotated", "per_sample_classes", "context_per_sample", "trinuc_per_sample", "TE_per_sample",
        "expected_context")}


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf).upper()
    return seqs


def excluded_regions(text):
    """'chr:start-end;chr:start-end' (1-based, inclusive) -> {chrom: [(s0, e)]}; whole chrom if no range."""
    out = {}
    for item in str(text).split(";"):
        item = item.strip()
        if not item or item == "nan":
            continue
        m = re.match(r"^(.+):(\d+)-(\d+)$", item)
        if m:
            out.setdefault(m.group(1), []).append((int(m.group(2)) - 1, int(m.group(3))))
        else:
            out.setdefault(item, []).append((0, None))
    return out


def nuclear_mask(seqs, excl):
    """Boolean mask per chromosome: True = analysed (nuclear, not excluded)."""
    masks = {}
    for c, s in seqs.items():
        m = np.ones(len(s), bool)
        if c == "mt" or c.endswith(".mt") or c.endswith("_mt"):
            m[:] = False
        for a, b in excl.get(c, []):
            m[a:(len(s) if b is None else b)] = False
        masks[c] = m
    return masks


def te_mask(seqs, gff):
    masks = {c: np.zeros(len(s), bool) for c, s in seqs.items()}
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] not in masks:
                continue
            cls = f[2]
            if cls in TE_EXCLUDE or cls.split("/")[0] in TE_EXCLUDE:
                continue
            masks[f[0]][int(f[3]) - 1:int(f[4])] = True
    return masks


def expected_context(seqs, nuc, tem):
    """Counts of C sites (both strands) per 3' context and trinucleotide; C/G bases inside TEs."""
    code = {b: i for i, b in enumerate("ACGT")}
    lut = np.full(256, 4, np.int8)
    for b, i in code.items():
        lut[ord(b)] = i
    tri = np.zeros((5, 5), np.int64)          # [5' base, 3' base] of a C, on the C's strand
    cg_all = cg_te = 0
    for c, s in seqs.items():
        a = lut[np.frombuffer(s.encode(), np.uint8)]
        m = nuc[c]
        if len(a) < 3:
            continue
        mid, left, right, keep = a[1:-1], a[:-2], a[2:], m[1:-1]
        isC = (mid == 1) & keep
        isG = (mid == 2) & keep
        np.add.at(tri, (left[isC], right[isC]), 1)
        comp = np.array([3, 2, 1, 0, 4], np.int8)       # complement of A,C,G,T,N
        np.add.at(tri, (comp[right[isG]], comp[left[isG]]), 1)   # C on minus strand
        cgm = ((a == 1) | (a == 2)) & m
        cg_all += int(cgm.sum())
        cg_te += int((cgm & tem[c]).sum())
    t4 = tri[:4, :4].astype(float)
    tri_frac = {f"{'ACGT'[i]}C{'ACGT'[j]}": t4[i, j] / t4.sum() for i in range(4) for j in range(4)}
    ctx_frac = {f"Cp{'ACGT'[j]}": t4[:, j].sum() / t4.sum() for j in range(4)}
    return ctx_frac, tri_frac, cg_te / cg_all


def classify(ref, alt):
    if (ref, alt) in {("C", "T"), ("G", "A")}:
        return "ts_CT_GA"
    if (ref, alt) in {("T", "C"), ("A", "G")}:
        return "ts_TC_AG"
    return "tv"


def snp_trinuc(seq, p0, ref):
    if p0 < 1 or p0 + 1 >= len(seq) or seq[p0] != ref:
        return ""
    t = seq[p0 - 1:p0 + 2]
    return t if ref == "C" else revcomp(t)


def obs_exp_row(k, n, e):
    if n == 0:
        return {"n": k, "pct": np.nan, "exp_pct": 100 * e, "OE": np.nan, "p": np.nan}
    return {"n": k, "pct": 100 * k / n, "exp_pct": 100 * e, "OE": (k / n) / e if e > 0 else np.nan,
            "p": binomtest(k, n, e).pvalue}


def main():
    os.makedirs(L.LOCAL_OUT, exist_ok=True)
    snps = pd.read_csv(IN_SNPS, sep="\t")
    samples = pd.read_csv(IN_SAMPLES, sep="\t")
    strains = pd.read_csv(IN_STRAINS, sep="\t").set_index("strain")
    evolved = samples[samples.type.isin(EVOLVED_TYPES)][["strain", "genotype", "dim2_status", "type", "sample"]]
    evolved = evolved.assign(replicate=evolved["sample"].str.extract(r"_(R\d)")[0])

    ann, exp_rows = [], []
    for strain in L.STRAIN_ORDER:
        seqs = read_fasta(FASTA.format(ref=strains.loc[strain, "reference_WT_ancestor"]))
        nuc = nuclear_mask(seqs, excluded_regions(strains.loc[strain, "excluded_regions"]))
        tem = te_mask(seqs, L.annot(strain, "te_gff"))
        ctx_frac, tri_frac, te_frac = expected_context(seqs, nuc, tem)
        exp_rows.append({"strain": strain, **{f"exp_{k}": v for k, v in ctx_frac.items()},
                         **{f"exp_{k}": v for k, v in tri_frac.items()}, "exp_CG_in_TE": te_frac})
        d = snps[snps.strain == strain].copy()
        d["snp_class"] = [classify(r, a) for r, a in zip(d.ref, d.alt)]
        d["trinuc"] = [snp_trinuc(seqs.get(c, ""), p - 1, r) if k == "ts_CT_GA" else ""
                       for c, p, r, k in zip(d.chrom, d.pos, d.ref, d.snp_class)]
        d["context3"] = ["Cp" + t[2] if t in TRINUCS else "" for t in d.trinuc]
        d["in_TE"] = [bool(tem[c][p - 1]) if c in tem else False for c, p in zip(d.chrom, d.pos)]
        ann.append(d)
        n_bad = int(((d.snp_class == "ts_CT_GA") & (d.trinuc == "")).sum())
        print(f"{strain}: {len(d)} SNP x sample rows; C/G in TEs {100 * te_frac:.1f}%; "
              f"C>T/G>A without resolvable context: {n_bad}")
    ann = pd.concat(ann, ignore_index=True)
    ann.to_csv(OUT["annotated"], sep="\t", index=False)
    exp = pd.DataFrame(exp_rows).set_index("strain")
    exp.reset_index().to_csv(OUT["expected_context"], sep="\t", index=False)

    cls_rows, ctx_rows, tri_rows, te_rows = [], [], [], []
    for r in evolved.itertuples(index=False):
        base = {"strain": r.strain, "genotype": r.genotype, "dim2_status": r.dim2_status, "type": r.type,
                "replicate": r.replicate, "sample": r.sample}
        d = ann[ann["sample"] == r.sample]
        cls_rows.append({**base, "n_snps": len(d), **{f"n_{c}": int((d.snp_class == c).sum())
                                                         for c in ("ts_CT_GA", "ts_TC_AG", "tv")}})
        use = d[(d.snp_class == "ts_CT_GA") & d.trinuc.isin(TRINUCS)]
        n = len(use)
        e = exp.loc[r.strain]
        for c in CONTEXTS:
            ctx_rows.append({**base, "n_CT_GA": n, "context": c,
                             **obs_exp_row(int((use.context3 == c).sum()), n, e[f"exp_{c}"])})
        for t in TRINUCS:
            tri_rows.append({**base, "n_CT_GA": n, "trinuc": t,
                             **obs_exp_row(int((use.trinuc == t).sum()), n, e[f"exp_{t}"])})
        k = int(use.in_TE.sum())
        te_rows.append({**base, "n_CT_GA": n, **{f"{kk}_in_TE": vv for kk, vv in
                                                obs_exp_row(k, n, e["exp_CG_in_TE"]).items()}})
    pd.DataFrame(cls_rows).to_csv(OUT["per_sample_classes"], sep="\t", index=False)
    pd.DataFrame(ctx_rows).to_csv(OUT["context_per_sample"], sep="\t", index=False)
    pd.DataFrame(tri_rows).to_csv(OUT["trinuc_per_sample"], sep="\t", index=False)
    pd.DataFrame(te_rows).to_csv(OUT["TE_per_sample"], sep="\t", index=False)
    with pd.option_context("display.width", 200):
        print(pd.DataFrame(cls_rows).to_string(index=False))
    for p in OUT.values():
        print("Wrote", p)


if __name__ == "__main__":
    main()
