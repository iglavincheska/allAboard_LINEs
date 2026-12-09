#!/usr/bin/env python3
"""IPO323 parents: family-level TPM from the TEcount quantification (genes + TE families).

Why    Family-level expression is quantified with TEcount, not by summing TElocal copy counts, because TElocal
       reports truncated (integer) copy counts so fractional assignments of reads shared by many near-identical
       copies are lost on summation (RNAseq methods, "Quantification"). RNA_03 gives per-copy TPM from TElocal;
       this script gives the family-level TPM that the family-level figures and tables use.

Length TEcount reports one count per family and no length, so TPM needs a length convention. The length used here
       is the MEAN length of the annotated copies of the family. The alternative (summing all copy lengths) treats
       a family as one long transcript: it puts the TE share of the transcriptome at 0.08% when TEs are 2.8-3.1%
       of the TEcount reads, and ~45x below the TElocal per-copy TPM total. Mean copy length reproduces both
       (TE total 35,013 ppm here vs 33,439 ppm from RNA_03), so it is the convention used throughout.

Input  LOCAL_OUT/RNA/deseq2_IPO323_dim2_vs_WT_parent_TEcount.tsv   (RNA_07; carries the raw per-sample counts)
       LOCAL_OUT/RNA/IPO323_TPM_features.tsv                       (RNA_03; copy lengths, groups, expressed_cpm)
Runs   after RNA_03 and RNA_07.
Output LOCAL_OUT/RNA/IPO323_TEcount_TPM.tsv
       feature, type (gene / TE), group (TE: pilot / passenger / other TEs), length (bp; TE = mean copy length),
       copies, expressed_cpm (genes, from RNA_03), TPM_<sample> x6, TPM_WT_mean, TPM_dim2_mean
       TPM is scaled over all genes + TE families of the same sample, from the "family" run only, so every row
       is on one scale; group-level values are the sum of the member families.
Run    python3 /Users/iglavinchesk/WP2/FINAL/local/RNA_05_TEcount_TPM_IPO323.py
"""
import os
import numpy as np
import pandas as pd

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
RNA = os.path.join(LOCAL_OUT, "RNA")
W = [f"IPO323_WT_parent_R{i}" for i in (1, 2, 3)]
D = [f"IPO323_dim2_parent_R{i}" for i in (1, 2, 3)]


def main():
    de = pd.read_csv(os.path.join(RNA, "deseq2_IPO323_dim2_vs_WT_parent_TEcount.tsv"), sep="\t")
    f = pd.read_csv(os.path.join(RNA, "IPO323_TPM_features.tsv"), sep="\t")

    te = f[f.type == "TE"].copy()
    te["fam"] = te.feature.str.split(":").str[2]              # TElocal id "<copy>:<copy>:<family>:TE"
    fam = te.groupby("fam").agg(length=("length", "mean"), copies=("length", "size"),
                                group=("group", lambda s: s.mode().iat[0]))
    gene = f[f.type == "gene"].set_index("feature")

    cnt = de[de.run == "family"].copy()                       # one scale for every row: the 333-family run
    S = W + D
    cnt["length"] = np.where(cnt.type.values == "gene",
                             cnt.feature.map(gene.length).values, cnt.feature.map(fam.length).values)
    miss = cnt[cnt.length.isna()]
    if len(miss):
        raise SystemExit(f"{len(miss)} features without a length, e.g. {miss.feature.head().tolist()}")
    rate = cnt[S].div(cnt.length.to_numpy() / 1000, axis=0)   # reads per kb
    tpm = rate / rate.sum() * 1e6                             # per sample, over genes + TE families

    out = pd.DataFrame({"feature": cnt.feature.values, "type": cnt.type.values,
                        "group": cnt.feature.map(fam.group).values,
                        "length": cnt.length.values, "copies": cnt.feature.map(fam.copies).values,
                        "expressed_cpm": cnt.feature.map(gene.get("expressed_cpm", pd.Series(dtype=object))).values})
    for c in S:
        out["TPM_" + c] = tpm[c].values
    out["TPM_WT_mean"] = tpm[W].mean(axis=1).values
    out["TPM_dim2_mean"] = tpm[D].mean(axis=1).values
    p = os.path.join(RNA, "IPO323_TEcount_TPM.tsv")
    out.to_csv(p, sep="\t", index=False, float_format="%.6g")
    t_ = out[out.type == "TE"]
    print(f"{(out.type == 'gene').sum()} genes, {len(t_)} TE families -> {p}")
    print(f"TE share of the transcriptome: WT {t_.TPM_WT_mean.sum() / 1e4:.2f}%, "
          f"+dim2 {t_.TPM_dim2_mean.sum() / 1e4:.2f}%")
    for g, x in t_.groupby("group"):
        print(f"  {g:12} {len(x):4d} families  TPM WT {x.TPM_WT_mean.sum():10.2f}  "
              f"+dim2 {x.TPM_dim2_mean.sum():10.2f}")


if __name__ == "__main__":
    main()
