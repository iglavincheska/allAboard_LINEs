#!/usr/bin/env python3
"""Genes at the new IPO323 TE insertions (Supplementary Table 9), and every new TE insertion and every new SNP of every
IPO323 sample with its gene context (Supplementary Table X: SNPs; Supplementary Table X+1: TE insertions).

Insertions  unique new TE insertions of IPO323 WT (TE_01: local/out/TE/05.T27_TE_unique_IPO323_WT.tsv; pbsv / TrEMOLO,
            T27 populations + single colonies; the set of Supp Tables S4 / S7 and Fig 4a).
Frequency   per call (TE_01 05.T27_TE_calls_IPO323_WT.tsv -> 05.T27_TE_pop_vs_SC_calls.tsv by sample + position, else
            05.T27_TE_freq.tsv by sample + svid): % of reads supporting the insertion (pbsv VAF, TrEMOLO freq for
            TrEMOLO-only calls). Per insertion: frequency in each population and single colony, maximum population
            frequency, minimum single-colony frequency (a clonal colony should be ~100 %; low values = support from
            a minority of reads). Shared = found_in "pop + SC" (TE_01 clustering of pop and SC calls).
Genes       GENE_01 classify(): every gene with the site inside it, <= 5 kb upstream or <= 3 kb downstream (strand-aware),
            position (up <= 1 kb, up 1-3 kb, up 3-5 kb, 5'UTR, CDS, intron, 3'UTR, down <= 1 kb, down 1-3 kb), class as
            in Fig 4 (5' end = up <= 3 kb + 5'UTR, inside = CDS + intron, 3' side = 3'UTR + down <= 3 kb, far upstream =
            up 3-5 kb), distance to the gene (0 inside). One row per insertion x gene. Product = GFF mRNA product.
Expression  GENE_01 GENE_all_genes.tsv: TPM in the WT parent, WT R3 SC2, +dim2 parent, +dim2 R2 SC1 (RNA_06 counts),
            log2FC / padj WT R3 SC2 vs WT parent and +dim2 R2 SC1 vs +dim2 parent (DESeq2, ashr; genes below the CPM
            filter have no tested log2FC), robust z; ChIP change evolved - parent (CHIP_11, genome z) for WT and +dim2.
            Filled for every row; only the rows of insertions carried by WT R3 SC2 (in_R3_SC2) have the insertion in the
            RNA-seq / ChIP line, the +dim2 values are the no-insertion comparison.
Per sample  (same format for both)
            TE   every TE call x sample of TE_01 (05.T27_TE_calls_IPO323_WT.tsv: IPO323 WT populations + single
                 colonies; the IPO323 +dim2 lines have no TE call) with caller, family, read frequency (as above)
            SNP  every SNP x sample of IPO323 (PART1 SNP_01 SNP_annotated.tsv: both genotypes, populations + single
                 colonies; ref / alt, AF, reads, sharing, class, context, in_TE)
            + gene context of the site (GENE_01 classify(), as above): genes = every gene within reach as
              gene:position:distance; gene_class = the highest-priority class (inside > 5' end > 3' side > far upstream,
              "intergenic" if none); closest gene and its product.
Outputs     local/out/GENE/GENE_insertion_gene_table.tsv    insertion x gene (Supp Table 9)
            local/out/GENE/GENE_insertion_sites_table.tsv   per insertion: frequencies, samples, number of genes
            local/out/GENE/GENE_TE_calls_per_sample.tsv     TE insertion x sample + gene context
            local/out/GENE/GENE_SNPs_per_sample.tsv         SNP x sample + gene context
Run (PART4, after GENE_01):  python /Users/iglavinchesk/WP2/FINAL/local/GENE_02_insertion_gene_table.py
"""
import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import GENE_01_matched_effects as G1

LOCAL_OUT = G1.LOCAL_OUT
TE = os.path.join(LOCAL_OUT, "TE")
OUT = os.path.join(LOCAL_OUT, "GENE")
SC2_TAG = "R3_SC2"


def short(s):
    """1_IPO323-WT_18C_T27_R2 -> pop R2; 1_IPO323-WT_18C_R3_SC2 -> R3 SC2"""
    p = s.split("_")
    return f"pop {p[-1]}" if "T27" in p else f"{p[-2]} {p[-1]}"


def insertion_table():
    u = pd.read_csv(os.path.join(TE, "05.T27_TE_unique_IPO323_WT.tsv"), sep="\t", dtype={"chrom": str})
    c = pd.read_csv(os.path.join(TE, "05.T27_TE_calls_IPO323_WT.tsv"), sep="\t", dtype={"chrom": str})
    pv = pd.read_csv(os.path.join(TE, "05.T27_TE_pop_vs_SC_calls.tsv"), sep="\t", dtype={"chrom": str})
    fq = pd.read_csv(os.path.join(TE, "05.T27_TE_freq.tsv"), sep="\t")
    pv = pv.drop_duplicates(["sample", "chrom", "pos"])
    c = c.merge(pv[["sample", "chrom", "pos", "freq_pct", "reads"]],
                on=["sample", "chrom", "pos"], how="left")
    fb = fq.drop_duplicates(["sample", "svid"]).set_index(["sample", "svid"]).freq_pct
    miss = c.freq_pct.isna()
    c.loc[miss, "freq_pct"] = [fb.get((s, v), np.nan) for s, v in zip(c.loc[miss, "sample"], c.loc[miss, "svid"])]
    rows = []
    for cl, x in c.groupby("cluster"):
        pop, sc = x[x.sample_type == "pop"], x[x.sample_type == "SC"]
        pf = pop.groupby("sample").freq_pct.max()
        rows.append({"cluster": cl,
                     "populations": ", ".join(short(s) for s in sorted(pop["sample"].unique())),
                     "pop_freq_pct": "; ".join(f"{short(s)} {v:.1f}" for s, v in pf.items() if pd.notna(v)),
                     "pop_freq_max_pct": pf.max() if len(pf) else np.nan,
                     "single_colonies": ", ".join(short(s) for s in sorted(sc["sample"].unique())),
                     "SC_freq_pct": "; ".join(f"{short(s)} {v:.1f}" for s, v in
                                              sc.groupby("sample").freq_pct.max().items() if pd.notna(v)),
                     "SC_freq_min_pct": sc.freq_pct.min() if len(sc) else np.nan})
    I = u.merge(pd.DataFrame(rows), on="cluster", how="left")
    I["in_R3_SC2"] = I.samples.str.contains(SC2_TAG)
    s2 = os.path.join(OUT, "GENE_SC2_insertion_sites.tsv")
    if os.path.exists(s2):
        S = pd.read_csv(s2, sep="\t", dtype={"chrom": str}).set_index("cluster")
        I["in_SC2_assembly"] = I.cluster.map(S.in_SC2_assembly)
    return I


def gene_context(genes, feats, chroms, poss):
    """per site: all genes within reach (gene:position:distance), highest-priority class, closest gene + product"""
    prio = {c: i for i, c in enumerate(G1.CLASSES)}
    out = []
    for c, p in zip(chroms, poss):
        h = G1.classify(genes, feats, c, int(p))
        if not h:
            out.append(("", "intergenic", "", "", np.nan))
            continue
        best = min(h, key=lambda x: (prio[G1.POS2CLASS[x[1]]], x[2]))
        out.append(("; ".join(f"{g}:{q}:{d}" for g, q, d in sorted(h, key=lambda x: x[2])), G1.POS2CLASS[best[1]],
                    best[0], genes.at[best[0], "product"], best[2]))
    return pd.DataFrame(out, columns=["genes_within_reach", "gene_class", "gene", "gene_product",
                                    "gene_distance_bp"])


def per_sample_tables(genes, feats):
    c = pd.read_csv(os.path.join(TE, "05.T27_TE_calls_IPO323_WT.tsv"), sep="\t", dtype={"chrom": str})
    pv = pd.read_csv(os.path.join(TE, "05.T27_TE_pop_vs_SC_calls.tsv"), sep="\t", dtype={"chrom": str}) \
        .drop_duplicates(["sample", "chrom", "pos"])
    fq = pd.read_csv(os.path.join(TE, "05.T27_TE_freq.tsv"), sep="\t").drop_duplicates(["sample", "svid"]) \
        .set_index(["sample", "svid"]).freq_pct
    c = c.merge(pv[["sample", "chrom", "pos", "freq_pct", "reads"]], on=["sample", "chrom", "pos"], how="left")
    miss = c.freq_pct.isna()
    c.loc[miss, "freq_pct"] = [fq.get((a, b), np.nan) for a, b in zip(c.loc[miss, "sample"], c.loc[miss, "svid"])]
    c.insert(0, "genotype", "WT")
    c = pd.concat([c.reset_index(drop=True), gene_context(genes, feats, c.chrom, c.pos)], axis=1)
    c = c.sort_values(["sample_type", "sample", "chrom", "pos"])
    c.to_csv(os.path.join(OUT, "GENE_TE_calls_per_sample.tsv"), sep="\t", index=False, float_format="%.4g")
    s = pd.read_csv(G1.SNPS, sep="\t", dtype={"chrom": str}, low_memory=False)
    s = s[s.strain == "IPO323"].reset_index(drop=True)
    s = pd.concat([s, gene_context(genes, feats, s.chrom, s.pos)], axis=1).sort_values(["genotype", "type", "sample",
                                                                                          "chrom", "pos"])
    s.to_csv(os.path.join(OUT, "GENE_SNPs_per_sample.tsv"), sep="\t", index=False, float_format="%.4g")
    for lab, d in (("TE calls", c), ("SNPs", s)):
        print(f"{lab} per sample: {len(d)} rows, {d['sample'].nunique()} samples; class: "
              + ", ".join(f"{k} {v}" for k, v in d["gene_class"].value_counts().items()))


def main():
    I = insertion_table()
    genes, feats = G1.read_genes()
    A = pd.read_csv(os.path.join(OUT, "GENE_all_genes.tsv"), sep="\t", low_memory=False).set_index("gene")
    rows = []
    for r in I.itertuples():
        for gid, pos, dd in G1.classify(genes, feats, r.chrom, r.pos):
            rows.append({"cluster": r.cluster, "gene": gid, "position": pos, "class": G1.POS2CLASS[pos],
                         "distance_bp": int(dd)})
    T = pd.DataFrame(rows)
    T = I[["cluster", "chrom", "pos", "fam_label", "callers", "found_in", "populations", "pop_freq_pct",
           "pop_freq_max_pct", "single_colonies", "SC_freq_pct", "SC_freq_min_pct", "in_R3_SC2"]
          + (["in_SC2_assembly"] if "in_SC2_assembly" in I else [])].merge(T, on="cluster", how="inner")
    for c in ["strand", "compartment", "product"]:
        T[c] = T.gene.map(genes[c])
    keep = ["TPM_IPO323_WT_parent", "TPM_IPO323_WT_18C_R3_SC2", "TPM_IPO323_dim2_parent", "TPM_IPO323_dim2_18C_R2_SC1",
            "cpm_expressed_WT", "log2FC_WT_all", "padj_WT", "z_WT", "cpm_expressed_+dim2", "log2FC_+dim2_all",
            "padj_+dim2", "z_+dim2", "in_novel_DUP_DEL_WT"] + [c for c in A.columns if c.startswith("chip_delta_")]
    for c in keep:
        if c in A:
            T[c] = T.gene.map(A[c])
    T["prio"] = T["class"].map({k: i for i, k in enumerate(G1.CLASSES)})
    T = T.sort_values(["in_R3_SC2", "prio", "distance_bp", "chrom", "pos"], ascending=[False, True, True, True, True]) \
        .drop(columns="prio")
    T.to_csv(os.path.join(OUT, "GENE_insertion_gene_table.tsv"), sep="\t", index=False, float_format="%.5g")
    per_sample_tables(genes, feats)
    I["n_genes"] = I.cluster.map(T.groupby("cluster").gene.nunique()).fillna(0).astype(int)
    I.to_csv(os.path.join(OUT, "GENE_insertion_sites_table.tsv"), sep="\t", index=False, float_format="%.5g")
    print(f"{len(I)} insertions, {int((I.n_genes > 0).sum())} with >= 1 gene; {len(T)} insertion x gene rows, "
          f"{T.gene.nunique()} genes; R3 SC2: {int(T.in_R3_SC2.sum())} rows")
    print(T.groupby(["in_R3_SC2", "class"]).size().unstack(0).to_string())
    sc = I[I.single_colonies.fillna("") != ""]
    print(f"SC insertions: {len(sc)}; with an SC frequency < 50 %: {int((sc.SC_freq_min_pct < 50).sum())} "
          f"(R3 SC2: {int(((sc.SC_freq_min_pct < 50) & sc.in_R3_SC2).sum())} of {int(sc.in_R3_SC2.sum())})")
    print(f"insertions without a frequency: {int(I.pop_freq_max_pct.isna().sum() - (I.populations == '').sum())} "
          f"(population calls)")


if __name__ == "__main__":
    main()
