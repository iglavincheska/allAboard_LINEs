#!/usr/bin/env python3
"""CHIP_11_genes_near_insertions.py — chromatin change of genes by distance to the new insertions of WT R3 SC2, against
genes at the same distances from the matched other-TE copies, and of every gene (Supp Fig 14 ChIP columns; GENE_01).

Genes    WT parent annotation (PART2 MAP_01 features table, type gene, unique ids); on the SC2 assembly the gene of the
         same id in the SC2 table, kept if its length is within lib_chip.LIFT_LEN_RATIO of the parent gene.
Sites    new insertions = the WT R3 SC2 calls with the inserted sequence in the SC2 assembly (lib_sc2_insertions, as
         CHIP_04; WT parent position = the empty site); matched TEs = the shared matched other-TE set (CHIP_00c).
Bins     distance from the gene edge to the nearest site: BINS (genes containing or within 250 bp of a site are left
         out); matched-TE set = genes within MAX_D of a matched TE and > MAX_D from every new insertion;
         "all genes" (bin "all") = every gene (genome-wide reference).
Values   per line and mark: mean log2(ChIP / input) over the gene bp with unique-input coverage >= MIN_INPUT_COV
         (lib_chip mask, unique reads), genome z with CHIP_01 (lib_chip.norm). WT parent on 2wtParent, WT 18C R3 SC2 on
         its own assembly (2own), +dim2 parent and +dim2 18C R2 SC1 on the WT parent assembly (2wtParent, as CHIP_04).
         Change = evolved - parent per genotype (delta_<genotype>_<mark>).
Tests    per genotype, mark and bin: genes near new insertions vs genes near matched TEs (Mann-Whitney); WT - +dim2 per
         gene near new insertions vs all genes (Mann-Whitney); BH per test family (lib_stats.bh).
Outputs  local/out/CHIP/IPO323_genes_near_insertions.tsv        gene, set, bin, distance, per line / mark z, deltas
         local/out/CHIP/IPO323_genes_near_insertions_tests.tsv  genotype, mark, bin, n, medians, P_MWU, P_BH
Run (PART4; after PART3 CHIP_00c and CHIP_01):  python /Users/iglavinchesk/WP2/FINAL/local/CHIP_11_genes_near_insertions.py
"""
import os
import sys
import numpy as np
import pandas as pd
import pyBigWig
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_chip as C            # noqa: E402
import lib_sc2_insertions       # noqa: E402
from lib_stats import bh        # noqa: E402

GENES_PAR = os.path.join(C.OUT, f"kmer_mappability_{C.WT_P}_k150.tsv")      # PART2 MAP_01
GENES_SC2 = os.path.join(C.OUT, f"kmer_mappability_{C.WT_E}_k150.tsv")
MATCHED = os.path.join(C.OUT, "IPO323_matched_otherTEs.tsv")                # PART3 CHIP_00c
MAPPING = {C.WT_P: "2wtParent", C.WT_E: "2own", C.D_P: "2wtParent", C.D_E: "2wtParent"}
BINS = [("0.25-2.5kb", 250, 2500), ("2.5-5kb", 2500, 5000), ("5-7.5kb", 5000, 7500), ("7.5-10kb", 7500, 10000),
        ("10-15kb", 10000, 15000)]                     # (label, > lo, <= hi)
MAX_D = 15000
NEW, MATCH, ALL = "new insertion", "matched TEs", "all genes"


def nearest(genes, sites):
    """distance (bp) from every gene to the nearest site interval [a, b) on the same chromosome (0 = overlap)"""
    out = np.full(len(genes), np.inf)
    for c, gi in genes.groupby("chrom").groups.items():
        st = sites[sites.chrom == c]
        if not len(st):
            continue
        a, b = st.a.to_numpy(), np.maximum(st.b.to_numpy(), st.a.to_numpy() + 1)
        for k in gi:
            s0, e0 = genes.at[k, "start"] - 1, genes.at[k, "end"]
            out[genes.index.get_loc(k)] = np.maximum(0, np.maximum(a - e0, s0 - b)).min()
    return out


def bin_of(d):
    return next((lab for lab, lo, hi in BINS if lo < d <= hi), None)


def genes_table(path):
    k = pd.read_csv(path, sep="\t", low_memory=False)
    return k[k.type == "gene"].drop_duplicates("copy", keep=False).rename(columns={"copy": "gene"}) \
        [["gene", "chrom", "start", "end"]].reset_index(drop=True)


def main():
    g = genes_table(GENES_PAR)
    ins = lib_sc2_insertions.sc2_insertions()
    ins = ins[ins.in_SC2_assembly]
    new = pd.DataFrame({"chrom": ins.chrom, "a": ins.pos.astype(int), "b": ins.pos.astype(int) + 1})
    m = pd.read_csv(MATCHED, sep="\t")
    mat = pd.DataFrame({"chrom": m.chrom, "a": m.start.astype(int) - 1, "b": m.end.astype(int)})
    g["d_new"], g["d_matched"] = nearest(g, new), nearest(g, mat)
    t = pd.concat([g[g.d_new <= MAX_D].assign(set=NEW, distance=lambda x: x.d_new),
                   g[(g.d_new > MAX_D) & (g.d_matched <= MAX_D)].assign(set=MATCH, distance=lambda x: x.d_matched)],
                  ignore_index=True)
    t["bin"] = [bin_of(d) for d in t.distance]
    t = pd.concat([t, g.assign(set=ALL, distance=np.nan, bin="all")], ignore_index=True)
    print(f"new insertions (in the SC2 assembly): {len(new)}; matched TEs: {len(mat)}")
    print("genes per bin:\n" + t.groupby(["set", "bin"]).size().unstack(0).fillna(0).astype(int).to_string())
    g2 = genes_table(GENES_SC2).set_index("gene").rename(columns=lambda c: f"sc2_{c}")
    t = t.join(g2, on="gene")
    ratio = (t.sc2_end - t.sc2_start) / (t.end - t.start)
    t.loc[~ratio.between(*C.LIFT_LEN_RATIO), ["sc2_chrom", "sc2_start", "sc2_end"]] = np.nan
    for ln, mp in MAPPING.items():
        own = ln == C.WT_E
        inp = pyBigWig.open(C.input_path(ln, mp, "unique"))
        bws = {mk: pyBigWig.open(C.bw_path(ln, mp, mk, "unique")) for mk in C.MARKS}
        z = {mk: C.norm(ln, mp, mk, "unique") for mk in C.MARKS}
        vals = {mk: [] for mk in C.MARKS}
        for r in t.itertuples():
            c, s0, e0 = (r.sc2_chrom, r.sc2_start, r.sc2_end) if own else (r.chrom, r.start, r.end)
            if not isinstance(c, str) or c not in inp.chroms() or not np.isfinite(s0):
                for mk in C.MARKS:
                    vals[mk].append(np.nan)
                continue
            s0, e0 = int(s0) - 1, int(e0)
            ok_in = np.nan_to_num(np.array(inp.values(c, s0, e0), float)) >= C.MIN_INPUT_COV
            for mk in C.MARKS:
                v = np.array(bws[mk].values(c, s0, e0), float)
                ok = ok_in & np.isfinite(v)
                vals[mk].append((v[ok].mean() - z[mk][0]) / z[mk][1] if ok.any() else np.nan)
        for mk in C.MARKS:
            t[f"{mk}_{ln}"] = vals[mk]
        print(f"  {ln} ({mp}) done")
    for gt, (par, ev) in C.PAIRS.items():
        for mk in C.MARKS:
            t[f"delta_{gt}_{mk}"] = t[f"{mk}_{ev}"] - t[f"{mk}_{par}"]
    t.to_csv(os.path.join(C.OUT, "IPO323_genes_near_insertions.tsv"), sep="\t", index=False, float_format="%.4g")

    def mwu(x, y):
        return stats.mannwhitneyu(x, y).pvalue if len(x) >= 3 and len(y) >= 3 else np.nan

    rows = []
    for gt in C.PAIRS:
        for mk in C.MARKS:
            for lab, _, _ in BINS:
                x = t[(t.set == NEW) & (t.bin == lab)][f"delta_{gt}_{mk}"].dropna()
                y = t[(t.set == MATCH) & (t.bin == lab)][f"delta_{gt}_{mk}"].dropna()
                rows.append(dict(genotype=gt, mark=mk, bin=lab, n_new=len(x), n_ref=len(y), median_new=x.median(),
                                 median_ref=y.median(), reference="genes near matched TEs", P_MWU=mwu(x, y)))
    a = t[t.set == ALL]
    for mk in C.MARKS:
        dall = (a[f"delta_WT_{mk}"] - a[f"delta_+dim2_{mk}"]).dropna()
        for lab, _, _ in BINS:
            x = t[(t.set == NEW) & (t.bin == lab)]
            dx = (x[f"delta_WT_{mk}"] - x[f"delta_+dim2_{mk}"]).dropna()
            rows.append(dict(genotype="WT-dim2", mark=mk, bin=lab, n_new=len(dx), n_ref=len(dall),
                             median_new=dx.median(), median_ref=dall.median(), reference="all genes",
                             P_MWU=mwu(dx, dall)))
    R = pd.DataFrame(rows)
    R["P_BH"] = np.nan
    for gt in R.genotype.unique():
        k = R.genotype == gt
        R.loc[k, "P_BH"] = bh(R.loc[k, "P_MWU"])
    R.to_csv(os.path.join(C.OUT, "IPO323_genes_near_insertions_tests.tsv"), sep="\t", index=False,
             float_format="%.5g")
    print(R.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
