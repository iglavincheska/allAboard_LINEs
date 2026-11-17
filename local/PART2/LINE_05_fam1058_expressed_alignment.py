#!/usr/bin/env python3
"""fam_1058: the expressed copies of the IPO323 WT parent aligned with the source copy. Source tables for Supp Fig 8.

Copies     fam_1058 copies expressed in WT or +dim2 (>= EXPR_CPM CPM in >= EXPR_REPS of 3 replicates in a genotype;
           TElocal, local/out/RNA/IPO323_TE_copies_expression.tsv from RNA_02 = the copies of Supp Table 8c).
           Sequence = the blastn locus of the reference in the IPO323 WT parent genome overlapping the copy (same
           loci and orientation rule as LINE_04), in the reference orientation.
Reference  the source copy of LINE_04 (REF_COPY, one of the three identical copies; itself one of the expressed copies).
Alignment / mutation classes / indels / own ORFs: as LINE_04 (functions imported from it).
Extra      absent from the +dim2 genome (WP2/dim2_absent.bed); potentially active / RT + EN (LINE_03 per-copy table,
           local/out/TE/fam1058_parents/fam1058_engines_copies.tsv, copy with the largest overlap), if present.
Outputs    local/out/LINEs/fam1058_expressed/
             fam1058_expressed_alignment.fa, _reference.tsv, _mutations.tsv, _indels.tsv, _orfs.tsv
             fam1058_expressed_copies.tsv   per copy: locus, strand, identity to the reference, expressed WT / +dim2,
                                            mean CPM, absent in +dim2, log2FC (DESeq2, raw / ashr), 5mC WT / +dim2 and
                                            Δ5mC (RNA_02 copy table), potentially active, counts per class, RIP-like
Needs on PATH: blastn, mafft, hmmsearch.
Run (after RNA_02 and LINE_04 is in the same folder): python LINE_05_fam1058_expressed_alignment.py
"""
import os
import sys
import shutil
import tempfile
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import LINE_04_fam1058_strain_alignment as L4

WP2, LOCAL_OUT = L4.WP2, L4.LOCAL_OUT
OUT_DIR = os.path.join(LOCAL_OUT, "LINEs", "fam1058_expressed")
RNA_TAB = os.path.join(LOCAL_OUT, "RNA", "IPO323_TE_copies_expression.tsv")
TE03 = os.path.join(LOCAL_OUT, "TE", "fam1058_parents", "fam1058_engines_copies.tsv")
ABSENT_BED = f"{WP2}/dim2_absent.bed"
EXPR_CPM, EXPR_REPS = 1.0, 2
CW = [f"cpm_WT_R{i}" for i in (1, 2, 3)]
CD = [f"cpm_+dim2_R{i}" for i in (1, 2, 3)]
CLASSES = ("synonymous", "non-synonymous", "premature stop", "non-coding", "codon with indel")


def overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0))


def main():
    for tool in ("blastn", "mafft", "hmmsearch"):
        if shutil.which(tool) is None:
            raise SystemExit(f"{tool} not on PATH")
    os.makedirs(OUT_DIR, exist_ok=True)
    gpath = L4.GENOME.format(L4.REF_STRAIN)
    c0, s0, e0, st0 = L4.REF_COPY
    ref = L4.read_contig(gpath, c0)[s0 - 1:e0]
    ref = ref if st0 == "+" else L4.revcomp(ref)
    ref_id = f"{L4.REF_STRAIN}|{c0}:{s0}-{e0}"
    ref_feats = L4.reference_features(ref)
    ref_feats.to_csv(os.path.join(OUT_DIR, "fam1058_expressed_reference.tsv"), sep="\t", index=False)

    t = pd.read_csv(RNA_TAB, sep="\t", dtype={"family": str})
    t = t[t.family == "1058"].copy()
    t["expressed_WT"] = (t[CW] >= EXPR_CPM).sum(axis=1) >= EXPR_REPS
    t["expressed_dim2"] = (t[CD] >= EXPR_CPM).sum(axis=1) >= EXPR_REPS
    t = t[t.expressed_WT | t.expressed_dim2].copy()
    t["CPM_WT_mean"], t["CPM_dim2_mean"] = t[CW].mean(axis=1), t[CD].mean(axis=1)
    absent = pd.read_csv(ABSENT_BED, sep="\t", header=None, usecols=[0, 1, 2]).values \
        if os.path.exists(ABSENT_BED) else []
    t["absent_in_dim2"] = [any(b[0] == r.Chr and overlap(b[1], b[2], r.Start - 1, r.End) > 0 for b in absent)
                           for _, r in t.iterrows()]
    print(f"{len(t)} expressed fam_1058 copies (>= {EXPR_CPM:g} CPM in >= {EXPR_REPS}/3 in WT or +dim2)")

    td = tempfile.mkdtemp()
    ref_fa = os.path.join(td, "ref.fa")
    with open(ref_fa, "w") as fh:
        fh.write(f">ref\n{ref}\n")
    loci = L4.blast_loci(ref_fa, gpath)
    shutil.rmtree(td, ignore_errors=True)
    contigs, seqs, meta = {}, {ref_id: ref}, {}
    for _, r in t.iterrows():
        if r.Chr == c0 and overlap(s0 - 1, e0, r.Start - 1, r.End) > 0:
            meta[ref_id] = r
            continue
        cand = [(overlap(L["start"] - 1, L["end"], r.Start - 1, r.End), L) for L in loci if L["contig"] == r.Chr]
        cand = [x for x in cand if x[0] > 0]
        if not cand:
            print(f"  WARNING: no blastn locus for {r['copy']}; skipped")
            continue
        L = max(cand, key=lambda x: x[0])[1]
        if L["contig"] not in contigs:
            contigs[L["contig"]] = L4.read_contig(gpath, L["contig"])
        s = contigs[L["contig"]][L["start"] - 1:L["end"]]
        s = s if L["strand"] == "+" else L4.revcomp(s)
        cid = f"{L4.REF_STRAIN}|{L['contig']}:{L['start']}-{L['end']}({L['strand']})"
        seqs[cid] = s
        meta[cid] = r
    M, I, O = L4.align_classify(seqs, ref_id, ref_feats, os.path.join(OUT_DIR, "fam1058_expressed_alignment.fa"))
    for X, f in ((M, "mutations"), (I, "indels"), (O, "orfs")):
        X.to_csv(os.path.join(OUT_DIR, f"fam1058_expressed_{f}.tsv"), sep="\t", index=False)

    te = pd.read_csv(TE03, sep="\t") if os.path.exists(TE03) else None
    if te is not None:
        te = te[te.genome == f"{L4.REF_STRAIN} WT parent"].copy()
        lc = te["copy"].str.extract(r"^(.+):(\d+)-(\d+)")
        te["chr"], te["s"], te["e"] = lc[0], lc[1].astype(int), lc[2].astype(int)
    else:
        print(f"  NOTE: {TE03} not found (LINE_03); no potentially-active flag")
    rows = []
    for cid, r in meta.items():
        m = M[M["copy"] == cid] if len(M) else M
        ind = I[I["copy"] == cid] if len(I) else I
        row = {"copy": cid, "copy_rna": r["copy"], "locus": f"{r.Chr}:{r.Start}-{r.End}",
               "reference": cid == ref_id, "length": len(seqs[cid]),
               "identity_to_reference": 100.0 if cid == ref_id else np.nan,
               "expressed_WT": r.expressed_WT, "expressed_dim2": r.expressed_dim2, "CPM_WT_mean": r.CPM_WT_mean,
               "CPM_dim2_mean": r.CPM_dim2_mean, "absent_in_dim2": r.absent_in_dim2, "substitutions": len(m),
               **{k: r.get(k, np.nan) for k in ("log2FC", "log2FC_shrunk", "meth_WT", "meth_dim2", "delta5mC")}}
        if cid != ref_id:
            aligned = row["length"] - (ind.loc[ind.type == "insertion", "length"].sum() if len(ind) else 0)
            row["identity_to_reference"] = 100 * (1 - len(m) / max(aligned, 1))
        for k in CLASSES:
            row[f"n_{k.replace(' ', '_').replace('-', '_')}"] = int((m["class"] == k).sum()) if len(m) else 0
        row["n_indels"] = len(ind)
        row["n_frameshifts"] = int(ind.frameshift.sum()) if len(ind) else 0
        row["n_RIP_like"] = int(m.RIP_like.sum()) if len(m) else 0
        row["pct_RIP_like"] = 100 * row["n_RIP_like"] / len(m) if len(m) else np.nan
        if te is not None:
            x = te[te.chr == r.Chr]
            ov = [overlap(a - 1, b, r.Start - 1, r.End) for a, b in zip(x.s, x.e)]
            if len(x) and max(ov) > 0:
                b = x.iloc[int(np.argmax(ov))]
                row.update({"RT_EN_same_ORF": b.RT_EN_same_ORF, "potentially_active": b.potentially_active,
                            "longest_ORF_aa": b.longest_ORF_aa})
        rows.append(row)
    T = pd.DataFrame(rows).sort_values(["reference", "expressed_dim2", "CPM_WT_mean"], ascending=[False, True, False])
    T.to_csv(os.path.join(OUT_DIR, "fam1058_expressed_copies.tsv"), sep="\t", index=False, float_format="%.4g")
    print(T.drop(columns=["copy", "copy_rna"]).to_string(index=False))
    print(f"\nWrote {OUT_DIR}")


if __name__ == "__main__":
    main()
