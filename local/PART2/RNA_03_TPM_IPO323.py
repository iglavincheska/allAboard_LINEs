#!/usr/bin/env python3
"""TPM of genes and TE copies in the IPO323 parents (WT, +dim2) and the passenger split by methylation gain.
Source tables for Supplementary Fig 5.

TPM: TElocal counts (the DESeq2 table of RNA_01, all features, raw counts) / feature length (kb), scaled per sample to
  1e6 over all features (genes + TE copies). Gene length = union of its exons (gene GTF of the pipeline); TE copy length
  = copy coordinates (from the copy id ..._<start>_<end>).
Expressed copies: the quantification set of RNA_02, "fh_set" in the tables (>= 1 CPM in >= 2/3 replicates in
  either genotype, with a log2FC and a Δ5mC; Fig 2g-i).
Passenger split: Δ5mC (+dim2 - WT) above the cut-off = "gain", else "no gain". Cut-off (GAIN_METHOD): "fixed" =
  GAIN_PP (the default, and the cut-off every figure and table uses); "gmm" = 2-component Gaussian mixture fitted to
  the passengers' Δ5mC, cut-off where the posterior of the high component = 0.5. log2FC per copy (DESeq2,
  raw and ashr-shrunk); Mann-Whitney between the two; passenger family expression (sum of the CPM of all passenger copies)
  and the share contributed by each class, WT and +dim2.
Inputs   local/out/RNA/deseq2_IPO323_dim2_vs_WT_parent.tsv, IPO323_TE_copies_expression.tsv, IPO323_groups_log2FC_5mC.tsv
         data/05_RNAseq/FINAL/0_ref/IPO323_WT_parent/IPO323_WT_parent.genes.exons.gtf
Outputs  local/out/RNA/IPO323_TPM_features.tsv            per feature: type, group, fh_set, expressed_cpm (>= EXPR_MIN_CPM
                                                           in >= EXPR_MIN_REPS/3 replicates in either genotype), TPM
                                                           per sample + means
         local/out/RNA/IPO323_passenger_methylation_split.tsv   per expressed passenger copy: Δ5mC, class, log2FC, TPM
         local/out/RNA/IPO323_passenger_split_summary.tsv  per class: n, median log2FC, share of passenger CPM; MWU P
         local/out/RNA/IPO323_expressed_copies_TPM_5mC.tsv  per copy, pilot + passenger (fh_set) + random other-TE
                                                           subset (RANDOM_N, RANDOM_SEED, RANDOM_POOL): TPM per
                                                           replicate and means, 5mC WT / +dim2, Δ5mC
         local/out/RNA/IPO323_copy_mappability.tsv         per expressed copy: unique / all-alignment read pairs
                                                           (featureCounts) and % unique, WT and +dim2
Run (after RNA_01 and RNA_02): python RNA_03_TPM_IPO323.py
"""
import os
import re
import numpy as np
import pandas as pd
from scipy import stats

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
RNA = os.path.join(LOCAL_OUT, "RNA")
GTF = f"{WP2}/data/05_RNAseq/FINAL/0_ref/IPO323_WT_parent/IPO323_WT_parent.genes.exons.gtf"
FC_DIR = f"{WP2}/data/05_RNAseq/FINAL/5_featureCounts/IPO323_WT_parent"
W = [f"IPO323_WT_parent_R{i}" for i in (1, 2, 3)]
D = [f"IPO323_dim2_parent_R{i}" for i in (1, 2, 3)]
GAIN_METHOD = "fixed"   # "fixed": GAIN_PP, the cut-off used everywhere (figures, Supp Table 8c); "gmm":
                        # 2-component Gaussian mixture on the passengers' Δ5mC, cut-off = where the posterior of
                        # the high component reaches 0.5 (12.7 points on the current data; moves one copy)
GAIN_PP = 10            # fixed cut-off (% points), also the fallback
EXPR_MIN_CPM = 1.0      # "expressed" flag for every feature (genes too): >= EXPR_MIN_CPM in >= EXPR_MIN_REPS of the 3
EXPR_MIN_REPS = 2       # replicates in either genotype = the same rule as the TE copies (RNA_02 DE_MIN_CPM)
RANDOM_N = 140          # random subset of the other TEs (Supp Fig 5d,e): number of copies (140 = n of the passengers)
RANDOM_SEED = 1         # fixed seed -> the same subset every run
RANDOM_POOL = "fh"      # "fh": drawn from the expressed other-TE copies of the fh_set (same filter as pilot/passenger);
                        # "all": from all other-TE copies with a log2FC and a Δ5mC in the DESeq2 / 5mC table


def gmm_threshold(x, n_iter=500):
    """1D 2-component Gaussian mixture (EM); returns (threshold, means, sds, weights)."""
    x = np.asarray(x, float)
    m = np.array([np.percentile(x, 25), np.percentile(x, 90)])
    sd = np.array([x.std(), x.std()]) / 2 + 1e-3
    w = np.array([0.5, 0.5])
    for _ in range(n_iter):
        pdf = w / (sd * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((x[:, None] - m) / sd) ** 2)
        r = pdf / pdf.sum(axis=1, keepdims=True)
        nk = r.sum(axis=0)
        w, m = nk / len(x), (r * x[:, None]).sum(axis=0) / nk
        sd = np.sqrt((r * (x[:, None] - m) ** 2).sum(axis=0) / nk) + 1e-3
    hi = int(np.argmax(m))
    grid = np.linspace(m.min(), m.max(), 5000)
    pdf = w / (sd * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((grid[:, None] - m) / sd) ** 2)
    post = pdf[:, hi] / pdf.sum(axis=1)
    return float(grid[np.argmax(post >= 0.5)]), m, sd, w


def gene_lengths(gtf):
    ex = {}
    for line in open(gtf):
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "exon":
            continue
        g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        ex.setdefault(g, []).append((int(f[3]), int(f[4])))
    out = {}
    for g, iv in ex.items():                                    # union of exons
        iv.sort()
        tot, (a, b) = 0, iv[0]
        for s, e in iv[1:]:
            if s > b:
                tot += b - a + 1
                a, b = s, e
            else:
                b = max(b, e)
        out[g] = tot + b - a + 1
    return out


def main():
    de = pd.read_csv(os.path.join(RNA, "deseq2_IPO323_dim2_vs_WT_parent.tsv"), sep="\t")
    glen = gene_lengths(GTF)
    te = de["type"] == "TE"
    co = de["copy"].astype(str).str.extract(r"_(\d+)_(\d+)$")
    de["length"] = np.where(te, co[1].astype(float) - co[0].astype(float) + 1, de.feature.map(glen))
    miss = de.length.isna()
    if miss.any():
        print(f"  NOTE: {int(miss.sum())} features without a length (not in the GTF) left out of TPM")
    de = de[~miss].copy()
    rpk = de[W + D].div(de.length / 1000, axis=0)
    tpm = rpk / rpk.sum() * 1e6
    tab = pd.read_csv(os.path.join(RNA, "IPO323_TE_copies_expression.tsv"), sep="\t", dtype={"family": str}) \
        .set_index("copy")
    fh = pd.read_csv(os.path.join(RNA, "IPO323_groups_log2FC_5mC.tsv"), sep="\t", dtype={"family": str})
    out = pd.DataFrame({"feature": de.feature, "type": de["type"], "copy": de["copy"], "length": de.length})
    out["group"] = np.where(out["type"] == "gene", "gene", out["copy"].map(tab.group).fillna("other TEs"))
    out["fh_set"] = out["copy"].isin(set(fh["copy"]))
    for c in W + D:
        out[f"TPM_{c}"] = tpm[c]
    cpm_all = de[W + D] / de[W + D].sum() * 1e6
    out["expressed_cpm"] = ((cpm_all[W] >= EXPR_MIN_CPM).sum(axis=1) >= EXPR_MIN_REPS) | \
                           ((cpm_all[D] >= EXPR_MIN_CPM).sum(axis=1) >= EXPR_MIN_REPS)
    out["TPM_WT_mean"] = tpm[W].mean(axis=1)
    out["TPM_dim2_mean"] = tpm[D].mean(axis=1)
    out.to_csv(os.path.join(RNA, "IPO323_TPM_features.tsv"), sep="\t", index=False, float_format="%.5g")

    # per-copy TPM + 5mC: pilot, passenger (fh_set) and a random subset of the other TEs
    t_ = out[out["type"] == "TE"].set_index("copy")
    if RANDOM_POOL == "fh":
        pool = fh[fh.group == "other TEs"]
    else:
        pool = pd.read_csv(os.path.join(RNA, "IPO323_TE_copies_expression.tsv"), sep="\t", dtype={"family": str})
        pool = pool[(pool.group == "other TEs") & pool.log2FC.notna() & pool.delta5mC.notna()] \
            if {"log2FC", "delta5mC"} <= set(pool.columns) else fh[fh.group == "other TEs"]
    n_r = min(RANDOM_N, len(pool))
    rnd = pool.sample(n=n_r, random_state=RANDOM_SEED).copy()
    rnd["group"] = "other TEs (random)"
    keep = ["copy", "family", "group", "meth_WT", "meth_dim2", "delta5mC", "log2FC", "log2FC_shrunk"]
    ce = pd.concat([fh[fh.group.isin(["pilot", "passenger"])][keep], rnd[[c for c in keep if c in rnd.columns]]])
    for c in [f"TPM_{x}" for x in W + D] + ["TPM_WT_mean", "TPM_dim2_mean"]:
        ce[c] = ce["copy"].map(t_[c])
    ce["random_pool"], ce["random_seed"], ce["random_n"] = RANDOM_POOL, RANDOM_SEED, n_r
    ce.to_csv(os.path.join(RNA, "IPO323_expressed_copies_TPM_5mC.tsv"), sep="\t", index=False, float_format="%.5g")
    print(f"random other-TE subset: {n_r} of {len(pool)} copies (pool {RANDOM_POOL}, seed {RANDOM_SEED})")

    # passenger split by methylation gain
    pas = fh[fh.group == "passenger"].copy()
    thr = GAIN_PP
    if GAIN_METHOD == "gmm":
        thr, gm, gsd, gw = gmm_threshold(pas.delta5mC.dropna())
        print(f"Gaussian mixture on passenger Δ5mC: means {np.round(gm, 1)}, sd {np.round(gsd, 1)}, weights "
              f"{np.round(gw, 2)} -> cut-off {thr:.1f} % points (fixed {GAIN_PP}: "
              f"{int((pas.delta5mC > GAIN_PP).sum())} vs gmm {int((pas.delta5mC > thr).sum())} copies with a gain)")
    pas["gain"] = pas.delta5mC > thr
    pas["class"] = np.where(pas.gain, "gain", "no gain")
    pas["gain_threshold_pp"] = thr
    pas["gain_method"] = GAIN_METHOD
    pas["TPM_WT_mean"] = pas["copy"].map(t_.TPM_WT_mean)
    pas["TPM_dim2_mean"] = pas["copy"].map(t_.TPM_dim2_mean)
    pas.to_csv(os.path.join(RNA, "IPO323_passenger_methylation_split.tsv"), sep="\t", index=False, float_format="%.5g")
    lib = de[W + D].sum()
    cpm = de[de["type"] == "TE"].set_index("copy")[W + D] / lib * 1e6
    allp = tab.index[tab.group == "passenger"]
    fam_w, fam_d = cpm.reindex(allp)[W].sum(), cpm.reindex(allp)[D].sum()
    rows = []
    for k, d in pas.groupby("class"):
        rows_k = {"gain_threshold_pp": thr, "gain_method": GAIN_METHOD}
        ids = d["copy"]
        cw, cd = cpm.reindex(ids)[W].sum(), cpm.reindex(ids)[D].sum()
        rows.append({"class": k, "n": len(d), "delta5mC_median": d.delta5mC.median(),
                     "log2FC_median": d.log2FC.median(), "log2FC_shrunk_median": d.log2FC_shrunk.median(),
                     "CPM_WT_sum": cw.mean(), "CPM_dim2_sum": cd.mean(), "dim2_over_WT": cd.mean() / cw.mean(),
                     "share_of_passenger_CPM_WT_pct": 100 * cw.mean() / fam_w.mean(),
                     "share_of_passenger_CPM_dim2_pct": 100 * cd.mean() / fam_d.mean(), **rows_k})
    # the shrunk log2FC, as everywhere else downstream (RNA_02 figures and the delta5mC correlation). Shrinkage
    # depends on each copy's standard error, so it is not a monotone transformation across copies and can in
    # principle change a rank test; with the unshrunk column P = 9.2e-21 instead of 1.9e-20 here.
    a = pas.loc[pas.gain, "log2FC_shrunk"].dropna()
    b = pas.loc[~pas.gain, "log2FC_shrunk"].dropna()
    rows.append({"class": "all passenger copies (family)", "n": len(allp), "CPM_WT_sum": fam_w.mean(),
                 "CPM_dim2_sum": fam_d.mean(), "dim2_over_WT": fam_d.mean() / fam_w.mean(),
                 "MWU_P_log2FC_shrunk_gain_vs_nogain": stats.mannwhitneyu(a, b).pvalue
                 if len(a) and len(b) else np.nan})
    s = pd.DataFrame(rows)
    s.to_csv(os.path.join(RNA, "IPO323_passenger_split_summary.tsv"), sep="\t", index=False, float_format="%.4g")
    print(s.to_string(index=False))
    # mappability of the expressed copies: % of the read pairs aligned to a copy that are uniquely mapped
    # (featureCounts unique pairs / all-alignment pairs, summed over the 3 replicates of each genotype)
    def fc(kind, samples):
        return sum(pd.read_csv(f"{FC_DIR}/{x}.{kind}.txt", sep="\t", comment="#").set_index("Geneid").iloc[:, -1]
                   for x in samples)
    mp = fh[["copy", "family", "group", "delta5mC"]].copy()
    mp["gain"] = mp.delta5mC > thr
    for gname, samples in (("WT", W), ("dim2", D)):
        u, a = fc("unique", samples), fc("all", samples)
        mp[f"pairs_unique_{gname}"] = mp["copy"].map(u)
        mp[f"pairs_all_{gname}"] = mp["copy"].map(a)
        mp[f"pct_unique_{gname}"] = 100 * mp[f"pairs_unique_{gname}"] / mp[f"pairs_all_{gname}"]
    mp.to_csv(os.path.join(RNA, "IPO323_copy_mappability.tsv"), sep="\t", index=False, float_format="%.4g")
    print("\n% of aligned read pairs that are unique (WT), expressed copies:\n"
          f"{mp.groupby('group').pct_unique_WT.describe().round(1).to_string()}")
    g = out[out["type"] == "gene"]
    ge = g[g.expressed_cpm]
    print(f"\ngenes: {len(g)}; median TPM WT {g.TPM_WT_mean.median():.2f}; expressed (>= {EXPR_MIN_CPM:g} CPM in "
          f">= {EXPR_MIN_REPS}/3): {len(ge)}, median TPM WT {ge.TPM_WT_mean.median():.2f}, "
          f"+dim2 {ge.TPM_dim2_mean.median():.2f}")
    for grp in ("pilot", "passenger"):
        x = out[out.fh_set & (out.group == grp)]
        print(f"{grp} (fh_set, n = {len(x)}): median TPM WT {x.TPM_WT_mean.median():.2f}, +dim2 "
              f"{x.TPM_dim2_mean.median():.2f}")


if __name__ == "__main__":
    main()
