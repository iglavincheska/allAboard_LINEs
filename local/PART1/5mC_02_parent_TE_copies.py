#!/usr/bin/env python3
"""Parents: Dim2-dependent CpG methylation change per TE copy, and how much of it TE classification explains.

Feeds Supplementary Fig. 1b (variance partition) and 1c (family heatmap), inputs from the HPC v2 run.
  TE copies: Earl Grey filteredRepeats.gff (simple / low-complexity / RNA classes excluded); same-family,
  one copy per GFF entry (no extra fragment merging); CDS removed; mean CpG methylation per
  genotype (>= MIN_CPG CpG sites in both); delta = (+dim2) - (-dim2); affected = delta > AFFECTED_DELTA
  (Dim2-dependent gain); delta_mut_wt = mutant - WT (= delta in IPO323/3D7, -delta in IR0126B/IR0148B).
  The variance partition uses delta (Dim2 direction).
  Variance partition (Fig. 1b): LMM (REML)  delta ~ isolate + class  + (1 | family) + (1 | family:isolate);
  shares = isolate, order, class | order, family | class, family x isolate, residual (Nakagawa & Schielzeth);
  95% CI from N_BOOT_VC bootstraps over families. ZYMTRI_2023 families are shared across isolates; 
  families with < MIN_COPIES_VC copies dropped; classes with
  < MIN_FAM_PER_CLASS families pooled into <order>/other.
  Fitted twice: without and with copy length as a covariate (fixed effect, natural cubic spline of
  log10 copy length, LEN_DF df) -> "copy length" share and how much family | class remains beyond length.
  Permutation test (family beyond class; for the length model: beyond class and length): family labels
  shuffled within isolate x class (N_PERM), family share of the residual of delta ~ isolate x class [+ length].
Outputs (local/out):
  5mC_parent_TE_per_copy.tsv            every TE copy (paired or not) with methylation, delta, affected
  5mC_parent_TE_variance_partition.tsv  model, component, share, 95% CI, variance, n copies / families
  5mC_parent_TE_variance_permutation.tsv  model, statistic, value
  5mC_parent_TE_variance_bootstrap_<model>.tsv   shares of every bootstrap refit (to derive CIs of other sums)
Run: python 5mC_02_parent_TE_copies.py              
     python 5mC_02_parent_TE_copies.py --no-vc       
"""
import os
import sys
import time
import warnings
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
import lib5mc as L

AFFECTED_DELTA = 10.0
EXCLUDE_CLASSES = {"Simple_repeat", "Low_complexity", "Satellite", "rRNA", "tRNA", "snRNA",
                   "scRNA", "srpRNA", "RNA", "ARTEFACT"}
FAMILY_PREFIX = "ZYMTRI_2023_FAMILY_"
N_BOOT_VC, N_PERM, MIN_COPIES_VC, MIN_FAM_PER_CLASS, RNG_SEED = 200, 1000, 2, 3, 0
LEN_DF = 4               # df of the natural cubic spline of log10 copy length
VC_COMPONENTS = ["isolate", "copy length", "order", "class | order", "family | class", "family × isolate", "residual"]
MODELS = {"without length": False, "with length": True}
OUT_TE = os.path.join(L.LOCAL_OUT, "5mC_parent_TE_per_copy.tsv")
OUT_VC = os.path.join(L.LOCAL_OUT, "5mC_parent_TE_variance_partition.tsv")
OUT_PERM = os.path.join(L.LOCAL_OUT, "5mC_parent_TE_variance_permutation.tsv")
OUT_BOOT = os.path.join(L.LOCAL_OUT, "5mC_parent_TE_variance_bootstrap.tsv")   # per-bootstrap shares, one file per model


def parse_te_gff(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            te_class = f[2]
            order = te_class.split("/")[0]
            if te_class in EXCLUDE_CLASSES or order in EXCLUDE_CLASSES or f[0] in L.EXCLUDE_CHROMS:
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            k = attrs.get("kimura80")
            rows.append({"chrom": f[0], "start": int(f[3]) - 1, "end": int(f[4]), "strand": f[6],
                         "te_class": te_class, "order": order, "family": attrs.get("Name", ""),
                         "kimura80": float(k) if k not in (None, "") else np.nan})
    return pd.DataFrame(rows)


def as_copies(te_df):
    """One copy per Earl Grey GFF entry"""
    return [{"chrom": r.chrom, "start": r.start, "end": r.end, "strand": r.strand, "te_class": r.te_class,
             "order": r.order, "family": r.family, "frags": [(r.start, r.end)], "n_frag": 1,
             "kimura80": r.kimura80} for r in te_df.sort_values(["chrom", "start", "end"]).itertuples(index=False)]


def per_copy_table():
    tables = []
    for strain in L.STRAIN_ORDER:
        arr_m, arr_p, lengths = L.load_pair(strain)
        te_df = parse_te_gff(L.annot(strain, "te_gff"))
        #print(te_df)
        te_df = te_df[te_df.chrom.isin(lengths)]
        tes = as_copies(te_df)
        cds = {c: L.merge_intervals(v) for c, v in L.parse_gff_cds(L.annot(strain, "cds_gff")).items()}
        cds_starts = {c: [s for s, _ in v] for c, v in cds.items()}
        pieces_all, union_len, meth_len = [], [], []
        for te in tes:
            union = L.merge_intervals(te["frags"])
            pieces = [p for iv in union for p in L.remove_cds(iv, cds.get(te["chrom"], []), cds_starts.get(te["chrom"], []))]
            pieces_all.append(pieces)
            union_len.append(sum(e - s for s, e in union))
            meth_len.append(sum(e - s for s, e in pieces))
        groups = L.piece_groups(pieces_all, [te["chrom"] for te in tes])
        m_minus, n_minus = L.feature_means(arr_m, groups, len(tes))
        m_plus, n_plus = L.feature_means(arr_p, groups, len(tes))
        t = pd.DataFrame({"strain": strain, **{k: [te[k] for te in tes] for k in
                          ["chrom", "start", "end", "strand", "family", "te_class", "order", "n_frag", "kimura80"]},
                          "len_bp": union_len, "len_noCDS_bp": meth_len, "n_cpg_minus": n_minus, "n_cpg_plus": n_plus,
                          "meth_minus": m_minus, "meth_plus": m_plus})
        tables.append(t)
        print(f"{strain}: {len(t)} TE copies, {int(t[['meth_minus', 'meth_plus']].notna().all(axis=1).sum())} paired")
    df = pd.concat(tables, ignore_index=True)
    df["delta"] = df.meth_plus - df.meth_minus
    wt_minus = df.strain.map(L.WT_DIM2_STATUS).eq("-dim2")
    df["meth_wt"] = np.where(wt_minus, df.meth_minus, df.meth_plus)
    df["meth_mut"] = np.where(wt_minus, df.meth_plus, df.meth_minus)
    df["delta_mut_wt"] = df.meth_mut - df.meth_wt
    df["paired"] = df.delta.notna() & (df.len_noCDS_bp > 0)
    df["affected"] = np.where(df.paired, df.delta > AFFECTED_DELTA, np.nan)
    df.to_csv(OUT_TE, sep="\t", index=False)
    print(f"Wrote {OUT_TE}")
    return df


def prepare_vc(df):
    g = df[df.paired].copy()
    g["family_key"] = np.where(g.family.str.startswith(FAMILY_PREFIX), g.family, g.strain + ":" + g.family)
    n = g.groupby("family_key").size()
    g = g[g.family_key.isin(n.index[n >= MIN_COPIES_VC])].copy()
    fk_class = g.groupby("family_key").te_class.agg(lambda x: x.value_counts().index[0])
    g["g_class"] = g.family_key.map(fk_class)
    g["g_order"] = g.g_class.str.split("/").str[0]
    g["log_len"] = np.log10(g.len_bp)
    fpc = g.groupby("g_class").family_key.nunique()
    rare = fpc.index[fpc < MIN_FAM_PER_CLASS]
    g.loc[g.g_class.isin(rare), "g_class"] = g.loc[g.g_class.isin(rare), "g_order"] + "/other"
    return g


LEN_TERM = f"cr(log_len, df={LEN_DF}, constraints='center')"


def variance_partition(d, with_length):
    formula = "delta ~ C(strain) + C(g_class)" + (f" + {LEN_TERM}" if with_length else "")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mod = smf.mixedlm(formula, d, groups="family_key", re_formula="1", vc_formula={"famiso": "0 + C(strain)"})
        res = mod.fit(reml=True)
    fe, X, names = res.fe_params, mod.exog, mod.exog_names

    def part(prefix):
        idx = [i for i, n in enumerate(names) if n.startswith(prefix)]
        return X[:, idx] @ fe.iloc[idx].to_numpy() if idx else np.zeros(len(d))

    iso_part, cls_part, len_part = part("C(strain)"), part("C(g_class)"), part("cr(")
    order_mean = pd.Series(cls_part, index=d.index).groupby(d.g_order).transform("mean").to_numpy()
    return {"isolate": np.var(iso_part), "copy length": np.var(len_part), "order": np.var(order_mean),
            "class | order": max(np.var(cls_part) - np.var(order_mean), 0.0),
            "family | class": float(res.cov_re.iloc[0, 0]),
            "family × isolate": float(res.vcomp[0]) if len(res.vcomp) else 0.0,
            "residual": float(res.scale)}


def shares(v):
    tot = sum(v.values())
    s = {k: v[k] / tot for k in VC_COMPONENTS}
    s["classification (order + class + family)"] = s["order"] + s["class | order"] + s["family | class"]
    s["classification + copy length"] = s["classification (order + class + family)"] + s["copy length"]
    return s


def run_vc(g, model, with_length):
    t0 = time.time()
    vc = variance_partition(g, with_length)
    sh = shares(vc)
    print(f"[{model}] model fit {time.time() - t0:.1f} s; {N_BOOT_VC} family bootstraps ...")
    rng = np.random.default_rng(RNG_SEED)
    fam_ids = g.family_key.unique()
    by_fam = {f: x for f, x in g.groupby("family_key")}
    boot = []
    for b in range(N_BOOT_VC):
        parts = []
        for k, f in enumerate(rng.choice(fam_ids, size=len(fam_ids), replace=True)):
            x = by_fam[f].copy()
            x["family_key"] = f"{f}#{k}"
            parts.append(x)
        try:
            boot.append(shares(variance_partition(pd.concat(parts, ignore_index=True), with_length)))
        except Exception as e:
            print(f"  bootstrap {b} failed: {e}")
    bdf = pd.DataFrame(boot)
    bdf.insert(0, "model", model)
    bdf.to_csv(OUT_BOOT.replace(".tsv", f"_{model.replace(' ', '_')}.tsv"), sep="\t", index=False)
    bdf = bdf.drop(columns="model")
    ci = bdf.quantile([0.025, 0.975])
    tab = pd.DataFrame([{"model": model, "component": k, "share": v, "ci_lo": ci.loc[0.025, k], "ci_hi": ci.loc[0.975, k],
                         "variance": vc.get(k, np.nan)} for k, v in sh.items()])
    tab["n_boot_ok"] = len(bdf)
    tab["n_copies"] = len(g)
    tab["n_families"] = g.family_key.nunique()
    print(tab.round(3).to_string(index=False))

    # permutation: share of within-(isolate x class) variance explained by family, labels shuffled within strata
    strata = (g.strain + "|" + g.g_class).to_numpy()
    fam_codes, fam_uni = pd.factorize(g.family_key)
    y = g.delta.to_numpy(float)
    idxs = [np.flatnonzero(strata == s) for s in np.unique(strata)]
    if with_length:   # residual of delta ~ isolate x class strata + spline(log length), least squares
        import patsy
        S = pd.get_dummies(pd.Series(strata)).to_numpy(float)
        B = np.asarray(patsy.dmatrix(f"{LEN_TERM} - 1", g[["log_len"]]))
        Z = np.hstack([S, B])
        resid = y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]
    else:
        resid = y.copy()
        for ix in idxs:
            resid[ix] -= resid[ix].mean()
    ss_tot = np.sum(resid ** 2)
    sc, _ = pd.factorize(g.strain)
    nf = len(fam_uni)

    def fam_share(lab):
        key = sc * nf + lab
        s, c = np.bincount(key, weights=resid), np.bincount(key)
        ok = c > 0
        return np.sum(s[ok] ** 2 / c[ok]) / ss_tot

    obs = fam_share(fam_codes)
    rng_p = np.random.default_rng(RNG_SEED + 1)
    null, lab = np.empty(N_PERM), fam_codes.copy()
    for i in range(N_PERM):
        for ix in idxs:
            lab[ix] = rng_p.permutation(fam_codes[ix])
        null[i] = fam_share(lab)
    p = (np.sum(null >= obs) + 1) / (N_PERM + 1)
    perm = pd.DataFrame({"model": model, "statistic": ["observed_family_share", "null_mean", "null_q95", "p_value",
                                                        "n_perm"], "value": [obs, null.mean(), np.quantile(null, 0.95), p, N_PERM]})
    print(f"[{model}] permutation (family beyond class{' and length' if with_length else ''}): observed {obs:.3f}, "
          f"null mean {null.mean():.3f}, p = {p:.2g}")
    return tab, perm


def main():
    os.makedirs(L.LOCAL_OUT, exist_ok=True)
    df = per_copy_table()
    if "--no-vc" not in sys.argv:
        g = prepare_vc(df)
        print(f"Variance partition: {len(g)} copies, {g.family_key.nunique()} families, {g.g_class.nunique()} classes")
        res = [run_vc(g, m, w) for m, w in MODELS.items()]
        pd.concat([r[0] for r in res]).to_csv(OUT_VC, sep="\t", index=False)
        pd.concat([r[1] for r in res]).to_csv(OUT_PERM, sep="\t", index=False)
        print(f"Wrote {OUT_VC}\nWrote {OUT_PERM}")


if __name__ == "__main__":
    main()
