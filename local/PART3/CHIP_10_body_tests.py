#!/usr/bin/env python3
"""Every summary and test of the TE-body chromatin (values from CHIP_06) and the mappability panel — Supp Fig 7.

Lines      each on its own assembly (CHIP_06 OWN mapping): WT parent, WT 18C R3 SC2, +dim2 parent, +dim2 18C R2 SC1.
Groups     old passengers (lib_groups subgroups), new insertions (WT SC2 only), matched other TEs (CHIP_00c).
1 Mappability (Supp Fig 7a)   WT parent and WT SC2 (the assemblies the Euler read counts exist for): % uniquely mapped
           read pairs per copy (lib_chip.read_mappability) and k-mer uniqueness (MAP_01), for the groups above plus all
           other TE copies and genes as references; per group n, median, IQR, mean.
2 Body levels (Supp Fig 7 bars; text: subgroups in the parents, new insertions in SC2)
           per line, group, mark and read type (unique; all = incl. multimapping reads, all-read input mask):
           n, median + bootstrap 95 % CI, mean, median mappable bp. Tests (genome z):
           - each group vs the matched other TEs of that line: Mann-Whitney (the matched TEs were matched to these
             groups: compartment, length, flank TE content), BH per read type -> IPO323_lines_body_vs_matched.tsv
           - every pair of the other groups (not matched to each other): van Elteren, core / accessory strata, BH per
             read type -> IPO323_lines_group_pairwise.tsv
           - WT vs +dim2 parent: paired Wilcoxon on shared copy IDs, BH per read type across groups and marks
             -> IPO323_lines_parents_body_paired.tsv (each parent on its own assembly)
2b Parents on the WT parent assembly (Supp Fig 7 parent bars): WT parent and +dim2 parent at the same coordinates,
           subgroups + matched TEs, unique and all reads: the same summaries and within-line tests as 2
           (IPO323_parents_body_groups / _body_vs_matched / _group_pairwise.tsv), plus WT vs +dim2 on the same copies:
           paired Wilcoxon per group and mark, BH per read type (IPO323_parents_body_paired.tsv).
3 Body ANCOVA (Supp Fig 7c)   per genotype and mark, unique reads, same copies parent -> evolved (copy_id):
           after ~ before + subgroup, reference = matched other TEs -> coefficient = adjusted difference in the evolved
           line; and over both genotypes after ~ before x genotype + subgroup x genotype (reference +dim2) -> the
           subgroup x WT term (WT effect - +dim2 effect); BH per table.
Outputs    local/out/CHIP/IPO323_lines_mappability_per_copy.tsv, IPO323_lines_mappability_groups.tsv,
           IPO323_{lines,parents}_body_groups.tsv, IPO323_{lines,parents}_body_vs_matched.tsv,
           IPO323_{lines,parents}_group_pairwise.tsv, IPO323_{parents,lines_parents}_body_paired.tsv,
           IPO323_lines_body_ancova.tsv, IPO323_lines_body_interaction.tsv
Run (after CHIP_03, CHIP_06):  python CHIP_10_body_tests.py
"""
import os
from itertools import combinations
import numpy as np
import pandas as pd
from scipy import stats
import lib_chip as C
import lib_groups
import lib_stats as S

BODY = os.path.join(C.OUT, "IPO323_lines_body_per_copy.tsv")
PARENT_FEAT = os.path.join(C.OUT, f"kmer_mappability_{C.WT_P}_k150.tsv")
SC2_FEAT = os.path.join(C.OUT, "IPO323_SC2_mappability_per_feature.tsv")
MATCHED = os.path.join(C.OUT, "IPO323_matched_otherTEs.tsv")
OWN = {C.WT_P: "2wtParent", C.WT_E: "2own", C.D_P: "2own", C.D_E: "2own"}
NEW, OTHER, ALL_TE, GENE = "new insertion", "other TEs", "all other TEs", "gene"
SUBGROUPS = lib_groups.SUBGROUPS
GROUPS = SUBGROUPS + [NEW, OTHER]


def col(m, rd):
    return m if rd == "unique" else f"{m}_all"


def mappability():
    matched = set(pd.read_csv(MATCHED, sep="\t")["copy"])
    p = pd.read_csv(PARENT_FEAT, sep="\t")
    p["grp"] = np.where(p.group == "passenger", lib_groups.subgroup_of(p["copy"]).to_numpy(),
                        np.where(p.group == "gene", GENE, np.where(p.group == "other TEs", ALL_TE, None)))
    rm = C.read_mappability(C.WT_P, "2wtParent")
    p["pct_unique"] = p["copy"].map(rm) if rm is not None else np.nan
    p = p.assign(line=C.WT_P, copy_id=p["copy"])
    pm = p[p["copy"].isin(matched)].assign(grp=OTHER)                 # matched TEs also counted in "all other TEs"
    s = pd.read_csv(SC2_FEAT, sep="\t", low_memory=False)
    s["grp"] = np.where(s.group == OTHER, ALL_TE, s.group)
    s = s.rename(columns={"read_pct_unique": "pct_unique"}).assign(line=C.WT_E)
    sm = s[s.matched_other_TE.astype(bool)].assign(grp=OTHER)
    cols = ["line", "copy", "copy_id", "grp", "pct_unique", "pct_unique_kmer"]
    d = pd.concat([p[cols], pm[cols], s[cols], sm[cols]], ignore_index=True).rename(columns={"grp": "group"})
    d = d[d.group.notna()]
    d.to_csv(os.path.join(C.OUT, "IPO323_lines_mappability_per_copy.tsv"), sep="\t", index=False, float_format="%.4g")
    rows = []
    for (ln, g), q in d.groupby(["line", "group"]):
        for meas, c in (("reads", "pct_unique"), ("kmer", "pct_unique_kmer")):
            v = q[c].dropna()
            rows.append({"line": ln, "group": g, "measure": meas, "n": len(v), "median": v.median(),
                         "q25": v.quantile(0.25), "q75": v.quantile(0.75), "mean": v.mean()})
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(C.OUT, "IPO323_lines_mappability_groups.tsv"), sep="\t", index=False, float_format="%.4g")
    print(t[t.measure == "reads"].round(1).to_string(index=False))


def levels(B, line_map, prefix):
    """summaries, group vs matched TEs (MWU) and pairwise groups (van Elteren) for the lines / mappings of line_map."""
    rng = np.random.default_rng(S.BOOT_SEED)
    summ, vs, pw = [], [], []
    for ln, mp in line_map.items():
        b = B[(B.line == ln) & (B.mapping == mp)]
        for rd in C.READS:
            nbp = "mappable_bp" if rd == "unique" else "mappable_bp_all"
            for m in C.MARKS:
                c = col(m, rd)
                ref = b[(b.group == OTHER)].dropna(subset=[c])
                for g in GROUPS:
                    x = b[(b.group == g)].dropna(subset=[c])
                    if not len(x):
                        continue
                    lo, hi = S.median_ci(x[c], rng)
                    summ.append({"line": ln, "mapping": mp, "group": g, "mark": m, "read_type": rd, "n": len(x),
                                 "median": x[c].median(), "median_ci95_low": lo, "median_ci95_high": hi,
                                 "mean": x[c].mean(), "median_mappable_bp": x[nbp].median(),
                                 "n_total": int((b.group == g).sum())})
                    if g != OTHER and len(ref):
                        vs.append({"line": ln, "group": g, "mark": m, "read_type": rd, "n": len(x), "n_ref": len(ref),
                                   "median": x[c].median(), "median_ref": ref[c].median(),
                                   "diff_vs_matched": x[c].median() - ref[c].median(),
                                   "P_MWU": S.mwu(x[c], ref[c])})
                present = [g for g in SUBGROUPS + [NEW] if b.loc[b.group == g, c].notna().any()]
                for ga, gb in combinations(present, 2):
                    A, Bb = b[b.group == ga].dropna(subset=[c]), b[b.group == gb].dropna(subset=[c])
                    pw.append({"line": ln, "mark": m, "read_type": rd, "group_a": ga, "group_b": gb, "n_a": len(A),
                               "n_b": len(Bb), "median_a": A[c].median(), "median_b": Bb[c].median(),
                               "P_stratified": S.van_elteren(A[c], Bb[c], A.compartment, Bb.compartment)})
    G, V, P = pd.DataFrame(summ), pd.DataFrame(vs), pd.DataFrame(pw)
    for t, pc in ((V, "P_MWU"), (P, "P_stratified")):
        t[pc + "_BH"] = np.nan
        for rd in C.READS:
            k = t.read_type == rd
            t.loc[k, pc + "_BH"] = S.bh(t.loc[k, pc].to_numpy())
    G.to_csv(os.path.join(C.OUT, f"IPO323_{prefix}_body_groups.tsv"), sep="\t", index=False, float_format="%.4g")
    V.to_csv(os.path.join(C.OUT, f"IPO323_{prefix}_body_vs_matched.tsv"), sep="\t", index=False, float_format="%.5g")
    P.to_csv(os.path.join(C.OUT, f"IPO323_{prefix}_group_pairwise.tsv"), sep="\t", index=False, float_format="%.5g")
    print(V[V.read_type == "unique"][["line", "group", "mark", "n", "diff_vs_matched", "P_MWU_BH"]]
          .round(3).to_string(index=False))


def parents_paired(B, dim2_mapping="2wtParent", prefix="parents"):
    """WT vs +dim2 on shared copy IDs: paired Wilcoxon per group, mark and read type, BH per read type."""
    rows = []
    a = B[(B.line == C.WT_P) & (B.mapping == "2wtParent")].set_index("copy_id")
    d = B[(B.line == C.D_P) & (B.mapping == dim2_mapping)].set_index("copy_id")
    if a.empty or d.empty:
        raise ValueError(f"Missing parent body measurements for +dim2 mapping {dim2_mapping}")
    if not a.index.is_unique or not d.index.is_unique:
        raise ValueError("Parent body measurements must have unique copy IDs")
    ids = a.index.intersection(d.index)
    if not a.loc[ids, "group"].equals(d.loc[ids, "group"]):
        raise ValueError("Parent body group labels disagree for shared copy IDs")
    for rd in C.READS:
        for m in C.MARKS:
            c = col(m, rd)
            for g in SUBGROUPS + [OTHER]:
                ids = a.index[a.group == g].intersection(d.index)
                n, med, p = S.paired_wilcoxon(a.loc[ids, c], d.loc[ids, c])
                rows.append({"group": g, "mark": m, "read_type": rd, "n_pairs": n, "median_dim2_minus_WT": med,
                             "P_paired_wilcoxon": p})
    t = pd.DataFrame(rows)
    t["P_paired_wilcoxon_BH"] = np.nan
    for rd in C.READS:
        k = t.read_type == rd
        t.loc[k, "P_paired_wilcoxon_BH"] = S.bh(t.loc[k, "P_paired_wilcoxon"].to_numpy())
    t.to_csv(os.path.join(C.OUT, f"IPO323_{prefix}_body_paired.tsv"), sep="\t", index=False, float_format="%.5g")
    print(t[t.read_type == "unique"].round(3).to_string(index=False))


def ols(X, y):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    dof = len(y) - X.shape[1]
    se = np.sqrt(np.diag((res @ res / dof) * np.linalg.inv(X.T @ X)))
    return beta, se, dof


def ancova(B):
    ba, bi = [], []
    for m in C.MARKS:
        parts = []
        for gt, (par, ev) in C.PAIRS.items():
            a = B[(B.line == par) & (B.mapping == OWN[par]) & B.group.isin(SUBGROUPS + [OTHER])].set_index("copy_id")
            e = B[(B.line == ev) & (B.mapping == OWN[ev]) & B.group.isin(SUBGROUPS + [OTHER])].set_index("copy_id")
            q = pd.DataFrame({"group": a.group, "before": a[m]}).join(e[m].rename("after"), how="inner").dropna()
            parts.append(q.assign(wt=float(gt == "WT")))
            sg = [g for g in SUBGROUPS if (q.group == g).any()]              # groups present (no empty dummy)
            X = np.column_stack([np.ones(len(q)), q.before] + [(q.group == g).to_numpy(float) for g in sg])
            beta, se, dof = ols(X, q.after.to_numpy())
            tc = stats.t.ppf(0.975, dof)
            for k, g in enumerate(sg):
                j = 2 + k
                ba.append({"genotype": gt, "mark": m, "term": g, "reference": OTHER, "coef": beta[j], "se": se[j],
                           "ci_lo": beta[j] - tc * se[j], "ci_hi": beta[j] + tc * se[j],
                           "P": 2 * stats.t.sf(abs(beta[j] / se[j]), dof), "n": len(q),
                           "n_group": int((q.group == g).sum()), "n_reference": int((q.group == OTHER).sum()),
                           "slope_before": beta[1]})
        q = pd.concat(parts, ignore_index=True)
        sg = [g for g in SUBGROUPS if all(((q.group == g) & (q.wt == w)).any() for w in (0.0, 1.0))]
        Gd = [(q.group == g).to_numpy(float) for g in sg]
        X = np.column_stack([np.ones(len(q)), q.before, q.wt, q.before * q.wt] + Gd + [g_ * q.wt.to_numpy() for g_ in Gd])
        beta, se, dof = ols(X, q.after.to_numpy())
        tc = stats.t.ppf(0.975, dof)
        for k, g in enumerate(sg):
            j = 4 + len(sg) + k
            bi.append({"mark": m, "group": g, "reference": OTHER, "interaction_WT_minus_dim2": beta[j], "se": se[j],
                       "ci_lo": beta[j] - tc * se[j], "ci_hi": beta[j] + tc * se[j],
                       "P": 2 * stats.t.sf(abs(beta[j] / se[j]), dof), "n": len(q)})
    BA, BI = pd.DataFrame(ba), pd.DataFrame(bi)
    BA["P_BH"], BI["P_BH"] = S.bh(BA.P), S.bh(BI.P)
    BA.to_csv(os.path.join(C.OUT, "IPO323_lines_body_ancova.tsv"), sep="\t", index=False, float_format="%.5g")
    BI.to_csv(os.path.join(C.OUT, "IPO323_lines_body_interaction.tsv"), sep="\t", index=False, float_format="%.5g")
    print(BA[["genotype", "mark", "term", "n_group", "coef", "P_BH"]].round(3).to_string(index=False))


def main():
    mappability()
    B = pd.read_csv(BODY, sep="\t", low_memory=False)
    levels(B, OWN, "lines")                                    # four lines, each on its own assembly
    levels(B, {C.WT_P: "2wtParent", C.D_P: "2wtParent"}, "parents")   # both parents on the WT parent assembly
    parents_paired(B)
    parents_paired(B, OWN[C.D_P], "lines_parents")
    ancova(B)


if __name__ == "__main__":
    main()
