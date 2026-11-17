#!/usr/bin/env python3
"""Sequence groups of the new IPO323 WT insertions: one row per group (+ one row for the singletons).
Source table for Supplementary Table 4 and Supplementary Fig 4 (built from the LINE_01_insertions.py outputs only).

Columns
  seq_group, n_insertions, families              group (>= 99 % mean pairwise identity, LINE_01 section 4), size,
                                                 TE-family annotations of its insertions (count)
  pop / SC / pop_and_SC                          insertions found only in populations / only in single colonies / both
  R1, R2, R3, replicates_active                  insertions present in each replicate (pop or SC; an insertion in
                                                 > 1 replicate counts in each), replicates with >= 1 insertion
  identity_within_median                         median pairwise identity between members (blastn; pairs aligned over
                                                 >= MIN_COV of the shorter sequence)
  identity_outside_median, outside_pct_aligned   median identity of members to all non-members, over the pairs that
                                                 align (>= MIN_COV); % of member x non-member pairs that align
  length_median, length_sd                       insertion length (bp)
  parent_best_copy, parent_best_family,          closest parental match of the group consensus (megablast against the
  parent_best_identity, parent_best_qcov,        parent assembly; LINE_01 section 5): Earl Grey copy, its family,
  parent_full_ge99                               identity (%), fraction of the consensus covered; number of parental
                                                 loci with a full-length (>= 95 % of the consensus) >= 99 % match
  ORF_aa_median, ORF_aa_max                      longest ATG ORF per insertion (aa; 6 frames)
  n_RT, n_EN, n_RT_and_EN                        insertions whose longest ORF carries an RT (RVT_1) / EN (ERT) domain
Inputs (local/out/LINEs/): 05.LINEs.1_insertion_groups.tsv, _group_replicate_activity.tsv,
  _identity_matrix.tsv, _longest_ORF_per_insertion.tsv, _representative_parent_matches.tsv
Output: local/out/LINEs/LINE_group_table.tsv
Run (after LINE_01_insertions.py): python LINE_02_group_table.py
"""
import os
import re
import numpy as np
import pandas as pd

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
D = os.path.join(LOCAL_OUT, "LINEs")
P = lambda f: os.path.join(D, f"05.LINEs.1_{f}.tsv")
REPS = ["R1", "R2", "R3"]
RT, EN = "RT (RVT_1)", "EN (ERT)"


def gkey(g):
    m = re.match(r"G(\d+)$", str(g))
    return (0, int(m.group(1))) if m else (1, str(g))


def main():
    ig = pd.read_csv(P("insertion_groups"), sep="\t")
    act = pd.read_csv(P("group_replicate_activity"), sep="\t").set_index("seq_group")
    I_ = pd.read_csv(P("identity_matrix"), sep="\t", index_col=0)
    orf = pd.read_csv(P("longest_ORF_per_insertion"), sep="\t").set_index("id")
    pm = pd.read_csv(P("representative_parent_matches"), sep="\t").set_index("seq_group")
    full_col = next((c for c in pm.columns if c.startswith("n_full_ge")), None)

    ig["grp"] = np.where(ig.seq_group.astype(str).str.match(r"G\d+$"), ig.seq_group, "singletons")
    rows = []
    for g in sorted(ig.grp.unique(), key=gkey):
        m = ig[ig.grp == g]
        ids = [i for i in m.id if i in I_.index]
        others = [i for i in I_.index if i not in set(m.id)]
        sub = I_.loc[ids, ids].to_numpy(float)
        within = sub[np.triu_indices(len(ids), 1)] if len(ids) > 1 else np.array([])
        out = I_.loc[ids, others].to_numpy(float).ravel()
        o = orf.reindex(m.id)
        a_key = g if g in act.index else ("singletons" if "singletons" in act.index else None)
        r = {"seq_group": g, "n_insertions": len(m),
             "families": "; ".join(f"{f} ({c})" for f, c in m.family_label.value_counts().items()),
             "pop": int((m.found_in == "pop").sum()), "SC": int((m.found_in == "SC").sum()),
             "pop_and_SC": int((m.found_in == "pop + SC").sum()),
             **{rr: int(act.loc[a_key, rr]) if a_key is not None else np.nan for rr in REPS},
             "replicates_active": act.loc[a_key, "replicates_active"] if a_key is not None and g != "singletons"
             else ",".join(rr for rr in REPS if a_key is not None and act.loc[a_key, rr] > 0),
             "identity_within_median": float(np.nanmedian(within)) if np.isfinite(within).any() else np.nan,
             "identity_outside_median": float(np.nanmedian(out)) if np.isfinite(out).any() else np.nan,
             "outside_pct_aligned": 100 * np.isfinite(out).mean() if len(out) else np.nan,
             "length_median": float(m.length.median()), "length_sd": float(m.length.std(ddof=1)) if len(m) > 1
             else np.nan,
             "ORF_aa_median": float(o.longest_ORF_aa.median()), "ORF_aa_max": float(o.longest_ORF_aa.max()),
             "n_RT": int(o[RT].astype(str).eq("True").sum()) if RT in o.columns else np.nan,
             "n_EN": int(o[EN].astype(str).eq("True").sum()) if EN in o.columns else np.nan,
             "n_RT_and_EN": int((o[RT].astype(str).eq("True") & o[EN].astype(str).eq("True")).sum())
             if RT in o.columns and EN in o.columns else np.nan}
        if g in pm.index:
            b = pm.loc[g]
            r.update({"parent_best_copy": b.best_parent_copy, "parent_best_family": b.best_parent_copy_family,
                      "parent_best_identity": b.best_identity, "parent_best_qcov": b.best_qcov,
                      "parent_full_ge99": int(b[full_col]) if full_col else np.nan})
        else:
            r.update({"parent_best_copy": "", "parent_best_family": "", "parent_best_identity": np.nan,
                      "parent_best_qcov": np.nan, "parent_full_ge99": np.nan})
        rows.append(r)
    t = pd.DataFrame(rows)
    out_f = os.path.join(D, "LINE_group_table.tsv")
    t.to_csv(out_f, sep="\t", index=False, float_format="%.4g")
    print(t.drop(columns=["parent_best_copy"]).to_string(index=False))
    print(f"\nWrote {out_f}")


if __name__ == "__main__":
    main()
