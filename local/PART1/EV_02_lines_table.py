#!/usr/bin/env python3
"""Evolved lines (18 C): one row per evolved sample — T27 populations first, then single colonies — with parent
growth, post-evolution 5mC, SNP classes, novel SVs by type and novel TE insertions (Supp Table 3).

Inputs (run these first):
  data/09_PacBio/FINAL/pacbio_samples.tsv            sample list, parent, novel SV counts by type (v2 joint pbsv,
                                                     not in the parent)
  local/out/EV_5mC_per_sample.tsv                    EV_01_postevol_5mC.py
  local/out/SNP_per_sample_classes.tsv               SNP_01_context.py
  local/out/TE/05.T27_TE_callers.tsv                 TE_01_SV_TE.py (TE calls per sample, after support and
                                                     parent filters)
  FINAL/PART4/tables/16.ancestor_growth_fits.tsv     growth-model fits of the ancestors, Dec 2023 assay, 18 C,
                                                     96/112 h artefact readings removed (GROWTH_ARTEFACT_REMOVED)

Growth: per line, the 2023-assay fit of its parent strain (GROWTH_STRAIN). r = growth-rate parameter of the
selected model, doubling time = ln 2 / r, K = carrying capacity; generations per transfer = log2(K / inoculum),
total = x N_TRANSFERS. For transformant lines whose isolate is not in the 2023 assay (GROWTH_STRAIN = None) the
range over all transformants of that strain and genotype in the assay is given instead (growth_source column).

TE counts (gains, INS/DUP; losses = DEL kept in separate columns):
  TE_pbsv         pbsv INS called as TE (pbsv + TrEMOLO and pbsv only)
  TE_TrEMOLO      TrEMOLO calls (pbsv + TrEMOLO and TrEMOLO only)
  TE_shared       called by both
  TE_total        unique TE insertions = pbsv + TrEMOLO only
Populations: pbsv TE calls are among the v2 novel SVs; single colonies: taken from the merge files directly
(>= 2 alt reads, parent filter), see TE_01_SV_TE.py.

Output: local/out/EV_lines_table.tsv
Run: python EV_02_lines_table.py      (seconds)
"""
import os
import numpy as np
import pandas as pd
import lib5mc as L

PB = f"{L.WP2}/data/09_PacBio/FINAL"
GROWTH = f"{L.WP2}/FINAL/PART4/tables/16.ancestor_growth_fits.tsv"
OUT = os.path.join(L.LOCAL_OUT, "EV_lines_table.tsv")
N_TRANSFERS = 25   # serial transfers (T27 also counts the glycerol-stock and pre-culture cycles, which had a different inoculum)
GROWTH_TEMP = 18
GROWTH_ARTEFACT_REMOVED = True
# parent sample -> strain name in the 2023 growth assay; None = isolate not identified -> range over transformants
GROWTH_STRAIN = {
    "1-IPO323-WT-PB": "IPO323-WT parent",
    "2-IPO323+dim2-PB": None,
    "5_3D7-WT_parent": "3D7-WT parent",
    "6_3D7+dim2_c13": None,
    "3-IR0126B-WT-PB": "IR26b-WT parent",
    "4-IR0126B-dim2-PB": None,
    "9_IR0148B-WT_parent": "IR48b-WT parent",
    "10_IR0148B-dim2_c219_parent": None,
}
GROWTH_TRANSFORMANT_PREFIX = {   # parent sample -> prefix of its transformants in the growth assay
    "2-IPO323+dim2-PB": "IPO323-dim2 parent ", "6_3D7+dim2_c13": "3D7-dim2 parent ",
    "4-IR0126B-dim2-PB": "IR26b-dim2 parent ", "10_IR0148B-dim2_c219_parent": "IR48b-dim2 parent ",
}
# v2 sample name -> name used by TE_01 (merge pipeline / TrEMOLO)
NAME_MAP = {"2_IPO323+dim2_18C_T27_R3": "2_IPO323_+dim2_18C_T27_R3",
            "4_IR0126B_-dim2_c101_18C_T27_R2": "4_IR0126B_-dim2_18C_T27_R2",
            "4_IR0126B_-dim2_c101_18C_T27_R3": "4_IR0126B_-dim2_18C_T27_R3"}
TYPE_ORDER = {"population": 0, "single colony": 1}
GENOTYPE_ORDER = {"WT": 0, "+dim2": 1, "Δdim2": 1}


def growth_table():
    g = pd.read_csv(GROWTH, sep="\t")
    g = g[(g.temp == GROWTH_TEMP) & (g.experiments.astype(str) == "2023") &
          (g.artefact_points_removed == GROWTH_ARTEFACT_REMOVED)].copy()
    g["doubling_h"] = np.log(2) / g.r_per_h
    g["gen_per_transfer"] = np.log2(g.fold_K_over_inoculum)
    g["generations"] = g.gen_per_transfer * N_TRANSFERS
    rows = {}
    for parent, name in GROWTH_STRAIN.items():
        if name is not None:
            r = g[g.strain == name].iloc[0]
            rows[parent] = {"growth_source": f"{name} (2023, {r.model})", "growth_r_per_h": f"{r.r_per_h:.3f}",
                            "doubling_time_h": f"{r.doubling_h:.1f}", "K_1e6_per_ml": f"{r.K_1e6:.1f}",
                            "generations_per_transfer": f"{r.gen_per_transfer:.1f}",
                            "generations_total": f"{r.generations:.0f}"}
        else:
            t = g[g.strain.str.startswith(GROWTH_TRANSFORMANT_PREFIX[parent])]
            rng = lambda c, f: f"{t[c].min():{f}}–{t[c].max():{f}}"
            rows[parent] = {"growth_source": f"range over {len(t)} transformants (2023): "
                                             + ", ".join(t.strain),
                            "growth_r_per_h": rng("r_per_h", ".3f"), "doubling_time_h": rng("doubling_h", ".1f"),
                            "K_1e6_per_ml": rng("K_1e6", ".1f"),
                            "generations_per_transfer": rng("gen_per_transfer", ".1f"),
                            "generations_total": rng("generations", ".0f")}
    return rows


def main():
    s = pd.read_csv(f"{PB}/pacbio_samples.tsv", sep="\t")
    s = s[s["type"].isin(TYPE_ORDER)].copy()
    s["replicate"] = s["sample"].str.extract(r"_(R\d)")[0]
    out = s[["strain", "genotype", "dim2_status", "type", "replicate", "sample", "parent_normal"]].rename(
        columns={"parent_normal": "parent"})

    gr = growth_table()
    out = out.join(pd.DataFrame([gr.get(p, {}) for p in out.parent], index=out.index))

    m = pd.read_csv(os.path.join(L.LOCAL_OUT, "EV_5mC_per_sample.tsv"), sep="\t").set_index("sample")
    for c in ("parent_mean_meth", "mean_meth", "delta_mean_meth", "te_mean_meth", "delta_te_mean_meth"):
        out[f"5mC_{c}"] = out["sample"].map(m[c]).round(2)

    snp = pd.read_csv(os.path.join(L.LOCAL_OUT, "SNP_per_sample_classes.tsv"), sep="\t").set_index("sample")
    for c, lab in (("n_snps", "SNPs_total"), ("n_ts_CT_GA", "SNPs_C>T/G>A"), ("n_ts_TC_AG", "SNPs_T>C/A>G"),
                   ("n_tv", "SNPs_transversions")):
        out[lab] = out["sample"].map(snp[c]).astype("Int64")

    for c, lab in (("novel_SVs", "SVs_total"), ("novel_INS", "SVs_INS"), ("novel_DEL", "SVs_DEL"),
                   ("novel_DUP", "SVs_DUP"), ("novel_INV", "SVs_INV"), ("novel_other_SV", "SVs_other")):
        out[lab] = pd.to_numeric(s[c], errors="coerce").astype("Int64")

    te = pd.read_csv(os.path.join(L.LOCAL_OUT, "TE", "05.T27_TE_callers.tsv"), sep="\t").set_index("sample")
    key = out["sample"].map(lambda x: NAME_MAP.get(x, x))
    g = lambda col: key.map(te[col]) if col in te.columns else pd.Series(np.nan, index=out.index)
    both, pbsv_only, tre_only = g("pbsv + TrEMOLO | gain"), g("pbsv only | gain"), g("TrEMOLO only | gain")
    out["TE_pbsv"] = (both + pbsv_only).astype("Int64")
    out["TE_TrEMOLO"] = (both + tre_only).astype("Int64")
    out["TE_shared"] = both.astype("Int64")
    out["TE_total"] = (both + pbsv_only + tre_only).astype("Int64")
    out["TE_loss_DEL_total"] = (g("pbsv + TrEMOLO | DEL") + g("pbsv only | DEL") + g("TrEMOLO only | DEL")).astype("Int64")
    missing = out.loc[out.TE_total.isna(), "sample"].tolist()
    if missing:
        print("No TE counts (not in 05.T27_TE_callers.tsv):", missing)

    out["_t"] = out["type"].map(TYPE_ORDER)
    out["_s"] = out.strain.map({s_: i for i, s_ in enumerate(L.STRAIN_ORDER)})
    out["_g"] = out.genotype.map(GENOTYPE_ORDER)
    out = out.sort_values(["_t", "_s", "_g", "replicate"]).drop(columns=["_t", "_s", "_g"])
    out.to_csv(OUT, sep="\t", index=False)
    print("Wrote", OUT, f"({(out['type'] == 'population').sum()} populations, "
                        f"{(out['type'] == 'single colony').sum()} single colonies)")


if __name__ == "__main__":
    main()
