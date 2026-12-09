#!/usr/bin/env python3
"""F_STable3 — sequenced evolved lines (18 °C): CpG methylation, SNPs, SVs and TE calls per sample.

One row per evolved sample (T27 populations, then single colonies), from:
  5mC    local/out/EV_5mC_per_sample.tsv (EV_01_postevol_5mC.py): genome-wide mean CpG methylation and the mean
         over CpG sites in TE loci, each sample on its parent's assembly
  SNPs   local/out/SNP_per_sample_classes.tsv (SNP_01_context.py): novel SNPs (total), C>T/G>A and T>C/A>G
         transitions, transversions
  SVs    novel SVs after the support rule (TE_00_inputs.py; > MIN_READS alt reads and VAF > 5 % in populations /
         > 50 % in single colonies, joint-call AD; BND exempt): local/out/TE/03.T27_18C_novel_SVs.tsv (populations)
         and 03.T27_18C_novel_SVs_SC.tsv (single colonies). other = INV + BND (BND junctions counted once).
  TEs    local/out/TE/05.T27_TE_callers.tsv (TE_01_SV_TE.py): pbsv SVs called as TE, split into TE gains (INS/DUP)
         and TE losses (DEL); TrEMOLO-only TE insertions (not called by pbsv); TE total = all three.
Two steps, as for the figures:
  1. source data : -> figures/source_data_renumbered/F_STable3/F_STable3_evolved_lines.tsv
  2. table       : -> figures/output_renumbered/F_STable3.xlsx (sheet "F_STable3" + "legend")
Usage: python F_STable3.py
FIGURE_INPUTS_ROOT selects prepared external table inputs.
"""
import os
import pandas as pd
from openpyxl.styles import Font

NAME = "F_STable3"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
FIGURE_INPUTS = os.environ.get("FIGURE_INPUTS_ROOT", WP2)
SAMPLES = f"{FIGURE_INPUTS}/data/09_PacBio/FINAL/pacbio_samples.tsv"
TE_DIR = os.path.join(LOCAL_OUT, "TE")
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data_renumbered", NAME)
OUT = os.path.join(FIGDIR, "output_renumbered")

# v2 sample name -> name used by the TE tables (merge pipeline / TrEMOLO); as TE_00_inputs.py NAME_MAP
NAME_MAP = {"2_IPO323+dim2_18C_T27_R3": "2_IPO323_+dim2_18C_T27_R3",
            "4_IR0126B_-dim2_c101_18C_T27_R2": "4_IR0126B_-dim2_18C_T27_R2",
            "4_IR0126B_-dim2_c101_18C_T27_R3": "4_IR0126B_-dim2_18C_T27_R3"}
STRAIN_ORDER = ["IPO323", "3D7", "IR0126B", "IR0148B"]
TYPE_ORDER = {"population": 0, "single colony": 1}
GENOTYPE_ORDER = {"WT": 0, "+dim2": 1, "Δdim2": 1}
COLS = {"strain": "strain", "genotype": "genotype", "dim2_status": "dim2 status", "type": "sample type",
        "replicate": "replicate", "sample": "sample", "parent": "parent sample",
        "mean_meth": "genome-wide 5mC (%)", "te_mean_meth": "TE 5mC (%)",
        "SNPs": "SNPs", "SNPs_CT_GA": "SNPs C>T/G>A", "SNPs_TC_AG": "SNPs T>C/A>G", "SNPs_tv": "SNPs transversions",
        "SVs": "SVs", "SVs_INS": "SVs INS", "SVs_DEL": "SVs DEL", "SVs_DUP": "SVs DUP", "SVs_other": "SVs other (INV, BND)",
        "TE_gain_pbsv": "TE gains, pbsv (INS/DUP)", "TE_loss_pbsv": "TE losses, pbsv (DEL)",
        "TE_TrEMOLO_only": "TE insertions, TrEMOLO only", "TE_total": "TE total"}
STRAIN_NAMES = {"IPO323": "IPO323", "3D7": "ST99CH_3D7", "IR0126B": "IR01_26b", "IR0148B": "IR01_48b"}
TITLE = ("Supplementary Table 3. Methylation, point mutations, structural variants and transposable-element "
         "(TE) insertions in the evolved lines.")
LEGEND = (
    TITLE + " One row per sequenced evolved sample: populations after 27 serial transfers "
    "at 18 °C (T27; replicate lines R1-R3) and single colonies isolated from them; each sample is compared with its "
    "parent (parent sample). Genome-wide 5mC and TE 5mC: mean pb-CpG-tools CpG methylation score over all nuclear "
    "CpG sites and over CpG sites inside annotated TEs (Earl Grey annotation minus coding sequence), on the parent's "
    "assembly. SNPs: SNPs absent from the parent; C>T/G>A and T>C/A>G are the two transition classes "
    "(strand-collapsed), transversions are all four transversion classes. SVs: structural variants (>= 50 bp) of "
    "the joint pbsv call genotyped in the sample and absent from its parent (parent homozygous reference with no "
    "supporting read), supported by > 2 reads and present in > 5% of reads (populations) or > 50% of reads "
    "(single colonies); breakend junctions (>= 1 supporting read, none in the parent; counted once per junction) "
    "are included without the frequency filter. SVs other: inversions and breakend junctions. TE gains / TE losses, "
    "pbsv: novel insertions or duplications / deletions of 200-20,000 bp whose sequence aligns to a TE consensus "
    "sequence (minimap2, >= 70% identity over >= 80% of the SV sequence). TE insertions, TrEMOLO only: TE insertions "
    "detected by TrEMOLO without a corresponding pbsv call, with > 2 supporting reads, frequency > 5% (populations) "
    "or > 50% (single colonies) and no TE call in the parent within 10 bp. TE total: sum of the three TE columns.")


def sv_counts(path):
    sv = pd.read_csv(path, sep="\t")
    t = sv.groupby(["sample", "type"]).size().unstack(fill_value=0)
    t = t.reindex(columns=sorted(set(t.columns) | {"INS", "DEL", "DUP", "INV", "BND"}), fill_value=0)
    return pd.DataFrame({"SVs": t.sum(axis=1), "SVs_INS": t.INS, "SVs_DEL": t.DEL, "SVs_DUP": t.DUP,
                         "SVs_other": t.drop(columns=["INS", "DEL", "DUP"]).sum(axis=1)})


def source_data():
    s = pd.read_csv(SAMPLES, sep="\t")
    s = s[s["type"].isin(TYPE_ORDER)].copy()
    s["replicate"] = s["sample"].str.extract(r"_(R\d)")[0]
    out = s[["strain", "genotype", "dim2_status", "type", "replicate", "sample", "parent_normal"]].rename(
        columns={"parent_normal": "parent"}).reset_index(drop=True)
    key = out["sample"].map(lambda x: NAME_MAP.get(x, x))      # name in the TE tables

    m = pd.read_csv(os.path.join(LOCAL_OUT, "EV_5mC_per_sample.tsv"), sep="\t").set_index("sample")
    for c in ("mean_meth", "te_mean_meth"):
        out[c] = out["sample"].map(m[c])
    snp = pd.read_csv(os.path.join(LOCAL_OUT, "SNP_per_sample_classes.tsv"), sep="\t").set_index("sample")
    for c, lab in (("n_snps", "SNPs"), ("n_ts_CT_GA", "SNPs_CT_GA"), ("n_ts_TC_AG", "SNPs_TC_AG"), ("n_tv", "SNPs_tv")):
        out[lab] = out["sample"].map(snp[c]).fillna(0).astype(int)

    sv = pd.concat([sv_counts(os.path.join(TE_DIR, f)) for f in
                    ("03.T27_18C_novel_SVs.tsv", "03.T27_18C_novel_SVs_SC.tsv")])
    for c in sv.columns:
        out[c] = key.map(sv[c]).fillna(0).astype(int)              # samples without any novel SV: 0

    te = pd.read_csv(os.path.join(TE_DIR, "05.T27_TE_callers.tsv"), sep="\t").set_index("sample")
    missing = sorted(set(key) - set(te.index))
    if missing:
        raise SystemExit(f"ERROR: no TE counts in 05.T27_TE_callers.tsv for {missing}")
    g = lambda col: key.map(te[col]).astype(int)
    out["TE_gain_pbsv"] = g("pbsv + TrEMOLO | gain") + g("pbsv only | gain")
    out["TE_loss_pbsv"] = g("pbsv + TrEMOLO | DEL") + g("pbsv only | DEL")
    out["TE_TrEMOLO_only"] = g("TrEMOLO only | gain") + g("TrEMOLO only | DEL")
    out["TE_total"] = out.TE_gain_pbsv + out.TE_loss_pbsv + out.TE_TrEMOLO_only
    bad = out[(out.TE_gain_pbsv > out.SVs_INS + out.SVs_DUP) | (out.TE_loss_pbsv > out.SVs_DEL)]
    if len(bad):
        print("  WARNING: more pbsv TE calls than SVs of that type:", bad["sample"].tolist())

    out["_t"] = out["type"].map(TYPE_ORDER)
    out["_s"] = out.strain.map({x: i for i, x in enumerate(STRAIN_ORDER)})
    out["_g"] = out.genotype.map(GENOTYPE_ORDER)
    return out.sort_values(["_t", "_s", "_g", "replicate"]).drop(columns=["_t", "_s", "_g"])


def main():
    os.makedirs(SRC, exist_ok=True)
    os.makedirs(OUT, exist_ok=True)
    src = os.path.join(SRC, f"{NAME}_evolved_lines.tsv")
    if os.path.exists(os.path.join(TE_DIR, "05.T27_TE_callers.tsv")):
        source_data().to_csv(src, sep="\t", index=False)
    t = pd.read_csv(src, sep="\t")
    t[["mean_meth", "te_mean_meth"]] = t[["mean_meth", "te_mean_meth"]].round(2)
    xlsx = os.path.join(OUT, f"{NAME}.xlsx")
    with pd.ExcelWriter(xlsx, engine="openpyxl") as xw:
        t.assign(strain=t.strain.map(STRAIN_NAMES)).rename(columns=COLS)[list(COLS.values())] \
            .to_excel(xw, sheet_name=NAME, index=False, startrow=1)
        ws = xw.sheets[NAME]
        ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=len(COLS))
        ws.cell(1, 1, TITLE).font = Font(bold=True)
        pd.DataFrame({"legend": [LEGEND]}).to_excel(xw, sheet_name="legend", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(t.drop(columns=["parent", "dim2_status"]).to_string(index=False))
    print(f"Source data -> {src}\nWrote {xlsx}")


if __name__ == "__main__":
    main()
