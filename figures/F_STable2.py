#!/usr/bin/env python3
"""F_STable2 — genome-wide and TE-loci CpG methylation of the parent lines (WT and dim2 mutant of each strain).

One row per strain x dim2 status (the eight sequenced parents), from local/out/5mC_parent_genomewide_perCpG.tsv
(5mC_01_parent_contexts.py): all nuclear CpG sites with a pb-CpG-tools score; mean / median score, % of CpG sites
with score > 50; the same mean over CpG sites inside TE loci (Earl Grey TEs minus CDS, merged).
Two steps, as for the figures:
  1. source data : -> figures/source_data_renumbered/F_STable2/F_STable2.tsv
  2. table       : -> figures/output_renumbered/F_STable2.xlsx (sheet "F_STable2" + "legend")
Usage: python F_STable2.py
"""
import os
import pandas as pd
from openpyxl.styles import Font

NAME = "F_STable2"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
METH = os.path.join(LOCAL_OUT, "5mC_parent_genomewide_perCpG.tsv")
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data_renumbered", NAME)
OUT = os.path.join(FIGDIR, "output_renumbered")

STRAIN_NAMES = {"IPO323": "IPO323", "3D7": "ST99CH_3D7", "IR0126B": "IR01_26b", "IR0148B": "IR01_48b"}
COLS = {"strain": "strain", "genotype": "dim2 status", "role": "WT / mutant", "n_cpg": "CpG sites",
        "mean_meth": "mean 5mC (%)", "median_meth": "median 5mC (%)", "pct_cpg_above_50": "CpGs > 50% (%)",
        "te_n_cpg": "CpG sites in TE loci", "te_mean_meth": "mean 5mC at TE loci (%)"}
DECIMALS = {"mean_meth": 2, "median_meth": 1, "pct_cpg_above_50": 2, "te_mean_meth": 2}
TITLE = "Supplementary Table 2. Genome-wide and TE-associated CpG methylation in the parent lines."
LEGEND = (
    TITLE + " For each strain, the "
    "wild type (WT) and its dim2 mutant (+dim2 complementation in IPO323 and ST99CH_3D7, which naturally lack a "
    "functional dim2; dim2 deletion, -dim2, in IR01_26b and IR01_48b) were sequenced with PacBio HiFi, and CpG "
    "methylation was scored with pb-CpG-tools (model-based pileup, both strands combined) on the strain's WT-parent "
    "assembly. CpG sites: nuclear CpG sites with a methylation score (mitochondrial genome excluded). Mean and "
    "median 5mC: over all these CpG sites, per CpG. CpGs > 50%: share of CpG sites with a score above 50%. CpG sites "
    "in TE loci and mean 5mC at TE loci: the same over CpG sites inside annotated transposable elements (Earl Grey "
    "annotation; overlapping coding sequence removed, overlapping annotations merged).")


def main():
    os.makedirs(SRC, exist_ok=True)
    os.makedirs(OUT, exist_ok=True)
    src = os.path.join(SRC, f"{NAME}.tsv")
    if os.path.exists(METH):
        t = pd.read_csv(METH, sep="\t")
        t["_s"] = t.strain.map({x: i for i, x in enumerate(STRAIN_NAMES)})
        t["_g"] = (t.genotype == "+dim2").astype(int)                  # -dim2 first, as in the paper table
        t = t.sort_values(["_s", "_g"]).drop(columns=["_s", "_g"])
        t["strain"] = t.strain.map(STRAIN_NAMES)
        t[list(COLS)].to_csv(src, sep="\t", index=False)
    t = pd.read_csv(src, sep="\t")
    for c, d in DECIMALS.items():
        t[c] = t[c].round(d)
    t = t.rename(columns=COLS)
    xlsx = os.path.join(OUT, f"{NAME}.xlsx")
    with pd.ExcelWriter(xlsx, engine="openpyxl") as xw:
        t.to_excel(xw, sheet_name=NAME, index=False, startrow=1)
        ws = xw.sheets[NAME]
        ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=len(t.columns))
        ws.cell(1, 1, TITLE).font = Font(bold=True)
        pd.DataFrame({"legend": [LEGEND]}).to_excel(xw, sheet_name="legend", index=False)
    print(t.to_csv(sep="\t", index=False))
    print(f"Source data -> {src}\nWrote {xlsx}")


if __name__ == "__main__":
    main()
