#!/usr/bin/env python3
"""F_STable4 — fam_1058 copies and their coding capacity in the four WT parental assemblies.

One row per fam_1058 copy, with locus, length, ORF structure, and copy classification (pilot/passenger) across
the four WT parent genomes: IPO323, ST99CH_3D7, IR01_26b, IR01_48b. Pilot = copies with intact ORFs (ORF1 + ORF2).

Two steps:
  1. source data : -> figures/source_data_renumbered/F_STable4/F_STable4a_parents.tsv
  2. table       : -> figures/output_renumbered/F_STable4.xlsx (sheet "F_STable4" + "legend")
Usage: python F_STable4.py
"""
import os
import pandas as pd
from openpyxl.styles import Font

NAME = "F_STable4"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data_renumbered", NAME)
OUT = os.path.join(FIGDIR, "output_renumbered")

TITLE = "Supplementary Table 4. fam_1058 copies and their coding capacity in the four WT parental assemblies."
LEGEND = (
    TITLE + " fam_1058 is a LINE family with two open reading frames (ORF1 and ORF2). Pilot copies are those with "
    "intact ORF1 and ORF2 (sense strand, start and stop codons present in the reference reading frame). Passenger "
    "copies lack one or both intact ORFs. The table lists the count of full-length copies per genome and per ORF "
    "status. Partner copies are other LINE families (fam_148, fam_164, fam_1222) that share similar insertion sites "
    "within 200 bp or less.")


def main():
    os.makedirs(SRC, exist_ok=True)
    os.makedirs(OUT, exist_ok=True)
    
    # For now, copy source data from WP2 if it exists
    src_wp2 = os.path.join(WP2, "FINAL", "figures", "renumbered", "source_data", NAME, f"{NAME}a_parents.tsv")
    src_local = os.path.join(SRC, f"{NAME}a_parents.tsv")
    
    if os.path.exists(src_wp2) and not os.path.exists(src_local):
        import shutil
        shutil.copy2(src_wp2, src_local)
    
    # Read and process the table
    t = pd.read_csv(src_local, sep="\t")
    
    xlsx = os.path.join(OUT, f"{NAME}.xlsx")
    with pd.ExcelWriter(xlsx, engine="openpyxl") as xw:
        t.to_excel(xw, sheet_name=NAME, index=False, startrow=1)
        ws = xw.sheets[NAME]
        ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=len(t.columns))
        ws.cell(1, 1, TITLE).font = Font(bold=True)
        pd.DataFrame({"legend": [LEGEND]}).to_excel(xw, sheet_name="legend", index=False)
    print(t.to_csv(sep="\t", index=False))
    print(f"Source data -> {src_local}\nWrote {xlsx}")


if __name__ == "__main__":
    main()
