#!/usr/bin/env python3
"""F_STable1 — every line used in the study: Dim2 status, what the line is, and which assays it went into.

One row per line: the 8 ancestors first within each strain, then the T27 populations, then the single colonies.
The roster is built from the evolved samples of local/out/TE/05.T27_TE_callers.tsv (TE_01_SV_TE.py) plus the
ancestor of each strain x genotype, so it reconciles with the 36 PacBio libraries of Supp Table 12.

Dim2 status is the functional state, not the genotype label: IPO323 and 3D7 carry a naturally inactive Dim2, so
their WT lines are -dim2 and the complemented lines +dim2; IR0126B and IR0148B carry a functional Dim2, so their
WT lines are +dim2 and the deletion mutants -dim2.

The RNA-seq, ChIP-seq and de-novo-assembly sets are listed here explicitly (RNA / CHIP / ASSEMBLY): they are
decided by hand rather than derived, so they must be edited if the sample set changes.

Steps:
  1. source data : local/out/TE/05.T27_TE_callers.tsv -> figures/source_data_renumbered/F_STable1/F_STable1.tsv
  2. table       : -> figures/output_renumbered/F_STable1.xlsx (sheet "F_STable1" + "legend")
                    and figures/output_renumbered/F_STable1.md
Usage:  python F_STable1.py
WP2 root can be overridden with WP2_ROOT; FINAL/local/out with LOCAL_OUT.
"""
import os
import pandas as pd

NAME = "F_STable1"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
TE_CALLERS = os.path.join(LOCAL_OUT, "TE", "05.T27_TE_callers.tsv")
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data_renumbered", NAME)
OUT = os.path.join(FIGDIR, "output_renumbered")

STRAIN_ORDER = ["IPO323", "3D7", "IR0126B", "IR0148B"]
GENO_LABEL = {("IPO323", "WT"): "WT", ("IPO323", "+dim2"): "+dim2",
              ("3D7", "WT"): "WT", ("3D7", "+dim2"): "+dim2",
              ("IR0126B", "WT"): "WT", ("IR0126B", "-dim2"): "Δdim2",
              ("IR0148B", "WT"): "WT", ("IR0148B", "-dim2"): "Δdim2"}
DIM_STATUS = {"-dim2": "inactive (−dim2)", "+dim2": "active (+dim2)"}
ANCESTOR = {("IPO323", "WT"): "native Dim2, naturally inactive",
            ("IPO323", "+dim2"): "complemented with a functional dim2",
            ("3D7", "WT"): "native Dim2, naturally inactive",
            ("3D7", "+dim2"): "complemented with a functional dim2",
            ("IR0126B", "WT"): "native, functional Dim2",
            ("IR0126B", "-dim2"): "dim2 deletion",
            ("IR0148B", "WT"): "native, functional Dim2",
            ("IR0148B", "-dim2"): "dim2 deletion"}
COLONY = {("3D7", "+dim2"): "c13", ("IR0126B", "-dim2"): "c101", ("IR0148B", "-dim2"): "c219"}

# assay sets, by the line names built below (edit when the sample set changes)
RNA = {"IPO323 WT ancestor", "IPO323 WT 18 °C R3 SC2", "IPO323 +dim2 ancestor", "IPO323 +dim2 18 °C R2 SC1",
       "IR0126B WT ancestor", "IR0126B WT 18 °C R2 SC2", "IR0126B Δdim2 ancestor", "IR0126B Δdim2 18 °C R2 SC3"}
CHIP = {"IPO323 WT ancestor", "IPO323 +dim2 ancestor", "IPO323 WT 18 °C R3 SC2", "IPO323 +dim2 18 °C R2 SC1"}
ASSEMBLY = {"IPO323 WT ancestor", "3D7 WT ancestor", "IR0126B WT ancestor", "IR0148B WT ancestor",
            "IPO323 WT 18 °C R3 SC2", "IPO323 +dim2 18 °C R2 SC1"}
MARKS = "H3K4me2; H3K9me3; H3K27me3; input"

COLS = {"line": "line", "dim2_status": "Dim2 status", "strain": "strain", "genotype": "genotype",
        "sample_type": "sample type", "replicate": "replicate", "description": "description",
        "sequencing": "sequencing"}
LEGEND = ("Supplementary Table 1. Every line used in the study. Dim2 status is the functional state of the methyltransferase, which does "
          "not follow the genotype label: IPO323 and 3D7 carry a naturally inactive Dim2, so their WT lines are "
          "−dim2 and the complemented lines +dim2, whereas IR0126B and IR0148B carry a functional Dim2, so their "
          "WT lines are +dim2 and the deletion mutants −dim2. Evolved lines were propagated at 18 °C for 27 "
          "transfers; T27 populations are the whole evolved population and single colonies were isolated from it. "
          "All 36 lines were sequenced with PacBio HiFi; the lines marked with a de novo assembly, RNA-seq or "
          "ChIP-seq additionally went into those data sets (Supplementary Tables 12–15).")


def sequencing(line):
    out = ["PacBio HiFi" + (" + de novo assembly" if line in ASSEMBLY else "")]
    if line in RNA:
        out.append("RNA-seq")
    if line in CHIP:
        out.append(f"ChIP-seq ({MARKS})")
    return " / ".join(out)


def source_data():
    d = pd.read_csv(TE_CALLERS, sep="\t")
    s = d[["sample", "sample_type", "strain", "genotype", "replicate", "dim2"]].drop_duplicates()
    rows = []
    for st in STRAIN_ORDER:
        genos = ["WT"] + [g for g in s[s.strain == st].genotype.unique() if g != "WT"]
        for gt in genos:
            sub = s[(s.strain == st) & (s.genotype == gt)]
            if sub.empty:
                continue
            gl, dim = GENO_LABEL[(st, gt)], DIM_STATUS[sub.dim2.iloc[0]]
            col = COLONY.get((st, gt))
            rows.append({"line": f"{st} {gl} ancestor", "dim2_status": dim, "strain": st, "genotype": gl,
                         "sample_type": "ancestor", "replicate": "",
                         "description": f"Ancestral line, {ANCESTOR[(st, gt)]}"
                                        + (f" (transformant colony {col})" if col else "")})
            pops = sub[sub.sample_type.str.startswith("pop")].sort_values("replicate")
            scs = sub[~sub.sample_type.str.startswith("pop")].sort_values("replicate")
            for _, r in pops.iterrows():
                rep = r.replicate[1:]
                rows.append({"line": f"{st} {gl} 18 °C R{rep} T27 population", "dim2_status": dim, "strain": st,
                             "genotype": gl, "sample_type": "T27 population", "replicate": f"R{rep}",
                             "description": f"Evolved population, replicate {rep}, after 27 transfers"})
            for _, r in scs.iterrows():
                rep, sc = r.replicate[1:], r["sample"].rsplit("_", 1)[-1]
                rows.append({"line": f"{st} {gl} 18 °C R{rep} {sc}", "dim2_status": dim, "strain": st,
                             "genotype": gl, "sample_type": "single colony", "replicate": f"R{rep}",
                             "description": f"Single colony isolated from the replicate {rep} evolved population"})
    t = pd.DataFrame(rows)
    t["sequencing"] = t.line.map(sequencing)
    return t


def main():
    os.makedirs(SRC, exist_ok=True)
    os.makedirs(OUT, exist_ok=True)
    src = os.path.join(SRC, f"{NAME}.tsv")
    if os.path.exists(TE_CALLERS):
        source_data().to_csv(src, sep="\t", index=False)
    else:
        print(f"  WARNING: {TE_CALLERS} not found — using the existing source data")
    t = pd.read_csv(src, sep="\t", keep_default_na=False)
    md = os.path.join(OUT, f"{NAME}.md")
    with open(md, "w") as f:
        f.write("| Line | Dim2 status | Description | Sequencing |\n|---|---|---|---|\n")
        for _, r in t.iterrows():
            f.write(f"| {r.line} | {r.dim2_status} | {r.description} | {r.sequencing} |\n")
    xlsx = os.path.join(OUT, f"{NAME}.xlsx")
    try:
        with pd.ExcelWriter(xlsx) as xw:
            t.rename(columns=COLS)[list(COLS.values())].to_excel(xw, sheet_name=NAME, index=False)
            pd.DataFrame({"legend": [LEGEND]}).to_excel(xw, sheet_name="legend", index=False)
    except ImportError:                              # no openpyxl in this environment
        xlsx = None
        print("  WARNING: openpyxl is missing, so no .xlsx was written — run this in an environment that has it\n"
              "           (the other F_STable scripts need it too), or: pip install openpyxl")
    print(t[["line", "dim2_status", "sample_type", "sequencing"]].to_string(index=False))
    print(f"\n{len(t)} lines | PacBio {t.sequencing.str.contains('PacBio').sum()}"
          f" | assemblies {t.sequencing.str.contains('assembly').sum()}"
          f" | RNA-seq {t.sequencing.str.contains('RNA').sum()}"
          f" | ChIP-seq {t.sequencing.str.contains('ChIP').sum()}")
    print(f"Source data -> {src}\nWrote {md}" + (f"\nWrote {xlsx}" if xlsx else ""))


if __name__ == "__main__":
    main()
