#!/usr/bin/env python3
"""PHENO_02_ancestor_dim2_effect.py -- Part 4 (Supp Note 1, Table 2): phenotype of the dim2 ancestor relative to
the WT ancestor of the same strain, BEFORE the evolution experiment.

Purpose   baseline for Fig 4 / Supp Fig 16: any dim2 effect in the evolved lines has to be read against the effect
          that was already present in the ancestors. Only the selected ancestors (the ones that founded the
          evolved lines) are included.

Data      in vitro   0_invitro_postevol/1_data (raw OD405 2_input/ALL.txt, calibrations, 4_metadata), i.e. the
                     post-evolution batches in which the ancestors were measured ALONGSIDE the evolved lines.
                     Same well -> density -> eAUC steps as 18.phenotype_all_strains.py / PHENO_01:
                     blank correction per plate and time point, density = (OD_blankcorr - intercept) / slope from
                     the line's own calibration in the SAME batch, eAUC = trapezoid 0-144 hpi per well over the
                     time points shared by the dim2 and the WT ancestor of that batch.
          in planta  1_inplanta_postevol/2_results: IPO323 phenotype_inplanta_perleaf.csv (is_parent rows),
                     3D7 / IR0126B / IR0148B the *_with_metadata.csv of their batches (strain *_parent rows).
                     necrosis = necrosis_area_ratio, pycnidia = pycnidia_number / leaf_area_cm2, per leaf.
          18 C fit   PHENO_ancestor_growth_fits.tsv (PART1/PHENO_00, Dec 2023 OGparents assay): K and doubling
                     time of the SELECTED colony only. SELECTED maps the colony ID of Supp Note 1 Table 1 to the
                     "parent N" labels of that assay (N by increasing colony number).

Ratio     dim2 ancestor / WT ancestor of the same strain, in the same batch (in vitro) or the same batch and dpi
          (in planta). Ratio of the medians over wells (in vitro) / of the means over leaves (in planta);
          > 1 = the dim2 ancestor grew more / was more virulent than the WT ancestor.
Tests     Welch t-test of the dim2 against the WT wells / leaves, per strain and measure, BH over all tests
          (lib_stats.bh). NOTE n = wells / leaves, not independent biological replicates: the test says the two
          ancestors differ in that assay, not that the difference is reproducible across experiments.

Output    local/out/PHENO/PHENO_ancestor_dim2_ratio.tsv      per strain and measure: n, medians, ratio, P, P_BH
          local/out/PHENO/PHENO_ancestor_dim2_table.tsv      Supp Note 1 Table 2 as it goes into the manuscript
Usage     python /Users/iglavinchesk/WP2/FINAL/local/PHENO_02_ancestor_dim2_effect.py
"""
import os
import re
import sys
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_stats import bh  # noqa: E402

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
IV = f"{WP2}/0_invitro_postevol/1_data"
IP = f"{WP2}/1_inplanta_postevol/2_results"
OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out") + "/PHENO"
FITS = f"{OUT}/PHENO_ancestor_growth_fits.tsv"

STRAINS = ["IPO323", "3D7", "IR0126B", "IR0148B"]
WT_STATUS = {"IPO323": "-dim2", "3D7": "-dim2", "IR0126B": "+dim2", "IR0148B": "+dim2"}
MUT_LABEL = {"IPO323": "+dim2", "3D7": "+dim2", "IR0126B": "dim2", "IR0148B": "dim2"}
TARGETS = np.array([0, 24, 40, 48, 64, 72, 88, 96, 112, 120, 136, 144])
MAX_HPI = 150
MIN_CAL_R2 = 0.9
NOGROWTH = 0.05
CONDITIONS = {"GPL_18C": "eAUC_18C_pe", "GPL_28C": "eAUC_28C_pe",
              "H2O2": "eAUC_H2O2_pe", "KCl": "eAUC_KCl_pe"}

# ----------------------------------------------------------------------------------------------- colonies
# The Dec 2023 assay labels its transformants "<strain>-dim2 parent N" and recorded no colony IDs. N is assigned
# by increasing colony number, as stated by the experimenter. "selected" is the colony that founded the evolved
# lines; "hyg" and "mc" are the values of Supp Note 1 Table 1 (qPCR of the hygromycin cassette, ELISA of global
# 5mC), entered here so that the table is reproducible from one script.
# IR0148B has FOUR dim2 parents in the assay but only three colonies in Table 1, so parent 4 stays unassigned.
COLONIES = {
    "3D7":     {"prefix": "3D7",    "wt_mc": 0.3, "selected": "c13",
                1: {"id": "c13",  "hyg": "0.88-0.95", "mc": 5.6},
                2: {"id": "c57",  "hyg": "0.80-1.05", "mc": 3.9},
                3: {"id": "c72",  "hyg": "0.70-0.84", "mc": 3.3}},
    "IPO323":  {"prefix": "IPO323", "wt_mc": 1.0, "selected": "c49",
                1: {"id": "c49",  "hyg": None, "mc": 4.3},
                2: {"id": "c63",  "hyg": None, "mc": None},
                3: {"id": "c84",  "hyg": None, "mc": None}},
    "IR0126B": {"prefix": "IR26b",  "wt_mc": 5.2, "selected": "c101",
                1: {"id": "c8",   "hyg": None, "mc": None},
                2: {"id": "c68",  "hyg": None, "mc": None},
                3: {"id": "c101", "hyg": None, "mc": 2.2}},
    "IR0148B": {"prefix": "IR48b",  "wt_mc": 4.8, "selected": "c219",
                1: {"id": "c28",  "hyg": "1.70", "mc": 3.3},
                2: {"id": "c41",  "hyg": "1.02", "mc": 2.4},
                3: {"id": "c219", "hyg": "0.87", "mc": 1.8},
                4: {"id": "unassigned", "hyg": None, "mc": None}}}


def sel_id(base):
    return COLONIES[base]["selected"]


def sel_n(base):
    for k, v in COLONIES[base].items():
        if isinstance(k, int) and v["id"] == COLONIES[base]["selected"]:
            return k
    return np.nan


def colony(base, n):
    return COLONIES[base].get(n, {"id": "unassigned", "hyg": None, "mc": None})


def wt_name(base):
    return f"{COLONIES[base]['prefix']}-WT parent"


def dim2_name(base, n):
    return f"{COLONIES[base]['prefix']}-dim2 parent {n}"


# the Dec 2023 assay: eight conditions, each a 0-144 h course on plates P1 and P2. The temperature plates are
# labelled <T>C for 0-88 h and T<T> for 96-144 h; the stress plates keep one label throughout.
OG_CONDITIONS = {"12C": "eAUC_12C", "T12": "eAUC_12C", "18C": "eAUC_18C", "T18": "eAUC_18C",
                 "25C": "eAUC_25C", "T25": "eAUC_25C", "28C": "eAUC_28C", "T28": "eAUC_28C",
                 "H2O2": "eAUC_H2O2_2023", "KCl": "eAUC_KCl_2023", "SA": "eAUC_SA", "pH4.5": "eAUC_pH4.5"}
OG_ARTEFACT = {"eAUC_18C": {96, 112}}      # plate-wide artefact of the 18 C plates, as left out of the PHENO_00 fit
OG_COLS = ["eAUC_12C", "eAUC_18C", "eAUC_25C", "eAUC_28C", "eAUC_H2O2_2023", "eAUC_KCl_2023",
           "eAUC_SA", "eAUC_pH4.5", "K", "doubling_time_h"]
PE_COLS = ["eAUC_18C_pe", "eAUC_28C_pe", "eAUC_H2O2_pe", "eAUC_KCl_pe", "necrosis", "pycnidia"]
LABEL = {"eAUC_12C": "12 C", "eAUC_18C": "18 C", "eAUC_25C": "25 C", "eAUC_28C": "28 C",
         "eAUC_H2O2_2023": "H2O2", "eAUC_KCl_2023": "KCl", "eAUC_SA": "SA", "eAUC_pH4.5": "pH 4.5",
         "K": "K", "doubling_time_h": "Doubling time",
         "eAUC_18C_pe": "18 C", "eAUC_28C_pe": "28 C", "eAUC_H2O2_pe": "H2O2", "eAUC_KCl_pe": "KCl",
         "necrosis": "Necrosis", "pycnidia": "Pycnidia"}


# ------------------------------------------------------------------------------------------- names
def parse_name(s):
    """in vitro plate name -> strain, dim2 status, ancestor yes/no"""
    s2 = s.replace("IR26b", "IR0126B").replace("IR48b", "IR0148B")
    m = re.match(r"^(IPO323|3D7|IR0126B|IR0148B|ISY92)", s2)
    if not m:
        return None
    return dict(base=m.group(1), parent="parent" in s2.lower(), mutant=("+dim2" in s2) or ("-dim2" in s2))


def status(base, mutant):
    wt = WT_STATUS[base]
    return ("+dim2" if wt == "-dim2" else "-dim2") if mutant else wt


# ------------------------------------------------------------------------------------------- in vitro
def calibration():
    """per line and calibration plate: OD = intercept + slope * spores/mL (blank-corrected, BLANK of the same row)"""
    c = pd.read_csv(f"{IV}/3_calibrations/calibrations.txt", sep="\t", header=None, dtype=str,
                    names=["date", "hour", "name", "Row", "Col", "OD405", "names", "PlateID_short", "PlateID", "x"])
    c["OD"] = pd.to_numeric(c.OD405.str.replace(",", "."), errors="coerce")
    cs = pd.read_csv(f"{IV}/4_metadata/Metadata_calib_strains.txt", sep="\t", dtype=str)
    cp = pd.read_csv(f"{IV}/4_metadata/Metadata_calib_plates.txt", sep="\t", dtype=str)
    c = c.merge(cs, on=["PlateID", "Col"]).merge(cp, on=["Col", "Row"])
    c["conc"] = pd.to_numeric(c.concentration, errors="coerce")
    bl = c[c.Strain == "BLANK"].groupby(["PlateID", "Row"]).OD.mean().rename("bl")
    c = c[c.Strain != "BLANK"].join(bl, on=["PlateID", "Row"])
    c["odn"] = np.maximum(c.OD - c.bl, 0)
    m = c.dropna(subset=["conc", "odn"]).groupby(["Strain", "PlateID", "conc"]).odn.mean().reset_index()
    rows = []
    for (s, p), g in m.groupby(["Strain", "PlateID"]):
        if len(g) < 3:
            continue
        slope, icpt = np.polyfit(g.conc, g.odn, 1)
        rows.append(dict(Strain=s, cal_plate=p, cal_batch=p.split(".")[0].split("_")[0], slope=slope,
                         intercept=icpt, cal_R2=np.corrcoef(g.conc, g.odn)[0, 1] ** 2))
    cal = pd.DataFrame(rows)
    return cal.groupby(["Strain", "cal_batch"], as_index=False).agg(
        slope=("slope", "mean"), intercept=("intercept", "mean"), cal_R2=("cal_R2", "min"),
        cal_plate=("cal_plate", "+".join))


def wells():
    """per well and time point: blank-corrected OD (odn) and spore density (dens), ancestors only"""
    a = pd.read_csv(f"{IV}/2_input/ALL.txt", sep="\t", header=None, dtype=str,
                    names=["date", "hour", "name", "Row", "Col", "OD405", "names", "Plate", "PlateID", "HPI"])
    a["PlateID"] = a.PlateID.str.replace("_KCL", "_KCl").str.replace("_28G", "_28C")
    a["Col"] = a.Col.astype(int)
    a["OD"] = pd.to_numeric(a.OD405.str.replace(",", "."), errors="coerce")
    plates = pd.read_csv(f"{IV}/4_metadata/Metadata_plates.txt", sep="\t", dtype=str)
    strains = pd.read_csv(f"{IV}/4_metadata/Metadata_strains.txt", sep="\t",
                          dtype={"Strain": str, "Row": str, "Plate": str})
    strains["Col"] = pd.to_numeric(strains.Col, errors="coerce")
    a = a.merge(plates, on=["PlateID", "Plate"]).merge(strains, on=["Plate", "Row", "Col"])
    a = a[~a.Strain.isin(["X", "0"]) & a.Strain.notna()]
    a = a[~((a.Row.isin(["G", "F"])) & (a.Col == 12) & (a.Plate == "B6.1"))]
    a["t"] = pd.to_datetime(a.date + " " + a.hour, format="%Y-%m-%d %H:%M")
    a["hpi_raw"] = (a.t - a.groupby("PlateID").t.transform("min")).dt.total_seconds() / 3600
    a["hpi"] = TARGETS[np.abs(a.hpi_raw.values[:, None] - TARGETS[None, :]).argmin(1)]
    a = a[a.hpi_raw <= MAX_HPI]
    blank = a[a.Strain == "BLANK"].groupby(["PlateID", "hpi"]).OD.mean().rename("blank")
    a = a[a.Strain != "BLANK"].join(blank, on=["PlateID", "hpi"])
    a = a[a.blank.notna()]
    a["well"] = a.Row + a.Col.astype(str)
    w = a.groupby(["Plate", "PlateID", "condition", "Strain", "well", "hpi"]).agg(
        OD=("OD", "median"), blank=("blank", "first")).reset_index()
    w["odn"] = np.maximum(w.OD - w.blank, 0)
    w["batch"] = w.Plate.str.split(".").str[0]
    meta = {s: parse_name(s) for s in w.Strain.unique()}
    w = w[w.Strain.map(lambda s: meta[s] is not None)]
    for k in ("base", "parent", "mutant"):
        w[k] = w.Strain.map(lambda s: meta[s][k])
    w = w[w.parent & w.base.isin(STRAINS)]                          # ancestors of the four strains only
    cal = calibration()
    w = w.merge(cal, left_on=["Strain", "batch"], right_on=["Strain", "cal_batch"], how="left")
    miss = sorted(set(w[w.slope.isna()].Strain))
    if miss:
        print("  no calibration in the same batch (-> no density):", miss)
    w["dens"] = np.maximum((w.odn - w.intercept) / w.slope, 0)
    w.loc[w.slope <= 0, "dens"] = np.nan
    return w


def eauc_per_well(g, times):
    """trapezoid 0-144 hpi per well over `times`; one value per well"""
    out = {}
    for (pid, well), x in g[g.hpi.isin(times)].groupby(["PlateID", "well"]):
        x = x.sort_values("hpi")
        if len(x) < 2 or x.dens.isna().any():
            continue
        t, y = x.hpi.values.astype(float), x.dens.values
        out[(pid, well)] = float(np.sum(np.diff(t) * (y[:-1] + y[1:]) / 2))
    return pd.Series(out, dtype=float)


def grew(g):
    """OD gained over the assay (median over wells); < NOGROWTH = no detectable growth"""
    return float(g.sort_values("hpi").groupby(["PlateID", "well"]).odn.agg(
        lambda v: v.max() - v.iloc[0]).median())


def invitro():
    w = wells()
    rows = []
    for (cond, meas) in CONDITIONS.items():
        for base in STRAINS:
            g = w[(w.condition == cond) & (w.base == base)]
            mut, wt = g[g.mutant], g[~g.mutant]
            if mut.empty or wt.empty:
                print(f"  in vitro {meas} {base}: ancestor missing -> skipped")
                continue
            for batch in sorted(set(mut.batch) & set(wt.batch)):
                m, p = mut[mut.batch == batch], wt[wt.batch == batch]
                times = sorted(set(m.hpi) & set(p.hpi))
                em, ep = eauc_per_well(m, times), eauc_per_well(p, times)
                if em.empty or ep.empty:
                    continue
                flag = []
                gm, gp = grew(m), grew(p)
                if min(gm, gp) < NOGROWTH:
                    # kept, not dropped: poor growth under stress is itself a phenotype, but a ratio taken
                    # against an ancestor that barely grew is not interpretable as a fold change
                    flag.append("no growth in the %s ancestor" % ("dim2" if gm < gp else "WT"))
                if min(m.cal_R2.iloc[0], p.cal_R2.iloc[0]) < MIN_CAL_R2:
                    flag.append("calibration R2 < %.2f" % MIN_CAL_R2)
                sr = m.slope.iloc[0] / p.slope.iloc[0]
                if not (0.25 <= sr <= 4):
                    flag.append("slope ratio %.2f" % sr)
                t, P = ttest_ind(em.values, ep.values, equal_var=False)
                rows.append(dict(source="post-evol batches", strain=base, colony=sel_id(base),
                                 parent_n=sel_n(base), measure=meas, batch=batch,
                                 dim2_line=m.Strain.iloc[0], wt_line=p.Strain.iloc[0],
                                 n_dim2=len(em), n_wt=len(ep),
                                 median_dim2=float(np.median(em)), median_wt=float(np.median(ep)),
                                 ratio=float(np.median(em) / np.median(ep)), P=float(P),
                                 n_timepoints=len(times), flag="; ".join(flag)))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------- in planta
INPLANTA_FILES = ["SS_B1_IPO323_inplanta_with_metadata.csv", "SS_B7_IPO323_SC_inplanta_with_metadata.csv",
                  "SS_B5_3D7_inplanta_septoSympto_with_metadata.csv", "SS_B2_IR26b_inplanta_with_metadata.csv",
                  "SS_B6_IR26b_SC_inplanta_with_metadata.csv", "IR48b_merged_inplanta_with_metadata.csv"]


def inplanta():
    """ancestors only (strain *_parent rows). phenotype_inplanta_perleaf.csv holds no ancestor rows (the Rmd drops
    them after dividing by them), so all four strains come from the per-batch septoSympto tables. Ancestors have
    no evol_temp, so no temperature filter applies to them."""
    rows = []
    for f in INPLANTA_FILES:
        path = f"{IP}/{f}"
        if not os.path.exists(path):
            print(f"  in planta: {f} missing -> skipped")
            continue
        d = pd.read_csv(path)
        d = d[d.strain.notna() & d.leaf.str.match(r"^postEvol_\d+dpi_B\d+_")].copy()
        d["batch"] = d.leaf.str.extract(r"^postEvol_(\d+dpi_B\d+)_")[0]
        d["pyc"] = d.pycnidia_number / d.leaf_area_cm2
        s = d.strain.str.replace("IR26b", "IR0126B").str.replace("IR48b", "IR0148B")
        d["base"] = s.str.extract(r"^(IPO323|3D7|IR0126B|IR0148B)")[0]
        d["mutant"] = s.str.contains("dim2") & ~s.str.contains("WT")
        d = d[s.str.contains("parent", case=False) & d.base.notna()]
        for (batch, base), g in d.groupby(["batch", "base"]):
            m, p = g[g.mutant], g[~g.mutant]
            if m.empty or p.empty:
                print(f"  in planta {base} {batch} ({f}): only one ancestor genotype -> skipped")
                continue
            for meas, col in (("necrosis", "necrosis_area_ratio"), ("pycnidia", "pyc")):
                x, y = m[col].dropna(), p[col].dropna()
                if len(x) < 2 or len(y) < 2:
                    continue
                t, P = ttest_ind(x, y, equal_var=False)
                rows.append(dict(source="in planta", strain=base, colony=sel_id(base),
                                 parent_n=sel_n(base), measure=meas, batch=batch,
                                 dim2_line=m.strain.iloc[0], wt_line=p.strain.iloc[0],
                                 n_dim2=len(x), n_wt=len(y),
                                 median_dim2=float(x.mean()), median_wt=float(y.mean()),
                                 ratio=float(x.mean() / y.mean()), P=float(P),
                                 n_timepoints=np.nan, flag=""))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------- Dec 2023 assay, all colonies
def og_invitro():
    """every transformant colony of the Dec 2023 assay against the WT ancestor of its strain, in all eight
    conditions of that assay. eAUC = trapezoid per well over the time points shared by the colony and the WT
    ancestor; wells of plates P1 and P2 are pooled (they are replicate plates of one assay)."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
    import PHENO_00_ancestor_growth as OG                                     # plate reader + calibration
    W = OG.wells(OG.calibrations(), labels=set(OG_CONDITIONS))
    if W.empty:
        print("  Dec 2023 assay: no plates read -> skipped")
        return pd.DataFrame()
    W["measure"] = W.condition.map(OG_CONDITIONS)
    rows = []
    for base in STRAINS:
        wt = W[W.strain == wt_name(base)]
        if wt.empty:
            print(f"  Dec 2023 assay: no WT ancestor for {base} -> skipped")
            continue
        for n in sorted(k for k in COLONIES[base] if isinstance(k, int)):
            mut = W[W.strain == dim2_name(base, n)]
            if mut.empty:
                continue
            cid = colony(base, n)["id"]
            for meas in sorted(set(mut.measure) & set(wt.measure)):
                m, p = mut[mut.measure == meas], wt[wt.measure == meas]
                times = sorted((set(m.hpi) & set(p.hpi)) - OG_ARTEFACT.get(meas, set()))
                em, ep = og_eauc(m, times), og_eauc(p, times)
                if em.empty or ep.empty:
                    continue
                t, P = ttest_ind(em.values, ep.values, equal_var=False)
                rows.append(dict(source="Dec 2023", strain=base, colony=cid, parent_n=n, measure=meas,
                                 batch="OGparents", dim2_line=dim2_name(base, n), wt_line=wt_name(base),
                                 n_dim2=len(em), n_wt=len(ep),
                                 median_dim2=float(np.median(em)), median_wt=float(np.median(ep)),
                                 ratio=float(np.median(em) / np.median(ep)), P=float(P),
                                 n_timepoints=len(times),
                                 flag="colony not in Supp Note 1 Table 1" if cid == "unassigned" else ""))
    return pd.DataFrame(rows)


def og_eauc(g, times):
    """trapezoid over `times`, one value per well"""
    out = {}
    for well, x in g[g.hpi.isin(times)].groupby("well"):
        x = x.sort_values("hpi")
        if len(x) < 2 or x.d_1e6_per_ml.isna().any():
            continue
        t, y = x.hpi.values.astype(float), x.d_1e6_per_ml.values
        out[well] = float(np.sum(np.diff(t) * (y[:-1] + y[1:]) / 2))
    return pd.Series(out, dtype=float)


def growth_18C():
    """K and doubling time of every colony against the WT ancestor of its strain (Dec 2023 assay, PHENO_00 fit)"""
    if not os.path.exists(FITS):
        print(f"  {FITS} missing -> no K / doubling time (run PART1/PHENO_00 first)")
        return pd.DataFrame()
    f = pd.read_csv(FITS, sep="\t").set_index("strain")
    rows = []
    for base in STRAINS:
        for n in sorted(k for k in COLONIES[base] if isinstance(k, int)):
            dn, wn = dim2_name(base, n), wt_name(base)
            if dn not in f.index or wn not in f.index:
                continue
            for meas, col in (("K", "K_1e6"), ("doubling_time_h", "doubling_time_h")):
                d, p = f.at[dn, col], f.at[wn, col]
                rows.append(dict(source="Dec 2023", strain=base, colony=colony(base, n)["id"], parent_n=n,
                                 measure=meas, batch="OGparents", dim2_line=dn, wt_line=wn,
                                 n_dim2=np.nan, n_wt=np.nan, median_dim2=d, median_wt=p,
                                 ratio=d / p if np.isfinite([d, p]).all() else np.nan,
                                 P=np.nan, n_timepoints=np.nan,
                                 flag="" if np.isfinite([d, p]).all() else "fit unreliable (no plateau)"))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------- table
def stars(q):
    """as in Fig3 / SuppFig9: BH-corrected P"""
    if not np.isfinite(q):
        return ""
    return "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else "n.s."


def cell(g):
    """'ratio (min-max) stars', with + when an ancestor did not grow in one of the batches"""
    g = g[g.ratio.notna()]
    if g.empty:
        return "n.d.", []
    ratio = float(np.median(g.ratio))
    q = float(np.nanmax(g.P_BH)) if g.P_BH.notna().any() else np.nan
    mark = " +" if any(g.flag.fillna("").str.contains("no growth")) else ""
    rng = "" if len(g) < 2 else " (%.2f-%.2f)" % (g.ratio.min(), g.ratio.max())
    notes = sorted({x for x in g.flag.fillna("") if x})
    return f"{ratio:.2f}{rng} {stars(q)}{mark}".strip(), notes


def final_table(R):
    """Supp Note 1 Table 2: one row per transformant colony, its HYG copy number and 5mC (Table 1) next to its
    phenotype relative to the WT ancestor of the same strain. The Dec 2023 columns cover every colony; the
    post-evolution columns and in planta exist only for the colony that founded the evolved lines."""
    rows = []
    for base in STRAINS:
        for n in sorted(k for k in COLONIES[base] if isinstance(k, int)):
            c = colony(base, n)
            sel = c["id"] == COLONIES[base]["selected"]
            row = {"Strain": base, "Colony": c["id"], "Assay label": f"parent {n}",
                   "Founded evolved lines": "yes" if sel else "no",
                   "Comparison": f"{MUT_LABEL[base]} / {WT_STATUS[base]} ancestor",
                   "Relative HYG copy number": c["hyg"] or "n.a.",
                   "5mC WT (%)": COLONIES[base]["wt_mc"],
                   "5mC colony (%)": c["mc"] if c["mc"] is not None else "n.a."}
            notes = []
            g0 = R[(R.strain == base) & (R.colony == c["id"])]
            for meas in OG_COLS:                                   # Dec 2023: every colony
                v, nt = cell(g0[(g0.measure == meas) & (g0.source == "Dec 2023")])
                row["2023 " + LABEL[meas]] = v
                notes += [f"{LABEL[meas]}: {x}" for x in nt]
            for meas in PE_COLS:                                   # post-evolution batches: selected colony only
                v, nt = cell(g0[(g0.measure == meas) & (g0.source != "Dec 2023")])
                row["post-evol " + LABEL[meas]] = v if sel else "n.m."
                if sel:
                    notes += [f"{LABEL[meas]}: {x}" for x in nt]
            row["Note"] = "; ".join(notes)
            rows.append(row)
    return pd.DataFrame(rows)
def main():
    os.makedirs(OUT, exist_ok=True)
    R = pd.concat([og_invitro(), growth_18C(), invitro(), inplanta()], ignore_index=True)
    R["P_BH"] = np.nan
    ok = R.P.notna()
    R.loc[ok, "P_BH"] = bh(R.loc[ok, "P"].values)
    R = R.sort_values(["source", "strain", "parent_n", "measure", "batch"])
    R.to_csv(f"{OUT}/PHENO_ancestor_dim2_ratio.tsv", sep="\t", index=False, float_format="%.6g")
    T = final_table(R)
    T.to_csv(f"{OUT}/PHENO_ancestor_dim2_table.tsv", sep="\t", index=False)
    print(f"  {len(R)} comparisons -> {OUT}/PHENO_ancestor_dim2_ratio.tsv")
    print(f"  {len(T)} table rows  -> {OUT}/PHENO_ancestor_dim2_table.tsv")
    print(R[["source", "strain", "colony", "measure", "batch", "n_dim2", "n_wt", "ratio", "P_BH",
             "flag"]].to_string(index=False))


if __name__ == "__main__":
    main()
