#!/usr/bin/env python3
"""PHENO_01_phenotypes.py — phenotypes of the IPO323 lines evolved at 18 °C relative to their own parent (Supp Fig 16).

Lines     IPO323 WT (= -dim2) and +dim2 lines evolved at 18 °C: T27 populations (R1-R3) and the single colonies.
          Every value is evolved / parent of the same genotype; log2 of that ratio is what is plotted and tested.

In vitro  raw OD405 (0_invitro_postevol/1_data: 2_input/ALL.txt, 3_calibrations/calibrations.txt, 4_metadata/), the
          pipeline of FINAL/PART4/18.phenotype_all_strains.py (which replaces AUC_Luis.rmd: correct inverse of the
          calibration fit, plate BF blanks, "KCL" plate IDs, per-batch calibration):
  wells        per plate and time point blank-corrected (mean of the BLANK wells, negatives -> 0); time points snapped
               to the nominal hpi (TARGETS), reads after 150 h dropped; replicate reads of a well = median
  density      spores / mL = (OD_blankcorr - intercept) / slope from the line's own dilution series on the calibration
               plate of the same batch (B2, B5 = B5.1 + B5.2, B6, BF); two plates of one batch -> mean of the fits
  eAUC         trapezoid over the time points shared by the line and its parent, per well; ratio = median of the
               line's wells / median of the parent's wells, parent measured in the same batch and condition.
               Conditions: GPL 18 °C, GPL 28 °C, H2O2, KCl. A line measured in several batches -> median of its
               batch ratios (n_batches).
  flags        "no growth at GPL 18 °C" (median OD gained over the assay < NOGROWTH in the line or its parent:
               inoculation failure) and "calibration" (R2 < MIN_CAL_R2 or slope ratio line / parent outside 0.25-4)
               -> use = False (kept in the table, left out of the figure and the tests)
  kinetics     batch B5, GPL 18 °C (lib_growth, shared with PHENO_00): median density over the wells per time
               point up to the peak, logistic fit y = K / (1 + ((K - Y0) / Y0) exp(-r t)), Y0 = 0.25 x 10^6 / mL,
               least squares from a grid of starts (best SSR); fit_reliable = K < 0.95 x the upper bound and K <= 5 x
               the highest observed density (WT R2 SC1: no plateau -> K / r not estimated).
               K ratio = K line / K parent; doubling speed = doubling time parent / doubling time line (> 1 = faster)
EC50 and  not recomputed here: EC50 (bixafen, propiconazole; evolved / parent EC50, > 1 = more tolerant) from EC50.Rmd
in planta (2_ec50_postevol/1_data/4_output/merged_eAUC_EC50_per_line.csv); necrosis and pycnidia density (leaf /
          mean of the parent of the same batch, mean over leaves) from analyze_inplanta.Rmd
          (1_inplanta_postevol/2_results/phenotype_source_wide.csv)
Tests     per measure and sample type (populations, single colonies separately; n = 3 lines per genotype, 2 where a
          value is missing):
            WT vs +dim2        Welch t-test of the log2 ratios, BH separately over panels a-c and panel d,
                               including both sample types in each family
            evolved vs parent  one-sample t-test of the log2 ratio against 0, BH over all measures x sample types x genotypes
          Single colonies are not independent of the population of the same replicate; n = 3 gives little power.
Outputs   FINAL/local/out/PHENO/
  PHENO_per_line.tsv            one row per line x measure: label, geno, stype, rep, sc, measure, ratio, log2_ratio,
                                use, flag, source (+ in vitro: batches, wells, calibration R2)
  PHENO_growth_kinetics_18C.tsv per line and parent: K, r, doubling time, fit R2, reliability, ratios to the parent
  PHENO_eAUC_batches.tsv        in vitro eAUC per line x condition x batch (before the batch median)
  PHENO_stats.tsv               the tests above
Usage     python PHENO_01_phenotypes.py        (WP2 root from $WP2_ROOT, default /Users/iglavinchesk/WP2)
"""
import os
import re
import sys
import numpy as np
import pandas as pd
from scipy.stats import ttest_1samp, ttest_ind

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_stats import bh  # noqa: E402
import lib_growth as G        # noqa: E402  logistic fit shared with PHENO_00 (ancestors)

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
IV = f"{WP2}/0_invitro_postevol/1_data"
EC50_CSV = f"{WP2}/2_ec50_postevol/1_data/4_output/merged_eAUC_EC50_per_line.csv"
PLANTA_CSV = f"{WP2}/1_inplanta_postevol/2_results/phenotype_source_wide.csv"
OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out") + "/PHENO"

TARGETS = np.array([0, 24, 40, 48, 64, 72, 88, 96, 112, 120, 136, 144])   # nominal hpi
MAX_HPI = 150
MIN_CAL_R2 = 0.9
NOGROWTH = 0.05
CONDITIONS = {"GPL_18C": "eAUC_18C", "GPL_28C": "eAUC_28C", "H2O2": "eAUC_H2O2", "KCl": "eAUC_KCl"}
KIN_BATCH = "B5"
Y0 = G.Y0                        # 10^6 spores / mL at t = 0
PARENTS = {"WT": "IPO323_WT_parent", "+dim2": "IPO323+dim2_parent"}
RMD_MEASURES = {"Bix": "EC50_bixafen", "Prop": "EC50_propiconazole",
                "necrosis_parent_ratio_mean": "necrosis", "pycnidia_parent_ratio_mean": "pycnidia"}
PANEL_ABC_MEASURES = ["eAUC_18C", "K", "doubling_speed"]
PANEL_D_MEASURES = ["eAUC_28C", "eAUC_H2O2", "eAUC_KCl", "EC50_bixafen", "EC50_propiconazole",
                    "necrosis", "pycnidia"]
MEASURES = PANEL_ABC_MEASURES + PANEL_D_MEASURES                                   # order of Supp Fig 16
GENOS = ["WT", "+dim2"]


# ----------------------------------------------------------------------------------------------- line names
def parse_iv(s):
    """in vitro strain name, e.g. IPO323+dim2_18C_R1_SC3 / IPO323_WT_18C_R2 / IPO323_WT_parent"""
    m = re.match(r"^IPO323(_WT|\+dim2)_(parent|(18C|28C)_R(\d)(?:_(SC\d+))?)$", s)
    if not m:
        return None
    geno = "WT" if m.group(1) == "_WT" else "+dim2"
    if m.group(2) == "parent":
        return dict(geno=geno, parent=True, temp=None, rep=None, sc="")
    return dict(geno=geno, parent=False, temp=m.group(3), rep="R" + m.group(4), sc=m.group(5) or "")


def parse_key(k):
    """Rmd join key, e.g. IPO323_+dim2_18C_SC1_2 / IPO323_-dim2_18C_T27_1"""
    m = re.match(r"^IPO323_([+-])dim2_(18C|28C)_(T27|SC\d+)_(\d)$", str(k))
    if not m:
        return None
    return dict(geno="+dim2" if m.group(1) == "+" else "WT", temp=m.group(2), rep="R" + m.group(4),
                sc="" if m.group(3) == "T27" else m.group(3))


def label(geno, rep, sc):
    return f"{geno} 18C {rep} " + (sc if sc else "pop")


# ----------------------------------------------------------------------------------------------- in vitro
def calibration():
    """per line and batch: linear fit blank-corrected OD405 = intercept + slope * spores / mL"""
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
        rows.append(dict(Strain=s, cal_plate=p, cal_batch=p.split(".")[0].split("_")[0], slope=slope, intercept=icpt,
                         cal_R2=np.corrcoef(g.conc, g.odn)[0, 1] ** 2))
    return pd.DataFrame(rows).groupby(["Strain", "cal_batch"], as_index=False).agg(
        slope=("slope", "mean"), intercept=("intercept", "mean"), cal_R2=("cal_R2", "min"),
        cal_plate=("cal_plate", "+".join))


def wells():
    """IPO323 parents and 18 °C lines: per well and nominal time point, blank-corrected OD (odn) and density (dens)"""
    a = pd.read_csv(f"{IV}/2_input/ALL.txt", sep="\t", header=None, dtype=str,
                    names=["date", "hour", "name", "Row", "Col", "OD405", "names", "Plate", "PlateID", "HPI"])
    a["PlateID"] = a.PlateID.str.replace("_KCL", "_KCl").str.replace("_28G", "_28C")
    a["Col"] = a.Col.astype(int)
    a["OD"] = pd.to_numeric(a.OD405.str.replace(",", "."), errors="coerce")
    plates = pd.read_csv(f"{IV}/4_metadata/Metadata_plates.txt", sep="\t", dtype=str)
    strains = pd.read_csv(f"{IV}/4_metadata/Metadata_strains.txt", sep="\t", dtype={"Strain": str, "Row": str, "Plate": str})
    strains["Col"] = pd.to_numeric(strains.Col, errors="coerce")
    a = a.merge(plates, on=["PlateID", "Plate"]).merge(strains, on=["Plate", "Row", "Col"])
    a = a[~a.Strain.isin(["X", "0"]) & a.Strain.notna()]
    a = a[~(a.Row.isin(["G", "F"]) & (a.Col == 12) & (a.Plate == "B6.1"))]          # as in AUC_Luis.rmd
    a["t"] = pd.to_datetime(a.date + " " + a.hour, format="%Y-%m-%d %H:%M")
    a["hpi_raw"] = (a.t - a.groupby("PlateID").t.transform("min")).dt.total_seconds() / 3600
    a["hpi"] = TARGETS[np.abs(a.hpi_raw.values[:, None] - TARGETS[None, :]).argmin(1)]
    a = a[a.hpi_raw <= MAX_HPI]
    blank = a[a.Strain == "BLANK"].groupby(["PlateID", "hpi"]).OD.mean().rename("blank")
    a = a[a.Strain != "BLANK"].join(blank, on=["PlateID", "hpi"])
    a = a[a.blank.notna()]
    meta = {s: parse_iv(s) for s in a.Strain.unique()}
    a = a[a.Strain.map(lambda s: meta[s] is not None and (meta[s]["parent"] or meta[s]["temp"] == "18C"))]
    a["well"] = a.Row + a.Col.astype(str)
    w = a.groupby(["Plate", "PlateID", "condition", "Strain", "well", "hpi"]).agg(
        OD=("OD", "median"), blank=("blank", "first")).reset_index()
    w["odn"] = np.maximum(w.OD - w.blank, 0)
    w["batch"] = w.Plate.str.split(".").str[0]
    for k in ("geno", "parent", "rep", "sc"):
        w[k] = w.Strain.map(lambda s: meta[s][k])
    w = w.merge(calibration(), left_on=["Strain", "batch"], right_on=["Strain", "cal_batch"], how="left")
    miss = sorted(set(w[w.slope.isna()].Strain))
    if miss:
        print("  no calibration in the same batch (no density):", ", ".join(miss))
    w["dens"] = np.maximum((w.odn - w.intercept) / w.slope, 0)
    w.loc[w.slope <= 0, "dens"] = np.nan
    return w


def _eauc(g, times):
    g = g[g.hpi.isin(times)].sort_values("hpi")
    if len(g) < 2 or g.dens.isna().any():
        return np.nan
    t, y = g.hpi.values.astype(float), g.dens.values
    return float(np.sum(np.diff(t) * (y[:-1] + y[1:]) / 2))


def _gain(g):
    """OD gained over the assay (max - first read), median over wells"""
    return float(g.sort_values("hpi").groupby(["PlateID", "well"]).odn.agg(lambda v: v.max() - v.iloc[0]).median())


def eauc_table(w):
    rows = []
    for (cond, batch, strain), g in w[~w.parent].groupby(["condition", "batch", "Strain"]):
        if cond not in CONDITIONS:
            continue
        geno = g.geno.iloc[0]
        par = w[w.parent & (w.geno == geno) & (w.batch == batch) & (w.condition == cond)]
        if par.empty:
            print(f"  no parent in batch {batch} for {strain} {cond} -> skipped")
            continue
        times = sorted(set(g.hpi) & set(par.hpi))
        le = [_eauc(x, times) for _, x in g.groupby(["PlateID", "well"])]
        pe = [_eauc(x, times) for _, x in par.groupby(["PlateID", "well"])]
        ok = np.isfinite(le).any() and np.isfinite(pe).any()
        r = dict(Strain=strain, geno=geno, rep=g.rep.iloc[0], sc=g.sc.iloc[0], measure=CONDITIONS[cond], batch=batch,
                 last_hpi=max(times), n_wells_line=int(np.isfinite(le).sum()), n_wells_parent=int(np.isfinite(pe).sum()),
                 eAUC_line=np.nanmedian(le) if ok else np.nan, eAUC_parent=np.nanmedian(pe) if ok else np.nan,
                 slope_line=g.slope.iloc[0], slope_parent=par.slope.iloc[0],
                 cal_R2_line=g.cal_R2.iloc[0], cal_R2_parent=par.cal_R2.iloc[0],
                 OD_gain_line=_gain(g), OD_gain_parent=_gain(par))
        r["ratio"] = r["eAUC_line"] / r["eAUC_parent"] if ok else np.nan
        flags = []
        if cond == "GPL_18C" and min(r["OD_gain_line"], r["OD_gain_parent"]) < NOGROWTH:
            flags.append("no growth at GPL 18 °C")
        if min(r["cal_R2_line"], r["cal_R2_parent"]) < MIN_CAL_R2 or not 0.25 <= r["slope_line"] / r["slope_parent"] <= 4:
            flags.append("calibration")
        r["flag"] = "; ".join(flags)
        rows.append(r)
    B = pd.DataFrame(rows)
    B["use"] = (B.flag == "") & np.isfinite(B.ratio)
    return B


def collapse_batches(B):
    """one value per line x condition: median of the usable batch ratios"""
    rows = []
    for (s, meas), g in B.groupby(["Strain", "measure"]):
        u = g[g.use]
        rows.append(dict(geno=g.geno.iloc[0], rep=g.rep.iloc[0], sc=g.sc.iloc[0], line=s, measure=meas,
                         ratio=u.ratio.median() if len(u) else np.nan, use=len(u) > 0,
                         flag="" if len(u) else "; ".join(sorted(set(g.flag))),
                         batches="+".join(u.batch if len(u) else g.batch), n_batches=len(u),
                         n_wells_line=int(u.n_wells_line.sum()), n_wells_parent=int(u.n_wells_parent.sum()),
                         source="0_invitro_postevol raw OD405 (PHENO_01)"))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------- kinetics
def fit_curve(strain, w):
    """logistic fit of lib_growth (shared with PHENO_00) to the median density per time point of the strain"""
    d = w[(w.Strain == strain) & (w.hpi > 0) & w.dens.notna()]
    f = G.fit_median(d.groupby("hpi").dens.median() / 1e6, Y0)
    return dict(Strain=strain, n_wells=d.well.nunique(), **f)


def kinetics(w):
    w = w[(w.condition == "GPL_18C") & (w.batch == KIN_BATCH)]
    par = {g: fit_curve(s, w) for g, s in PARENTS.items()}
    rows = []
    for s in sorted(w.loc[~w.parent, "Strain"].unique()):
        f = fit_curve(s, w)
        m = parse_iv(s)
        p = par[m["geno"]]
        f.update(geno=m["geno"], rep=m["rep"], sc=m["sc"], parent_K=p["K_million_per_ml"],
                 parent_doubling_time_h=p["doubling_time_h"])
        f["K_ratio"] = f["K_million_per_ml"] / p["K_million_per_ml"]
        f["doubling_speed_ratio"] = p["doubling_time_h"] / f["doubling_time_h"]   # > 1 = divides faster
        rows.append(f)
    for g, p in par.items():
        rows.append({**p, "geno": g, "rep": "", "sc": "", "parent_K": np.nan, "parent_doubling_time_h": np.nan,
                     "K_ratio": np.nan, "doubling_speed_ratio": np.nan})
    K = pd.DataFrame(rows)
    K["is_parent"] = K.Strain.isin(PARENTS.values())
    lines = K[~K.is_parent]
    long = pd.concat([lines.assign(measure=meas, ratio=lines[col]) for meas, col in
                      (("K", "K_ratio"), ("doubling_speed", "doubling_speed_ratio"))])
    long = long.assign(line=long.Strain, use=long.fit_reliable & np.isfinite(long.ratio),
                       flag=long.fit_note, batches=KIN_BATCH, n_batches=1,
                       source=f"0_invitro_postevol raw OD405, logistic fit {KIN_BATCH} GPL 18 °C (PHENO_01)")
    return K, long[["geno", "rep", "sc", "line", "measure", "ratio", "use", "flag", "batches", "n_batches", "source"]]


# ----------------------------------------------------------------------------------------------- EC50, in planta
def rmd_measures():
    if os.path.exists(PLANTA_CSV):
        d, src = pd.read_csv(PLANTA_CSV), PLANTA_CSV
        if os.path.exists(EC50_CSV):                                     # EC50 columns missing from the wide table
            e = pd.read_csv(EC50_CSV)
            miss = [c for c in ("Bix", "Prop") if c not in d.columns]
            if miss:
                d = d.merge(e[["join_key"] + miss], on="join_key", how="left")
    else:
        print(f"!! {PLANTA_CSV} not found -> in planta left out")
        d, src = pd.read_csv(EC50_CSV), EC50_CSV
    rows = []
    for _, r in d.iterrows():
        m = parse_key(r.join_key)
        if m is None or m["temp"] != "18C":
            continue
        for col, meas in RMD_MEASURES.items():
            if col in d.columns:
                rows.append(dict(geno=m["geno"], rep=m["rep"], sc=m["sc"], line=r.join_key, measure=meas,
                                 ratio=r[col], use=bool(np.isfinite(r[col]) and r[col] > 0), flag="",
                                 source=os.path.relpath(src, WP2) + (" (EC50.Rmd)" if meas.startswith("EC50")
                                                                     else " (analyze_inplanta.Rmd)")))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------- tests
def stats(P):
    rows = []
    for meas in MEASURES:
        for st in ("pop", "SC"):
            d = P[(P.measure == meas) & (P.stype == st) & P.use]
            v = {g: d[d.geno == g].log2_ratio for g in GENOS}
            for g in GENOS:
                t = ttest_1samp(v[g], 0) if len(v[g]) > 1 else None
                rows.append(dict(measure=meas, test="evolved vs parent", sample_type=st, genotype=g, n=str(len(v[g])),
                                 mean_log2=v[g].mean(), se=v[g].std(ddof=1) / np.sqrt(len(v[g])) if len(v[g]) > 1 else np.nan,
                                 t=t.statistic if t else np.nan, p=t.pvalue if t else np.nan))
            a, b = v["WT"], v["+dim2"]
            t = ttest_ind(a, b, equal_var=False) if len(a) > 1 and len(b) > 1 else None
            rows.append(dict(measure=meas, test="WT vs +dim2", sample_type=st, genotype="WT - +dim2",
                             n=f"{len(a)} vs {len(b)}", mean_log2=a.mean() - b.mean(), se=np.nan,
                             t=t.statistic if t else np.nan, p=t.pvalue if t else np.nan))
    S = pd.DataFrame(rows)
    S["q_BH"] = np.nan
    for m in (S.test == "evolved vs parent",
              (S.test == "WT vs +dim2") & S.measure.isin(PANEL_ABC_MEASURES),
              (S.test == "WT vs +dim2") & S.measure.isin(PANEL_D_MEASURES)):
        S.loc[m, "q_BH"] = bh(S.loc[m, "p"])
    return S


def main():
    os.makedirs(OUT, exist_ok=True)
    w = wells()
    B = eauc_table(w)
    B.to_csv(f"{OUT}/PHENO_eAUC_batches.tsv", sep="\t", index=False, float_format="%.5g")
    K, kl = kinetics(w)
    K.to_csv(f"{OUT}/PHENO_growth_kinetics_18C.tsv", sep="\t", index=False, float_format="%.5g")
    P = pd.concat([collapse_batches(B), kl, rmd_measures()], ignore_index=True)
    P["stype"] = np.where(P.sc != "", "SC", "pop")
    P["label"] = [label(g, r, s) for g, r, s in zip(P.geno, P.rep, P.sc)]
    P["log2_ratio"] = np.log2(P.ratio.where(P.ratio > 0))
    P["measure"] = pd.Categorical(P.measure, MEASURES, ordered=True)
    P = P.sort_values(["measure", "geno", "stype", "rep", "sc"])
    P["measure"] = P.measure.astype(str)
    cols = ["label", "geno", "stype", "rep", "sc", "line", "measure", "ratio", "log2_ratio", "use", "flag",
            "batches", "n_batches", "n_wells_line", "n_wells_parent", "source"]
    P[cols].to_csv(f"{OUT}/PHENO_per_line.tsv", sep="\t", index=False, float_format="%.5g")
    S = stats(P)
    S.to_csv(f"{OUT}/PHENO_stats.tsv", sep="\t", index=False, float_format="%.4g")
    print(f"-> {OUT}")
    print(P.groupby(["measure", "geno", "stype"]).use.sum().unstack([1, 2]).to_string())
    print("not used:", P[~P.use][["label", "measure", "flag"]].to_string(index=False))
    print(S[S.test == "WT vs +dim2"][["measure", "sample_type", "n", "mean_log2", "p", "q_BH"]]
          .to_string(index=False, float_format="%.3g"))


if __name__ == "__main__":
    main()
