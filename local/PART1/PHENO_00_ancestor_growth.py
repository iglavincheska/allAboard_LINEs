#!/usr/bin/env python3
"""PHENO_00_ancestor_growth.py — growth-model fits of the ancestors (Dec 2023 assay, GPL 18 °C), used for the
generation numbers of the evolved lines (EV_02_lines_table.py, Supp Table 3).

Data      raw OD405 plates of the Dec 2023 ancestor assay (0_invitro_postevol/1_data/0_rawData/OGparents: *_Cali.xlsx
          calibration plates, *_P{1,2}_{18C,T18}_<h>hpi.xlsx growth plates), layout in 4_metadata
          (OGparents_Metadata_strains.txt, OGparents_Metadata_calib_strains.txt, Metadata_calib_plates.txt).
Density   per plate the replicate reads of a well -> median; blank = mean of the BLANK wells of the plate;
          per strain a linear calibration OD = intercept + slope * spores / mL on its dilution series (blank-corrected,
          negatives -> 0); density = max(OD - blank - intercept, 0) / slope (10^6 spores / mL)
Fit       logistic model of lib_growth (the same fit as the evolved lines in PHENO_01): per strain the median density
          over its wells per time point, N0 fixed at the inoculum (0.25 x 10^6 / mL), rising phase up to the peak,
          least squares; the 96 and 112 h readings are left out (plate-wide artefact of the 18 °C plates in this
          assay: dip / spike in 96 % of strains). Reported: K, r, doubling time ln2 / r, predicted density and
          fraction of K at 144 h (end of assay) and 168 h (transfer), time to 90 / 95 % of K, fold K / inoculum.
Outputs   local/out/PHENO/PHENO_ancestor_growth_wells.tsv   per well and time point: density
          local/out/PHENO/PHENO_ancestor_growth_fits.tsv    per strain: model, K, r, doubling time, fraction of K at 144/168 h, t90/t95, R2
Run (PART1, before EV_02):  python /Users/iglavinchesk/WP2/FINAL/local/PHENO_00_ancestor_growth.py
Needs     openpyxl; lib_growth.py
"""
import glob
import os
import re
import statistics as st
import warnings
import numpy as np
import pandas as pd
import openpyxl
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_growth as G           # noqa: E402  logistic fit shared with PHENO_01

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
RAW = f"{WP2}/0_invitro_postevol/1_data/0_rawData/OGparents"
META = f"{WP2}/0_invitro_postevol/1_data/4_metadata"
OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out") + "/PHENO"
TEMP_LABELS = {"18C", "T18"}            # growth plates at 18 °C
Y0 = G.Y0                                # 10^6 spores / mL, protocol inoculum
ARTEFACT_HPI = {96, 112}                 # left out of the fit
EXPERIMENT = "2023"


def read_plate(path):
    ws = openpyxl.load_workbook(path, data_only=True).active
    reads, hdr = {}, None
    for r in ws.iter_rows(values_only=True):
        if r[0] == "<>":
            hdr = [int(x) for x in r[1:13]]
            continue
        if hdr and r[0] in "ABCDEFGH" and isinstance(r[1], (int, float)):
            for c, v in zip(hdr, r[1:13]):
                reads.setdefault((r[0], c), []).append(float(v))
            if r[0] == "H":
                hdr = None
    return {k: st.median(v) for k, v in reads.items()}


def strip(d):
    return {k.strip(): v.strip() for k, v in d.items()}


def calibrations():
    conc = pd.read_csv(f"{META}/Metadata_calib_plates.txt", sep="\t", dtype=str)
    conc = {r.Row: float(r.concentration) for r in conc.itertuples() if r.concentration != "NA"}
    cs = pd.read_csv(f"{META}/OGparents_Metadata_calib_strains.txt", sep="\t", dtype=str)
    cs = {(r["PlateID"], int(r["Col"])): r["Strain"] for r in (strip(x) for x in cs.to_dict("records"))}
    fit = {}
    for f in sorted(glob.glob(f"{RAW}/*_Cali.xlsx")):
        if os.path.basename(f).startswith("~$"):
            continue
        pid = re.search(r"_(P\d\.\d)_Cali", f).group(1) + "_Cali"
        od = read_plate(f)
        blank = np.mean([v for (row, c), v in od.items() if cs.get((pid, c)) == "BLANK"])
        for (pp, c), s in cs.items():
            if pp != pid or s in ("BLANK", "X"):
                continue
            x = np.array([conc[row] for row in "ABCDEFG"])
            y = np.array([max(od[(row, c)] - blank, 0) for row in "ABCDEFG"])
            slope, icpt = np.polyfit(x, y, 1)
            fit[s] = (icpt, slope, np.corrcoef(x, y)[0, 1] ** 2)
    return fit


def wells(fit, labels=TEMP_LABELS):
    """per well and time point: spore density. `labels` selects the plate series; the default is the 18 °C growth
    plates used for the fits below. PHENO_02 passes the other conditions of the same assay (12/25/28 °C, H2O2,
    KCl, SA, pH 4.5) to compute their eAUC."""
    lay = pd.read_csv(f"{META}/OGparents_Metadata_strains.txt", sep="\t", dtype=str)
    lay = {(r["Plate"], r["Row"], int(r["Col"])): r["Strain"] for r in (strip(x) for x in lay.to_dict("records"))}
    rows = []
    for f in sorted(glob.glob(f"{RAW}/*hpi.xlsx")):
        m = re.search(r"_(P\d)_([^_]+)_(\d+)hpi\.xlsx$", f)
        if not m or m.group(2) not in labels or os.path.basename(f).startswith("~$"):
            continue
        plate, hpi = m.group(1), int(m.group(3))
        od = read_plate(f)
        blank = np.mean([v for (row, c), v in od.items() if lay.get((plate, row, c)) == "BLANK"])
        for (pl, row, c), s in lay.items():
            if pl != plate or s in ("BLANK", "X") or s not in fit:
                continue
            icpt, slope, r2 = fit[s]
            rows.append(dict(strain=s, condition=m.group(2), well=f"{plate}{row}{c}", hpi=hpi, calib_R2=r2,
                             d_1e6_per_ml=max(od[(row, c)] - blank - icpt, 0) / slope / 1e6))
    return pd.DataFrame(rows)


def fit_strain(W, strain):
    d = W[(W.strain == strain) & (W.hpi > 0) & ~W.hpi.isin(ARTEFACT_HPI)]
    f = G.fit_median(d.groupby("hpi").d_1e6_per_ml.median(), Y0)
    K, r = f["K_million_per_ml"], f["r_per_h"]
    pred = (lambda t: float(G.logistic(K, r, t, Y0))) if f["fit_reliable"] else (lambda t: np.nan)   # noqa: E731
    return dict(strain=strain, temp=18, experiments=EXPERIMENT, n_wells=d.well.nunique(), artefact_points_removed=True,
                model="logistic", K_1e6=K, r_per_h=r, doubling_time_h=f["doubling_time_h"], pred144=pred(144),
                pred168=pred(168), fracK_144=pred(144) / K, fracK_168=pred(168) / K,
                t90_h=G.t_fraction(K, r, 0.90, Y0), t95_h=G.t_fraction(K, r, 0.95, Y0),
                fold_K_over_inoculum=K / Y0, fit_R2=f["fit_R2"], fit_reliable=f["fit_reliable"],
                fit_note=f["fit_note"], calib_R2=d.calib_R2.iloc[0])


def main():
    os.makedirs(OUT, exist_ok=True)
    W = wells(calibrations())
    W.to_csv(f"{OUT}/PHENO_ancestor_growth_wells.tsv", sep="\t", index=False, float_format="%.5g")
    rows = []
    for s in sorted(W.strain.unique()):
        try:
            rows.append(fit_strain(W, s))
        except Exception as e:                                               # keep the strain, report the failure
            rows.append(dict(strain=s, temp=18, experiments=EXPERIMENT, artefact_points_removed=True,
                             model=f"fit failed: {e}"))
    T = pd.DataFrame(rows)
    T.to_csv(f"{OUT}/PHENO_ancestor_growth_fits.tsv", sep="\t", index=False, float_format="%.5g")
    print(T[["strain", "n_wells", "model", "K_1e6", "r_per_h", "doubling_time_h", "fracK_168"]]
          .to_string(index=False, float_format="%.3g"))
    print(f"-> {OUT}/PHENO_ancestor_growth_fits.tsv")


if __name__ == "__main__":
    main()
