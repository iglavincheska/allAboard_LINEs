#!/usr/bin/env python3
"""
TE_01 — novel TE calls in the evolved lines (18 °C, T27 populations and single colonies): source-data tables
============================================================================================================
Classifies and counts the calls that TE_00_inputs.py kept. No filtering happens here: every novelty, support
and frequency rule is in TE_00_inputs.py (see its docstring). No figures: the paper panels are drawn by
FINAL/figures/*.py from the tables below.

Inputs (local/out/TE/, TE_00_inputs.py):
  03.T27_18C_summary.tsv      replicate list + metadata
  03.T27_18C_novel_SVs.tsv    novel SVs of the populations after the support rule (per-sample IDs where matched,
                              joint-only SVs with TE_family_joint_only / joint_tremolo_match, BND)
  03.T27_18C_TE_calls.tsv     every TE call of the evolved samples with novel / passes_support / dup_of_joint /
                              kept flags
  local/out/te_merge/         merge-pipeline TE calls: svid -> TE category / family; unfiltered call positions
                              for the population <-> single-colony look-up

Classification (populations):
  Each novel SV is matched to the TE calls of its sample by svid (per-sample SVs only):
  merged_te.both (merge_support BOTH*) -> "TE (pbsv + TrEMOLO)", merged_te.vcf_only -> "TE (pbsv only)",
  else "not TE". Joint-only SVs with a TE annotation: "TE (pbsv + TrEMOLO)" if joint_tremolo_match, else
  "TE (pbsv only)". TE gain = INS/DUP, TE loss = DEL (te_dir).

Outputs (local/out/TE/) and where they are used:
  05.T27_novel_SVs_TE.tsv         every novel SV of the populations with te_category, TE_family, te_dir  (Fig 1e)
  05.T27_TE_callers.tsv           novel TE calls per sample by caller (pbsv + TrEMOLO / pbsv only / TrEMOLO
                                  only) x gain / DEL; population (T27) rows + single-colony rows; TrEMOLO-only
                                  raw -> supported -> kept counts  (Fig 1e, Supp Fig 3, EV_02)
  05.T27_TE_freq.tsv              frequency of every novel TE call, populations: pbsv calls (per-sample VAF;
                                  joint-only: joint VAF) and every TrEMOLO-only call not in the parent, with
                                  passes_support_filter  (Supp Fig 3, GENE_02)
  05.T27_TE_pop_vs_SC_calls.tsv   SC_LINES: every kept call of the populations and single colonies; SC calls with
                                  in_pop / pop_freq_pct (any population call of the same replicate within
                                  POP_SC_WINDOW bp, unfiltered if POP_MATCH_RAW)  (Fig 1f-g, GENE_02)
  05.T27_TE_pop_SC_shared.tsv     per replicate: shared / pop only / SC only, % of each side found in the other,
                                  random-cell expectation  (Fig 1f)
  05.T27_TE_unique_IPO323_WT.tsv  unique TE insertions (INS/DUP) of IPO323 WT, populations + single colonies,
                                  clustered (see cluster_insertions)  (INS_01, GENE_01/02, LINE_01, Supp Tables)
  05.T27_TE_calls_IPO323_WT.tsv   every call behind the unique insertions with its cluster  (LINE_00, GENE_02)

Run: python TE_01_SV_TE.py      (seconds)
"""

import os
import glob
import re
import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
TABLE_DIR = os.path.join(LOCAL_OUT, "TE")                 # inputs from TE_00_inputs.py + all tables
SUMMARY_TABLE = os.path.join(TABLE_DIR, "03.T27_18C_summary.tsv")
SV_TABLE = os.path.join(TABLE_DIR, "03.T27_18C_novel_SVs.tsv")
TE_CALLS_TABLE = os.path.join(TABLE_DIR, "03.T27_18C_TE_calls.tsv")
TE_MERGE_DIR = os.path.join(LOCAL_OUT, "te_merge")       # output of local/te_merge_pipeline
TE_MERGE_FILES = {"TE (pbsv + TrEMOLO)": "merged_te.both.tsv",   # rows kept if merge_support BOTH*
                  "TE (pbsv only)": "merged_te.vcf_only.tsv"}
TREMOLO_ONLY_FILE = "merged_te.tremolo_only.tsv"

# line order: (strain, genotype, dim2 status, natural?)
LINE_ORDER = [
    ("IPO323", "WT", "-dim2", True), ("IPO323", "+dim2", "+dim2", False),
    ("3D7", "WT", "-dim2", True), ("3D7", "+dim2", "+dim2", False),
    ("IR0126B", "WT", "+dim2", True), ("IR0126B", "-dim2", "-dim2", False),
    ("IR0148B", "WT", "+dim2", True), ("IR0148B", "-dim2", "-dim2", False),
]
CALLERS = ["pbsv + TrEMOLO", "pbsv only", "TrEMOLO only"]
TE_TYPES = {"INS", "DUP", "DEL"}       # TE gains (INS/DUP) and TE losses (DEL)
TE_GAIN_TYPES = {"INS", "DUP"}
# population (T27) vs single colony (SC), 18 °C lines with SCs
SC_LINES = ["1_IPO323-WT", "2_IPO323_+dim2", "3_IR0126B-WT", "4_IR0126B_-dim2"]
SC_CONDITION = "18C"
POP_SC_WINDOW = 10       # bp; an SC call is "also in the population" if a pop call of the same replicate is this close (was 500)
POP_MATCH_RAW = True     # look up each side's kept calls among ALL TE calls of the other side (no freq/read/parent
                         # filter) — an SC insertion is often < 5 % / <= 2 reads in the population
# unique insertions of one line (populations + SCs), TE gains only
UNIQUE_STRAIN, UNIQUE_GENOTYPE = "IPO323", "WT"
UNIQUE_TYPES = {"INS", "DUP"}
SAME_SITE_BP = 10        # see cluster_insertions (was 20)
RECURRENT_SITE_BP = 500


def add_line_info(df):
    info = {(s, g): (d, nat) for s, g, d, nat in LINE_ORDER}
    df = df.copy()
    df["dim2"] = [info[(s, g)][0] for s, g in zip(df.strain, df.genotype)]
    df["natural"] = [info[(s, g)][1] for s, g in zip(df.strain, df.genotype)]
    order = {(s, g): i for i, (s, g, _, _) in enumerate(LINE_ORDER)}
    df["line_idx"] = [order[(s, g)] for s, g in zip(df.strain, df.genotype)]
    return df.sort_values(["line_idx", "replicate"]).reset_index(drop=True)


def fam_label(f):
    """ZymTri_2023_family_148#LINE -> fam_148 (LINE); other names kept."""
    m = re.match(r".*family_(\w+?)#(.+)$", f)
    return f"fam_{m.group(1)} ({m.group(2)})" if m else (f or "unknown")


def te_direction(sv_type):
    return "INS/DUP" if sv_type in TE_GAIN_TYPES else ("DEL" if sv_type == "DEL" else "other")


def read_te_file(sample, fname):
    path = os.path.join(TE_MERGE_DIR, sample, fname)
    if not os.path.exists(path):
        return None
    return pd.read_csv(path, sep="\t", dtype={"chrom": str, "svid": str})


def load_te_calls(sample):
    """svid -> (TE category, family) for one sample (.both wins if an svid is in both files)."""
    out = {}
    for cat, fname in TE_MERGE_FILES.items():
        t = read_te_file(sample, fname)
        if t is None:
            print(f"  MISSING: {os.path.join(TE_MERGE_DIR, sample, fname)}")
            continue
        if fname == "merged_te.both.tsv":
            t = t[t.merge_support.str.startswith("BOTH", na=False)]
        for sid, fam in zip(t.svid, t.TE_family):
            out.setdefault(sid, (cat, fam))
    return out


def raw_te_calls(sample):
    """Every TE call position of a sample, no support/parent filter, from all merge + per-caller files."""
    out = []
    files = [("merged_te.both.tsv", "vaf"), ("merged_te.vcf_only.tsv", "vaf"), (TREMOLO_ONLY_FILE, "freq"),
             ("merged_te.low_confidence.tsv", "vaf"), ("vcf_te.bed", "vaf"), ("tremolo_te.bed", "freq")]
    for fname, fcol in files:
        path = os.path.join(TE_MERGE_DIR, sample, fname)
        if not os.path.exists(path):
            continue
        t = pd.read_csv(path, sep="\t", dtype={"chrom": str, "#chrom": str}).rename(columns={"#chrom": "chrom"})
        if not {"chrom", "start"} <= set(t.columns):
            continue
        f = pd.to_numeric(t[fcol], errors="coerce") if fcol in t.columns else np.nan
        out.append(pd.DataFrame({"chrom": t.chrom.astype(str), "pos": pd.to_numeric(t.start, errors="coerce"),
                                 "freq_pct": f, "source_file": fname}))
        if {"match_chrom", "match_start"} <= set(t.columns):
            mf = pd.to_numeric(t.get("match_freq"), errors="coerce") if "match_freq" in t.columns else np.nan
            out.append(pd.DataFrame({"chrom": t.match_chrom.astype(str),
                                     "pos": pd.to_numeric(t.match_start, errors="coerce"),
                                     "freq_pct": mf, "source_file": fname}))
    return pd.concat(out, ignore_index=True).dropna(subset=["pos"]) if out else \
        pd.DataFrame(columns=["chrom", "pos", "freq_pct", "source_file"])


def near(df, chrom, pos, window):
    q = df[df.chrom == chrom]
    return q[(q.pos - pos).abs() <= window]


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

summary = add_line_info(pd.read_csv(SUMMARY_TABLE, sep="\t"))
svs = pd.read_csv(SV_TABLE, sep="\t", dtype={"id": str, "TE_family_joint_only": str})
svs["TE_family_joint_only"] = svs.TE_family_joint_only.fillna("")
svs["joint_tremolo_match"] = svs.joint_tremolo_match.astype(str) == "True"
te_calls_all = pd.read_csv(TE_CALLS_TABLE, sep="\t", dtype={"chrom": str, "svid": str})
te_calls_all["TE_family"] = te_calls_all.TE_family.fillna("")
TE_MIN_READS = int(te_calls_all.min_reads.iloc[0])
POP_MIN_FREQ = float(te_calls_all.loc[te_calls_all.sample_type == "pop", "min_freq_pct"].iloc[0])
SUPPORT_COL = f"TrEMOLO_only_VAFgt{POP_MIN_FREQ:g}_readsgt{TE_MIN_READS}"


def calls_of(sample, caller=None):
    """Rows of 03.T27_18C_TE_calls.tsv for one sample (optionally one caller)."""
    c = te_calls_all[te_calls_all["sample"] == sample]
    return c[c.caller == caller] if caller else c


# ---------------------------------------------------------------------------
# 1. TE category of every novel SV (populations) -> 05.T27_novel_SVs_TE.tsv
# ---------------------------------------------------------------------------

rows, n_unmatched = [], {}
for smp, d in svs.groupby("sample", sort=False):
    te_calls = load_te_calls(smp)
    # per-sample and joint-call pbsv IDs are numbered separately and can coincide (e.g. pbsv.INS.14 in both):
    # an SV is identified by (id, id_source); merge-pipeline calls (per-sample svid) are looked up for
    # per-sample SVs only, joint-only SVs take their label from the joint-call annotation (TE_00)
    d = d.drop_duplicates(["id", "id_source"]).copy()
    own = (d.id_source == "per_sample").to_numpy()
    d["te_category"] = [te_calls.get(i, ("not TE", ""))[0] if o else "not TE" for i, o in zip(d.id, own)]
    d["TE_family"] = [te_calls.get(i, ("", ""))[1] if o else "" for i, o in zip(d.id, own)]
    jo = (~own) & (d.TE_family_joint_only != "").to_numpy()
    d.loc[jo, "te_category"] = np.where(d.joint_tremolo_match[jo], "TE (pbsv + TrEMOLO)", "TE (pbsv only)")
    d.loc[jo, "TE_family"] = d.TE_family_joint_only[jo]
    n_unmatched[smp] = len(set(te_calls) - set(d.id[own]))   # TE calls not among novel SVs (inherited / filtered)
    rows.append(d)
sv_te = pd.concat(rows, ignore_index=True)
sv_te["te_dir"] = np.where(sv_te.te_category == "not TE", "", sv_te.type.map(te_direction))
print("Merge-pipeline TE calls NOT among the novel SVs, per sample (inherited or below support):", n_unmatched)
sv_te.to_csv(os.path.join(TABLE_DIR, "05.T27_novel_SVs_TE.tsv"), sep="\t", index=False)
print("TE categories (populations):", sv_te.te_category.value_counts().to_dict())


# ---------------------------------------------------------------------------
# 2. Per population: TE calls by caller, frequencies, calls for the unique-insertion table
# ---------------------------------------------------------------------------

caller_rows, freq_rows = [], []
unique_calls = []   # every kept TE call with position (populations here, single colonies below)
for r in summary.itertuples():
    smp = r.sample
    d = sv_te[sv_te["sample"] == smp]
    d = d[d.type.isin(TE_TYPES) & (d.te_category != "not TE")].copy()
    d["dir"] = np.where(d.type == "DEL", "DEL", "gain")
    cnt = {}
    for cat, lab in [("TE (pbsv + TrEMOLO)", "pbsv + TrEMOLO"), ("TE (pbsv only)", "pbsv only")]:
        for dr in ("gain", "DEL"):
            cnt[f"{lab} | {dr}"] = int(((d.te_category == cat) & (d.dir == dr)).sum())
    # pbsv frequency: per-sample VAF from the merge file (joint-only: joint VAF); shared calls also TrEMOLO's freq
    vaf_pbsv, vaf_tre = {}, {}
    for fname in TE_MERGE_FILES.values():
        t = read_te_file(smp, fname)
        if t is not None:
            vaf_pbsv.update(dict(zip(t.svid, pd.to_numeric(t.vaf, errors="coerce"))))
            if "match_freq" in t.columns:
                vaf_tre.update(dict(zip(t.svid, pd.to_numeric(t.match_freq, errors="coerce"))))
    for sid, cat, dr, fam, src, vj in zip(d.id, d.te_category, d.dir, d.TE_family, d.id_source,
                                          pd.to_numeric(d.vaf_pct, errors="coerce")):
        freq_rows.append({"sample": smp, "caller": "pbsv + TrEMOLO" if cat == "TE (pbsv + TrEMOLO)" else "pbsv only",
                          "dir": dr, "TE_family": fam,
                          "freq_pct": vj if src == "joint" else vaf_pbsv.get(sid, np.nan),
                          "freq_pct_TrEMOLO": vaf_tre.get(sid, np.nan), "svid": sid,
                          "passes_support_filter": True})
    unique_calls += [{"sample": smp, "sample_type": "pop", "caller": "pbsv", "chrom": str(c), "pos": p_,
                      "TE_family": f, "svtype": ty, "svid": sid}
                     for c, p_, f, ty, sid in zip(d.chrom, pd.to_numeric(d.pos, errors="coerce"), d.TE_family,
                                                  d.type, d.id)]
    # TrEMOLO-only calls: raw -> passes_support and not dup_of_joint -> kept (also not in the parent)
    raw = calls_of(smp, "TrEMOLO only")
    to = raw[raw.kept]
    to_nofilt = raw[~raw.in_parent.astype(bool)]                       # frequency table: parent filter only
    unique_calls += [{"sample": smp, "sample_type": "pop", "caller": "TrEMOLO only", "chrom": c, "pos": p_,
                      "TE_family": f, "svtype": ty, "svid": sid}
                     for c, p_, f, ty, sid in zip(to.chrom, to.pos, to.TE_family, to.svtype, to.svid)]
    passed = set(to.index)
    for ix, sid, f, fam, st in zip(to_nofilt.index, to_nofilt.svid, to_nofilt.freq_pct, to_nofilt.TE_family,
                                   to_nofilt.svtype):
        freq_rows.append({"sample": smp, "caller": "TrEMOLO only", "dir": "DEL" if st == "DEL" else "gain",
                          "TE_family": fam, "freq_pct": f, "freq_pct_TrEMOLO": f, "svid": sid,
                          "passes_support_filter": ix in passed})
    tdir = np.where(to.svtype == "DEL", "DEL", "gain")
    for dr in ("gain", "DEL"):
        cnt[f"TrEMOLO only | {dr}"] = int((tdir == dr).sum())
    caller_rows.append({"sample": smp, **cnt, "TrEMOLO_only_raw": len(raw),
                        SUPPORT_COL: int((raw.passes_support & ~raw.dup_of_joint).sum()),
                        "TrEMOLO_only_parent_filtered": bool(raw.parent_checked.all()) if len(raw) else True})

CALLER_CATS = [f"{c} | {dr}" for dr in ("gain", "DEL") for c in CALLERS]
callers = summary[["sample", "strain", "genotype", "replicate", "dim2", "natural"]].merge(
    pd.DataFrame(caller_rows), on="sample", how="left")
callers[CALLER_CATS] = callers[CALLER_CATS].fillna(0)

freq = pd.DataFrame(freq_rows, columns=["sample", "caller", "dir", "TE_family", "freq_pct", "freq_pct_TrEMOLO",
                                        "svid", "passes_support_filter"]).merge(
    summary[["sample", "strain", "genotype", "replicate"]], on="sample")
freq.to_csv(os.path.join(TABLE_DIR, "05.T27_TE_freq.tsv"), sep="\t", index=False)


# ---------------------------------------------------------------------------
# 3. Population (T27) vs single colony -> 05.T27_TE_pop_vs_SC_calls.tsv, 05.T27_TE_pop_SC_shared.tsv
# ---------------------------------------------------------------------------

def sample_te_calls(sample):
    """Kept TE calls of one sample (03.T27_18C_TE_calls.tsv)."""
    c = calls_of(sample)
    c = c[c.kept.astype(bool)].assign(reads=lambda x: x.reads.astype("Int64"))
    return c[["chrom", "pos", "svtype", "TE_family", "caller", "freq_pct", "reads"]].reset_index(drop=True)


sc_calls, sc_samples = [], []   # sc_samples: every sample folder found, also those with 0 calls
for line in SC_LINES:
    pop_dirs = sorted(glob.glob(os.path.join(TE_MERGE_DIR, f"{line}_{SC_CONDITION}_T27_R*")))
    sc_dirs = sorted(glob.glob(os.path.join(TE_MERGE_DIR, f"{line}_{SC_CONDITION}_R*_SC*")))
    for path in pop_dirs + sc_dirs:
        smp = os.path.basename(path)
        is_sc = "_SC" in smp
        rep = re.search(r"_(R\d+)(?:_SC\d+)?$", smp).group(1)
        sc_samples.append((line, rep, "SC" if is_sc else "pop", smp))
        sc_calls.append(sample_te_calls(smp).assign(sample=smp, line=line, replicate=rep,
                                                     sample_type="SC" if is_sc else "pop",
                                                     parent_filtered=bool(calls_of(smp).parent_checked.all())))
pc = pd.concat(sc_calls, ignore_index=True)
pc["freq_pct"] = pd.to_numeric(pc.freq_pct, errors="coerce").astype(float)
pc["pos"] = pd.to_numeric(pc.pos, errors="coerce")
# SC call also present in the matching T27 population (same line + replicate)?
pc["in_pop"] = pd.Series([None] * len(pc), index=pc.index, dtype=object)
pc["pop_freq_pct"] = np.nan
pop_ref = {(line, rep): raw_te_calls(smp) if POP_MATCH_RAW else pc[pc["sample"] == smp][["chrom", "pos", "freq_pct"]]
           for line, rep, st, smp in sc_samples if st == "pop"}
for (line, rep), g in pc[pc.sample_type == "SC"].groupby(["line", "replicate"]):
    if (line, rep) not in pop_ref:
        continue
    pop = pop_ref[(line, rep)]
    for i, r in g.iterrows():
        hit = near(pop, r.chrom, r.pos, POP_SC_WINDOW)
        pc.at[i, "in_pop"] = bool(len(hit) > 0)
        pc.loc[i, "pop_freq_pct"] = hit.freq_pct.max() if len(hit) else np.nan
pc.to_csv(os.path.join(TABLE_DIR, "05.T27_TE_pop_vs_SC_calls.tsv"), sep="\t", index=False)

share_rows = []
for line, rep in sorted({(l_, r_) for l_, r_, st_, _ in sc_samples if st_ == "SC"}):
    if not any(l_ == line and r_ == rep and st_ == "pop" for l_, r_, st_, _ in sc_samples):
        continue                                   # no population sample for this replicate
    pop = pc[(pc.line == line) & (pc.replicate == rep) & (pc.sample_type == "pop")]
    sc = pc[(pc.line == line) & (pc.replicate == rep) & (pc.sample_type == "SC")]
    sc_in_pop = int(sc.in_pop.astype(bool).sum())
    sc_smp = [s_ for l_, r_, t_, s_ in sc_samples if l_ == line and r_ == rep and t_ == "SC"]
    sc_raw = pd.concat([raw_te_calls(x) for x in sc_smp], ignore_index=True) if POP_MATCH_RAW else sc
    pop_in_sc = sum(len(near(sc_raw, ch, ps, POP_SC_WINDOW)) > 0 for ch, ps in zip(pop.chrom, pop.pos))
    share_rows.append({"line": line, "replicate": rep, "shared": sc_in_pop, "SC only": len(sc) - sc_in_pop,
                       "pop only": len(pop) - pop_in_sc,
                       # per direction: each side's kept calls looked up among the other's raw calls
                       "n_pop_calls": len(pop), "n_pop_in_SC": pop_in_sc,
                       "pct_pop_in_SC": 100 * pop_in_sc / len(pop) if len(pop) else np.nan,
                       "expected_pct_pop_in_SC": 100 * (pop.freq_pct / 100).sum() / len(pop) if len(pop) else np.nan,
                       "n_SC_calls": len(sc), "n_SC_in_pop": sc_in_pop,
                       "pct_SC_in_pop": 100 * sc_in_pop / len(sc) if len(sc) else np.nan})
share = pd.DataFrame(share_rows)
share.to_csv(os.path.join(TABLE_DIR, "05.T27_TE_pop_SC_shared.tsv"), sep="\t", index=False)
print("\nTE calls shared between population and single colony (per replicate):")
print(share.drop(columns=["shared", "SC only", "pop only"]).round(1).to_string(index=False))


# ---------------------------------------------------------------------------
# 4. Single-colony rows of 05.T27_TE_callers.tsv (kept calls of 03.T27_18C_TE_calls.tsv)
# ---------------------------------------------------------------------------

def sc_caller_counts(sample):
    cnt = {f"{c} | {dr}": 0 for c in CALLERS for dr in ("gain", "DEL")}
    c = calls_of(sample)
    tre = c[c.caller == "TrEMOLO only"]
    extra = {"TrEMOLO_only_raw": len(tre), SUPPORT_COL: int((tre.passes_support & ~tre.dup_of_joint).sum())}
    k = c[c.kept.astype(bool)]
    unique_calls.extend({"sample": sample, "sample_type": "SC", "caller": lab, "chrom": ch, "pos": p_,
                         "TE_family": f, "svtype": ty, "svid": sid}
                        for lab, ch, p_, f, ty, sid in zip(k.caller, k.chrom, k.pos, k.TE_family, k.svtype, k.svid))
    for (lab, dr), n in k.assign(dr=np.where(k.svtype == "DEL", "DEL", "gain")).groupby(["caller", "dr"]).size().items():
        cnt[f"{lab} | {dr}"] = int(n)
    return {**cnt, **extra}, bool(c.parent_checked.all()) if len(c) else True


line_meta = {smp.rsplit("_18C_T27_", 1)[0]: (st, g, d, nat)
             for smp, st, g, d, nat in zip(summary["sample"], summary.strain, summary.genotype, summary.dim2,
                                           summary.natural)}
sc_rows = []
for line, (st_, g_, d_, nat_) in line_meta.items():
    for path in sorted(glob.glob(os.path.join(TE_MERGE_DIR, f"{line}_{SC_CONDITION}_R*_SC*"))):
        smp = os.path.basename(path)
        m = re.search(r"_(\d+C)_(R\d+)_SC\d+$", smp)
        if not m:
            continue
        cnt_, pf_ = sc_caller_counts(smp)
        sc_rows.append({"sample": smp, "strain": st_, "genotype": g_, "replicate": m.group(2),
                        "condition": m.group(1), "dim2": d_, "natural": nat_, "sample_type": "SC",
                        **cnt_, "TrEMOLO_only_parent_filtered": pf_})
callers_out = pd.concat([callers.assign(sample_type="pop (T27)", condition="18C"), pd.DataFrame(sc_rows)],
                        ignore_index=True)
callers_out[CALLER_CATS] = callers_out[CALLER_CATS].fillna(0).astype(int)
callers_out["n_pbsv"] = callers_out[[c for c in CALLER_CATS if c.startswith("pbsv")]].sum(axis=1)
callers_out["n_TrEMOLO"] = callers_out[[c for c in CALLER_CATS if not c.startswith("pbsv only")]].sum(axis=1)
first = ["sample", "sample_type", "condition", "strain", "genotype", "replicate", "dim2", "natural"]
callers_out = callers_out[first + [c for c in callers_out.columns if c not in first]]
callers_out.to_csv(os.path.join(TABLE_DIR, "05.T27_TE_callers.tsv"), sep="\t", index=False)
print(f"\n05.T27_TE_callers.tsv: {len(callers)} population + {len(sc_rows)} single-colony rows")


# ---------------------------------------------------------------------------
# 5. Unique TE insertions of UNIQUE_STRAIN UNIQUE_GENOTYPE (populations + single colonies, TE gains)
# ---------------------------------------------------------------------------
# Clustering of the calls into insertions:
#   1. calls of the SAME sample are never merged (separate calls = separate insertions);
#   2. calls of the population and single colony of the SAME replicate within SAME_SITE_BP = one insertion;
#   3. replicate-level insertions of DIFFERENT replicates within SAME_SITE_BP (identical breakpoint, allowing for
#      breakpoint jitter and 5-15 bp TSDs) = one insertion that arose before the replicates were split
#      (site_class "shared (pre-split)"), counted once;
#   4. insertions of different replicates further apart than SAME_SITE_BP but within RECURRENT_SITE_BP =
#      independent insertions at a recurrent site (kept separate; site_class "recurrent site").
# Family of an insertion = most frequent family among its calls (pbsv-side family for shared calls).

def _replicate(sample):
    m = re.search(r"_R(\d+)(?:_|$)", str(sample))
    return f"R{m.group(1)}" if m else str(sample)


def cluster_insertions(pc):
    pc = pc.copy()
    pc["replicate"] = pc["sample"].map(_replicate)
    pc["_rep_ins"] = -1
    nid = 0
    # steps 1-2: within a replicate (pop + SC), never two calls of one sample in one insertion
    for (ch, rep), g in pc.groupby(["chrom", "replicate"], sort=False):
        groups = []   # [positions, samples, id]
        for i, r in g.sort_values("pos").iterrows():
            hit = None
            for gr in groups:
                if r["sample"] not in gr[1] and min(abs(r.pos - q) for q in gr[0]) <= SAME_SITE_BP:
                    hit = gr
                    break
            if hit is None:
                hit = [[], set(), nid]
                nid += 1
                groups.append(hit)
            hit[0].append(r.pos)
            hit[1].add(r["sample"])
            pc.at[i, "_rep_ins"] = hit[2]
    # step 3: across replicates, one insertion per identical breakpoint; never two insertions of one replicate
    ri = pc.groupby("_rep_ins").agg(chrom=("chrom", "first"), pos=("pos", "median"), replicate=("replicate", "first"))
    ri = ri.sort_values(["chrom", "pos"])
    ri["cluster"] = -1
    cid = 0
    for ch, g in ri.groupby("chrom", sort=False):
        groups = []   # [positions, replicates, id]
        for k, r in g.iterrows():
            hit = None
            for gr in groups:
                if r.replicate not in gr[1] and min(abs(r.pos - q) for q in gr[0]) <= SAME_SITE_BP:
                    hit = gr
                    break
            if hit is None:
                cid += 1
                hit = [[], set(), cid]
                groups.append(hit)
            hit[0].append(r.pos)
            hit[1].add(r.replicate)
            ri.at[k, "cluster"] = hit[2]
    pc["cluster"] = pc["_rep_ins"].map(ri["cluster"])
    # step 4: recurrent sites = insertions (clusters) of different replicates within RECURRENT_SITE_BP
    cl = pc.groupby("cluster").agg(chrom=("chrom", "first"), pos=("pos", "median"),
                                   reps=("replicate", lambda x: set(x))).sort_values(["chrom", "pos"])
    cl["recurrent_site"] = ""
    sid = 0
    prev = None
    for k, r in cl.iterrows():
        if prev is not None and r.chrom == prev[0] and r.pos - prev[1] <= RECURRENT_SITE_BP:
            cl.at[k, "recurrent_site"] = prev[2]
        else:
            sid += 1
            cl.at[k, "recurrent_site"] = f"site{sid}"
        prev = (r.chrom, r.pos, cl.at[k, "recurrent_site"])
    site_reps = cl.groupby("recurrent_site").reps.agg(lambda s: set().union(*s))
    site_n = cl.groupby("recurrent_site").size()
    recurrent = {s for s in site_n.index if site_n[s] > 1 and len(site_reps[s]) > 1}
    cl["recurrent_site"] = cl.recurrent_site.where(cl.recurrent_site.isin(recurrent), "")
    pc["recurrent_site"] = pc["cluster"].map(cl["recurrent_site"])
    return pc.drop(columns="_rep_ins")


line_samples = set(callers_out.loc[(callers_out.strain == UNIQUE_STRAIN) &
                                   (callers_out.genotype == UNIQUE_GENOTYPE), "sample"])
uc = pd.DataFrame(unique_calls)
uc = uc[uc["sample"].isin(line_samples) & uc.svtype.isin(UNIQUE_TYPES)].dropna(subset=["pos"])
uc = cluster_insertions(uc.sort_values(["chrom", "pos"]).reset_index(drop=True))
uc["fam_label"] = uc.TE_family.fillna("").astype(str).map(fam_label)
uniq = uc.groupby("cluster").agg(
    chrom=("chrom", "first"), pos=("pos", "min"), end=("pos", "max"),
    fam_label=("fam_label", lambda x: x.value_counts().index[0]),
    n_families=("fam_label", "nunique"), n_calls=("sample", "size"),
    n_samples=("sample", "nunique"), samples=("sample", lambda x: ",".join(sorted(set(x)))),
    found_in=("sample_type", lambda x: "pop + SC" if x.nunique() > 1 else x.iloc[0]),
    callers=("caller", lambda x: ",".join(sorted(set(x)))),
    replicates=("replicate", lambda x: ",".join(sorted(set(x)))),
    n_replicates=("replicate", "nunique"), pos_span_bp=("pos", lambda x: int(x.max() - x.min())),
    recurrent_site=("recurrent_site", "first")).reset_index()
uniq["site_class"] = np.where(uniq.n_replicates > 1, "shared (pre-split)",
                              np.where(uniq.recurrent_site != "", "recurrent site", "single replicate"))
tag = f"{UNIQUE_STRAIN}_{UNIQUE_GENOTYPE}"
uniq.to_csv(os.path.join(TABLE_DIR, f"05.T27_TE_unique_{tag}.tsv"), sep="\t", index=False)
uc.merge(uniq[["cluster", "fam_label"]].rename(columns={"fam_label": "cluster_family"}), on="cluster").to_csv(
    os.path.join(TABLE_DIR, f"05.T27_TE_calls_{tag}.tsv"), sep="\t", index=False)
print(f"{tag}: {len(uc)} {'/'.join(sorted(UNIQUE_TYPES))} calls -> {len(uniq)} unique TE insertions "
      f"({uniq.found_in.value_counts().to_dict()}); site classes {uniq.site_class.value_counts().to_dict()}; "
      f"{int((uniq.n_families > 1).sum())} with >1 family among their calls")
print("Wrote", TABLE_DIR)
