#!/usr/bin/env python3
"""Evolved lines (18 C, T27 populations): every novelty, support and frequency filter of the TE analysis.

Run after the TE merge pipeline (local/te_merge_pipeline -> local/out/te_merge, annotation only) and before
TE_01_SV_TE.py, which classifies and counts what this script keeps and applies no filter of its own.

Novelty, for both sample types:
  pbsv     joint call: the sample ALT, the parent of the same genotype 0/0 with 0 alt reads (v2 lists,
           SVs/novel/<strain>/<sample>.novel_svs.bed; populations and single colonies)
  TrEMOLO  no joint genotype: no TE call of the line's parent within PARENT_TE_WINDOW bp
Support, every caller: reads > MIN_READS and freq/VAF > POP_MIN_FREQ % (populations) or > SC_MIN_FREQ % (single
colonies: clonal, a real call is carried by nearly all reads). pbsv: joint-call AD; TrEMOLO: freq / n_reads.

A. pbsv novel SVs (populations and single colonies)
  IDs: the joint call's IDs differ from the per-sample VCFs the merge pipeline annotated. Each novel SV is given
  the ID of the matching record in the sample's own VCF (same chromosome and SV type, position within
  MATCH_WINDOW bp, size within MATCH_SIZE_TOL; nearest wins; id_source "per_sample"). Without a match it keeps
  its joint ID (id_source "joint", joint-only) and takes its TE annotation from the merge pipeline's joint step
  (te_merge/joint/<strain>/joint_te.bed, column TE_family_joint_only). Joint-only SVs are mostly called because
  another sample carries them; a few are the sample's own call placed > MATCH_WINDOW bp away in its own VCF.
  Support rule as above (BND exempt); the rest is listed in 03.T27_18C_low_support_removed.tsv.
  BND: the v2 lists have no BND records; they are added from the joint VCF with the v2 rule for the other types
  (checked on IPO323: identical lists): >= 1 alt read in the sample, 0 in its parent. The two records of one
  junction (IDs A-B and B-A) are counted once. BND are never TE-annotated.

B. TE calls (populations and single colonies, 18 C)
  Every INS/DUP/DEL call in merged_te.both (merge_support BOTH*), merged_te.vcf_only and merged_te.tremolo_only,
  plus the supported joint-only TE SVs of part A (file "joint call"; "pbsv + TrEMOLO" if a TrEMOLO call of the
  sample lies within JOINT_TREMOLO_WINDOW bp, else "pbsv only"). One row per call, with:
    novel / in_parent  novelty rule of the caller (column novelty_rule)
    passes_support     support rule (pbsv: from the matched novel SV's joint AD; False if not novel)
    dup_of_joint       TrEMOLO-only call already counted with a joint-only pbsv TE SV
    kept               passes_support and novel and not dup_of_joint
  TE_01 uses kept for every TE count from this table: TrEMOLO only (populations), all single-colony counts and
  the population vs single-colony comparison (F7); F6 uses all TrEMOLO-only calls with in_parent False. The
  population pbsv TE counts (F1/F4) come from part A and are the same calls as the kept pbsv rows here.

Outputs (local/out/TE/):
  03.T27_18C_summary.tsv              one row per population: sample, strain, genotype, dim2_status, replicate,
                                      sample_type, snp_total, sv_total (novel SVs after the support rule + BND
                                      junctions), sv_BND, sv_removed_low_support
  03.T27_18C_novel_SVs.tsv            novel SVs kept (A), populations: sample, chrom, pos, id, type, size, mate,
                                      alt_reads, depth, vaf_pct, id_joint, id_source, TE_family_joint_only,
                                      joint_tremolo_match
  03.T27_18C_novel_SVs_SC.tsv         the same for the single colonies (support rule > SC_MIN_FREQ %; + BND)
  03.T27_18C_low_support_removed.tsv  novel SVs below the support rule, populations and single colonies
  03.T27_18C_joint_only_carriers.tsv  every joint-only novel SV (populations and SCs) with all samples carrying
                                      alt reads: GT(AD)
  03.T27_18C_novel_BND.tsv            one row per novel BND junction and evolved sample (populations and SCs)
  03.T27_18C_TE_calls.tsv             every TE call of the evolved samples with the flags of B

Sample names: the merge pipeline and TrEMOLO use the earlier sample names; three v2 names differ (NAME_MAP).
Run: python TE_00_inputs.py      (seconds)
"""
import os
import glob
import gzip
import re
import numpy as np
import pandas as pd
import lib5mc as L

PB = f"{L.WP2}/data/09_PacBio/FINAL"
OUT_DIR = os.path.join(L.LOCAL_OUT, "TE")
MATCH_WINDOW = 10           # bp (joint-call SV <-> per-sample VCF record)
MATCH_SIZE_TOL = 0.30       # relative SV size difference
TE_MERGE_DIR = os.path.join(L.LOCAL_OUT, "te_merge")           # local/te_merge_pipeline output
JOINT_TE_BED = os.path.join(TE_MERGE_DIR, "joint", "{strain}", "joint_te.bed")
# Support rule, every caller: reads > MIN_READS and freq/VAF > POP_MIN_FREQ (populations) or SC_MIN_FREQ (single
# colonies: clonal, a real call is carried by nearly all reads). pbsv: joint-call AD; TrEMOLO: freq / n_reads.
MIN_READS = 2
POP_MIN_FREQ = 5.0          # %
SC_MIN_FREQ = 50.0          # %
TE_TYPES = {"INS", "DUP", "DEL"}
# TrEMOLO-only calls (no joint genotype): removed if any parent TE call lies within PARENT_TE_WINDOW bp
PARENT_TE_WINDOW = 10       # bp (was 500 until Nov 2026)
# a kept joint-only pbsv TE SV is "pbsv + TrEMOLO" if a TrEMOLO call of the sample lies within this window; that
# TrEMOLO call is then not counted again as TrEMOLO only
JOINT_TREMOLO_WINDOW = 10   # bp, as the merge pipeline's merge_window
# parent folder in TE_MERGE_DIR per line (line = sample name before "_18C_")
PARENT_TE_SAMPLE = {
    "1_IPO323-WT": "1-IPO323-WT-PB", "2_IPO323_+dim2": "2-IPO323+dim2-PB",
    "3_IR0126B-WT": "3-IR0126B-WT-PB", "4_IR0126B_-dim2": "4-IR0126B-dim2-PB",
    "5_3D7-WT": "5_3D7-WT_parent", "6_3D7_+dim2_c13": "6_3D7+dim2_c13",
    "9_IR0148B-WT": "9_IR0148B-WT_parent", "10_IR0148B_-dim2_c219": "10_IR0148B-dim2_c219_parent",
}
PARENT_TE_FILES = ["tremolo_te.bed", "vcf_te.bed", "merged_te.both.tsv", "merged_te.vcf_only.tsv",
                   "merged_te.tremolo_only.tsv"]
# merge file -> (caller, freq column, read column)
TE_CALL_FILES = {"merged_te.both.tsv": ("pbsv + TrEMOLO", "vaf", "alt_reads"),
                 "merged_te.vcf_only.tsv": ("pbsv only", "vaf", "alt_reads"),
                 "merged_te.tremolo_only.tsv": ("TrEMOLO only", "freq", "n_reads")}

# v2 sample name -> name used by the TE merge pipeline / TrEMOLO / the earlier tables
NAME_MAP = {"2_IPO323+dim2_18C_T27_R3": "2_IPO323_+dim2_18C_T27_R3",
            "4_IR0126B_-dim2_c101_18C_T27_R2": "4_IR0126B_-dim2_18C_T27_R2",
            "4_IR0126B_-dim2_c101_18C_T27_R3": "4_IR0126B_-dim2_18C_T27_R3"}
GENOTYPE_OLD = {"WT": "WT", "+dim2": "+dim2", "Δdim2": "-dim2"}      # labels used by TE_01 (LINE_ORDER)


def read_vcf(path):
    rows = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
            svtype = info.get("SVTYPE", "")
            try:
                size = abs(int(info.get("SVLEN", "nan")))
            except ValueError:
                size = np.nan
            if np.isnan(size) and svtype == "DEL":
                size = int(info.get("END", f[1])) - int(f[1])
            rows.append({"chrom": f[0], "pos": int(f[1]), "id": f[2], "type": svtype, "size": size})
    return pd.DataFrame(rows)


def read_joint(path):
    """joint pbsv VCF -> (sample names, {id: record}) with per-sample GT / AD."""
    names, recs = [], {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                names = line.rstrip("\n").split("\t")[9:]
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
            fmt = f[8].split(":")
            gt_i, ad_i = fmt.index("GT"), (fmt.index("AD") if "AD" in fmt else None)
            geno = {}
            for n, g in zip(names, f[9:]):
                g = g.split(":")
                geno[n] = (g[gt_i], g[ad_i] if ad_i is not None and ad_i < len(g) else ".")
            recs[f[2]] = {"chrom": f[0], "pos": int(f[1]), "ref": f[3], "alt": f[4],
                          "svtype": info.get("SVTYPE", ""), "svlen": info.get("SVLEN", "0"), "geno": geno}
    return names, recs


BND_ID = re.compile(r"pbsv\.BND\.(\S+?:\d+)-(\S+?:\d+)$")


def novel_bnd(names, recs, sample, parent):
    """Novel BND junctions of one sample: >= 1 alt read in the sample, 0 in the parent; mates counted once."""
    rows, seen = [], set()
    if sample not in names or parent not in names:
        print(f"  WARNING BND: {sample} or {parent} not in the joint VCF")
        return rows
    for rid, rec in recs.items():
        if rec["svtype"] != "BND":
            continue
        a = alt_count(rec["geno"][sample][1])
        if a < 1 or alt_count(rec["geno"][parent][1]) > 0:
            continue
        m = BND_ID.match(rid)
        key = frozenset(m.groups()) if m else rid
        if key in seen:
            continue
        seen.add(key)
        ad = [x for x in str(rec["geno"][sample][1]).split(",") if x not in ("", ".")]
        dp = sum(int(x) for x in ad) if ad else np.nan
        mate = m.group(2) if m else ""
        rows.append({"chrom": rec["chrom"], "pos": rec["pos"], "id": rid, "mate": mate, "alt_reads": a,
                     "depth": dp, "vaf_pct": 100 * a / dp if dp else np.nan, "GT": rec["geno"][sample][0]})
    return rows


def alt_count(ad):
    a = [x for x in str(ad).split(",") if x not in ("", ".")]
    return sum(int(x) for x in a[1:]) if len(a) > 1 else 0


def read_tsv(path):
    t = pd.read_csv(path, sep="\t", dtype={"chrom": str, "#chrom": str, "svid": str, "match_chrom": str})
    return t.rename(columns={"#chrom": "chrom"})


def parent_positions(parent):
    """(chrom, start) of every TE call of the parent folder (no filter), incl. the TrEMOLO side of merged rows.
    None if the folder has no readable file."""
    out = []
    for fname in PARENT_TE_FILES:
        path = os.path.join(TE_MERGE_DIR, parent, fname)
        if not os.path.exists(path):
            continue
        t = read_tsv(path)
        if not {"chrom", "start"} <= set(t.columns):
            continue
        out.append(t[["chrom", "start"]])
        if {"match_chrom", "match_start"} <= set(t.columns):
            out.append(t[["match_chrom", "match_start"]].set_axis(["chrom", "start"], axis=1))
    if not out:
        return None
    pp = pd.concat(out, ignore_index=True).dropna()
    pp["start"] = pd.to_numeric(pp.start, errors="coerce")
    return {c: g.start.to_numpy() for c, g in pp.groupby(pp.chrom.astype(str))}


def min_freq(sample_type):
    return SC_MIN_FREQ if sample_type == "SC" else POP_MIN_FREQ


def supported(alt, vaf, sample_type):
    return bool(alt > MIN_READS and vaf > min_freq(sample_type))      # NaN -> False


def tremolo_calls(sample):
    """All TrEMOLO calls of a sample (tremolo_te.bed, no filter): chrom -> array of starts (0-based)."""
    path = os.path.join(TE_MERGE_DIR, sample, "tremolo_te.bed")
    if not os.path.exists(path):
        return {}
    t = read_tsv(path)
    t["start"] = pd.to_numeric(t.start, errors="coerce")
    return {c: g.start.to_numpy() for c, g in t.groupby(t.chrom.astype(str))}


def near_any(pos_by_chrom, chrom, pos0, window):
    a = pos_by_chrom.get(str(chrom))
    return a is not None and bool((np.abs(a - pos0) <= window).any())


CALL_COLS = ["sample", "sample_type", "line", "caller", "file", "svid", "chrom", "pos", "svtype", "length",
             "TE_family", "match_TE_family", "freq_pct", "freq_pct_TrEMOLO", "reads", "novelty_rule", "novel",
             "min_freq_pct", "min_reads", "passes_support", "parent_checked", "in_parent", "dup_of_joint", "kept"]


def te_calls(sample, sample_type, line, nov):
    """Every INS/DUP/DEL TE call of one evolved sample with the flags of part B.
    nov: this sample's novel SVs (part A, before the support rule; columns id, id_source, alt_reads, vaf_pct, ...)."""
    min_f = min_freq(sample_type)
    nov = nov[nov.type != "BND"]
    ps_nov = nov[nov.id_source == "per_sample"].drop_duplicates("id").set_index("id")
    rows = []
    # pbsv calls of the merge files: novel = matched to a novel SV of the joint call; support from the joint AD
    for fname, (caller, fcol, rcol) in TE_CALL_FILES.items():
        path = os.path.join(TE_MERGE_DIR, sample, fname)
        if not os.path.exists(path):
            print(f"  MISSING: {path}")
            continue
        t = read_tsv(path)
        if t.empty:
            continue
        if fname == "merged_te.both.tsv":
            t = t[t.merge_support.str.startswith("BOTH", na=False)]
        t = t[t.svtype.isin(TE_TYPES)]
        d = pd.DataFrame({
            "caller": caller, "file": fname, "svid": t.svid, "chrom": t.chrom.astype(str),
            "pos": pd.to_numeric(t.start, errors="coerce"), "svtype": t.svtype, "length": t.get("length"),
            "TE_family": t.get("TE_family", ""), "match_TE_family": t.get("match_TE_family", ""),
            "freq_pct": pd.to_numeric(t[fcol], errors="coerce"),
            "freq_pct_TrEMOLO": pd.to_numeric(t["match_freq"] if "match_freq" in t else
                                              (t["freq"] if "freq" in t else np.nan), errors="coerce"),
            "reads": pd.to_numeric(t[rcol], errors="coerce")})
        if caller == "TrEMOLO only":
            d["novelty_rule"] = f"no parent TE call within {PARENT_TE_WINDOW} bp"
            d["passes_support"] = (d.freq_pct > min_f) & (d.reads > MIN_READS)
        else:
            d["novelty_rule"] = "joint call (parent 0/0, 0 alt reads)"
            d["novel"] = d.svid.isin(ps_nov.index)
            j = ps_nov.reindex(d.svid)
            d["passes_support"] = [supported(a, v, sample_type) for a, v in zip(j.alt_reads, j.vaf_pct)]
        rows.append(d)
    # joint-only novel TE SVs (no record in the sample's own VCF): from the joint call, if supported
    jo = nov[(nov.id_source == "joint") & (nov.TE_family_joint_only != "")]
    tre = tremolo_calls(sample)
    jrows = []
    for v in jo.itertuples():
        if not supported(v.alt_reads, v.vaf_pct, sample_type):
            continue
        both = near_any(tre, v.chrom, v.pos - 1, JOINT_TREMOLO_WINDOW)
        jrows.append({"caller": "pbsv + TrEMOLO" if both else "pbsv only", "file": "joint call", "svid": v.id,
                      "chrom": str(v.chrom), "pos": v.pos - 1, "svtype": v.type, "length": v.size,
                      "TE_family": v.TE_family_joint_only, "match_TE_family": "", "freq_pct": v.vaf_pct,
                      "freq_pct_TrEMOLO": np.nan, "reads": v.alt_reads,
                      "novelty_rule": "joint call (parent 0/0, 0 alt reads)", "novel": True, "passes_support": True})
    if jrows:
        rows.append(pd.DataFrame(jrows))
    rows = [r_ for r_ in rows if len(r_)]
    if not rows:
        return pd.DataFrame(columns=CALL_COLS)
    c = pd.concat(rows, ignore_index=True)
    c = c.assign(sample=sample, sample_type=sample_type, line=line, min_freq_pct=min_f, min_reads=MIN_READS)
    is_tre = c.caller == "TrEMOLO only"
    # TrEMOLO-only: positional parent filter
    pp = parent_positions(PARENT_TE_SAMPLE.get(line, ""))
    c["parent_checked"] = True
    c["in_parent"] = False
    if pp is None:
        print(f"  WARNING {sample}: parent TE calls for {line} not found; TrEMOLO-only calls not parent-filtered")
        c.loc[is_tre, "parent_checked"] = False
    elif is_tre.any():
        c.loc[is_tre, "in_parent"] = [near_any(pp, ch, p, PARENT_TE_WINDOW)
                                      for ch, p in zip(c.chrom[is_tre], c.pos[is_tre])]
        c.loc[is_tre, "novel"] = ~c.in_parent[is_tre].astype(bool)
    c.loc[~is_tre, "in_parent"] = ~c.novel[~is_tre].astype(bool)
    # TrEMOLO-only calls already counted with a joint-only pbsv TE SV
    jb = c[(c.file == "joint call") & (c.caller == "pbsv + TrEMOLO")]
    jpos = {ch: g.pos.to_numpy() for ch, g in jb.groupby("chrom")}
    c["dup_of_joint"] = [bool(t_) and near_any(jpos, ch, p, JOINT_TREMOLO_WINDOW)
                         for t_, ch, p in zip(is_tre, c.chrom, c.pos)]
    c["kept"] = c.passes_support.astype(bool) & ~c.in_parent.astype(bool) & ~c.dup_of_joint
    c["reads"] = pd.to_numeric(c.reads, errors="coerce").astype("Int64")
    return c[CALL_COLS]


def novel_svs(r, old, caches):
    """Part A for one evolved sample: novel SVs of the v2 list with per-sample / joint IDs and the joint-only TE
    annotation (before the support rule), + carrier rows of the joint-only ones."""
    joint_cache, jte_cache = caches
    bed = f"{PB}/SVs/novel/{r.strain}/{r.sample}.novel_svs.bed"
    nov = pd.read_csv(bed, sep="\t") if os.path.exists(bed) else pd.DataFrame()
    nov = nov.rename(columns={"#chrom": "chrom"})
    ps = read_vcf(f"{PB}/SVs/per_sample/{r.sample}.pbsv.vcf.gz")
    rows, carriers_out, n_match = [], [], 0
    for v in nov.itertuples():
        cand = ps[(ps.chrom == v.chrom) & (ps.type == v.svtype)]
        cand = cand[(cand.pos - (v.start + 1)).abs() <= MATCH_WINDOW]
        size = abs(float(v.svlen)) if pd.notna(v.svlen) else np.nan
        if np.isfinite(size) and size > 0 and len(cand):
            cand = cand[(cand["size"] - size).abs() <= MATCH_SIZE_TOL * size]
        if len(cand):
            best = cand.iloc[(cand.pos - (v.start + 1)).abs().argmin()]
            sid, src = best["id"], "per_sample"
            n_match += 1
        else:
            sid, src = v.id, "joint"
        ad = [int(x) for x in str(v.AD).split(",") if x not in ("", ".")]
        alt = sum(ad[1:]) if len(ad) > 1 else np.nan
        dp = float(v.DP) if pd.notna(v.DP) and float(v.DP) > 0 else np.nan
        vaf = 100 * alt / dp if np.isfinite(dp) and np.isfinite(alt) else np.nan
        if src == "joint" and r.strain not in jte_cache:
            p_ = JOINT_TE_BED.format(strain=r.strain)
            if not os.path.exists(p_):
                raise SystemExit(f"ERROR: {p_} missing (run the TE merge pipeline first)")
            jb = read_tsv(p_)
            jte_cache[r.strain] = dict(zip(jb.svid, jb.TE_family))
        rows.append({"sample": old, "chrom": v.chrom, "pos": v.start + 1, "id": sid, "type": v.svtype,
                     "size": size, "mate": "", "alt_reads": alt, "depth": dp, "vaf_pct": vaf,
                     "id_joint": v.id, "id_source": src,
                     "TE_family_joint_only": jte_cache[r.strain].get(v.id, "") if src == "joint" else ""})
        if src != "joint":
            continue
        if r.strain not in joint_cache:
            joint_cache[r.strain] = read_joint(f"{PB}/SVs/{r.strain}.joint.pbsv.vcf.gz")
        names, recs = joint_cache[r.strain]
        rec = recs.get(v.id)
        if rec is None:
            print(f"  WARNING {r.sample}: {v.id} not in the joint VCF")
            continue
        carriers = [(n, gt, a) for n, (gt, a) in rec["geno"].items() if alt_count(a) > 0]
        carriers_out.append({"sample": old, "sample_v2": r.sample, "strain": r.strain, "id_joint": v.id,
                             "chrom": v.chrom, "pos": v.start + 1, "type": v.svtype, "size": size,
                             "alt_reads": alt, "depth": dp, "vaf_pct": vaf, "n_carriers": len(carriers),
                             "max_alt_reads_other": max([alt_count(a) for n, _, a in carriers if n != r.sample],
                                                        default=0),
                             "carriers": " | ".join(f"{n}={gt}({a})" for n, gt, a in carriers)})
    return rows, carriers_out, n_match, len(nov)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    samples = pd.read_csv(f"{PB}/pacbio_samples.tsv", sep="\t")
    evolved = samples[samples.type.isin(["population", "single colony"])]
    snps = pd.read_csv(f"{PB}/final_snps_all.tsv", sep="\t").groupby("sample").size()
    caches = ({}, {})
    joint_cache = caches[0]
    sv_rows, sum_rows, carrier_rows, bnd_rows, call_rows, low_rows, sc_sv_rows = [], [], [], [], [], [], []
    for r in evolved.itertuples():
        old = NAME_MAP.get(r.sample, r.sample)
        st = "pop" if r.type == "population" else "SC"
        rows, car, n_match, n_nov = novel_svs(r, old, caches)
        carrier_rows += car
        if r.strain not in joint_cache:
            joint_cache[r.strain] = read_joint(f"{PB}/SVs/{r.strain}.joint.pbsv.vcf.gz")
        bnd = novel_bnd(*joint_cache[r.strain], r.sample, r.parent_normal)
        bnd_rows += [{"sample_v2": r.sample, "sample": old, "strain": r.strain, "type": r.type,
                      "parent": r.parent_normal, **b} for b in bnd]
        nov = pd.DataFrame(rows, columns=["sample", "chrom", "pos", "id", "type", "size", "mate", "alt_reads",
                                          "depth", "vaf_pct", "id_joint", "id_source", "TE_family_joint_only"])
        # B. TE calls of the merge pipeline (+ supported joint-only TE SVs)
        m = re.match(r"(.+?)_18C_(T27_R\d+|R\d+_SC\d+)$", old)
        jt = pd.DataFrame()
        if m and os.path.isdir(os.path.join(TE_MERGE_DIR, old)):
            jt = te_calls(old, st, m.group(1), nov)
            call_rows.append(jt)
        elif m:
            print(f"  MISSING merge-pipeline folder: {old}")
        # A. support rule (BND exempt)
        ok = np.array([supported(a, v, st) for a, v in zip(nov.alt_reads, nov.vaf_pct)], dtype=bool)
        low_rows.append(nov[~ok].assign(sample_type=st))
        bnd_df = pd.DataFrame([{"sample": old, "chrom": b["chrom"], "pos": b["pos"], "id": b["id"], "type": "BND",
                                "size": np.nan, "mate": b["mate"], "alt_reads": b["alt_reads"], "depth": b["depth"],
                                "vaf_pct": b["vaf_pct"], "id_joint": b["id"], "id_source": "joint_BND",
                                "TE_family_joint_only": ""} for b in bnd])
        if st == "SC":
            sc_sv_rows += [nov[ok], bnd_df]
            print(f"{old} (SC): {n_nov} novel SVs ({n_match} matched; {int((~ok).sum())} below the support rule) "
                  f"+ {len(bnd)} BND junctions")
            continue
        nov = nov[ok].copy()
        # joint-only TE SVs: matched by a TrEMOLO call? (from part B, same rule)
        jm = set(jt.loc[(jt.file == "joint call") & (jt.caller == "pbsv + TrEMOLO"), "svid"]) if len(jt) else set()
        nov["joint_tremolo_match"] = [(i in jm) if (s_ == "joint" and f_ != "") else pd.NA
                                      for i, s_, f_ in zip(nov.id, nov.id_source, nov.TE_family_joint_only)]
        sv_rows += [nov, bnd_df]
        rep = r.sample.split("_")[-1]
        sum_rows.append({"sample": old, "sample_v2": r.sample, "strain": r.strain,
                         "genotype": GENOTYPE_OLD[r.genotype], "dim2_status": r.dim2_status, "replicate": rep,
                         "sample_type": "population (T27)", "snp_total": int(snps.get(r.sample, 0)),
                         "sv_total": int(ok.sum()) + len(bnd), "sv_BND": len(bnd),
                         "sv_removed_low_support": int((~ok).sum())})
        print(f"{old}: {n_nov} novel SVs ({n_match} matched to a per-sample VCF record; {int((~ok).sum())} removed "
              f"by the support rule) + {len(bnd)} BND junctions")

    pd.DataFrame(bnd_rows, columns=["sample_v2", "sample", "strain", "type", "parent", "chrom", "pos", "id", "mate",
                                    "alt_reads", "depth", "vaf_pct", "GT"]) \
        .to_csv(os.path.join(OUT_DIR, "03.T27_18C_novel_BND.tsv"), sep="\t", index=False)
    print(f"{len(bnd_rows)} novel BND junctions over all evolved samples -> 03.T27_18C_novel_BND.tsv")
    pd.DataFrame(carrier_rows).to_csv(os.path.join(OUT_DIR, "03.T27_18C_joint_only_carriers.tsv"), sep="\t",
                                      index=False)
    pd.DataFrame(sum_rows).to_csv(os.path.join(OUT_DIR, "03.T27_18C_summary.tsv"), sep="\t", index=False)
    sv = pd.concat([x for x in sv_rows if len(x)], ignore_index=True)
    sv.to_csv(os.path.join(OUT_DIR, "03.T27_18C_novel_SVs.tsv"), sep="\t", index=False)
    pd.concat([x for x in sc_sv_rows if len(x)], ignore_index=True) \
        .to_csv(os.path.join(OUT_DIR, "03.T27_18C_novel_SVs_SC.tsv"), sep="\t", index=False)
    low = pd.concat([x for x in low_rows if len(x)], ignore_index=True)
    low.to_csv(os.path.join(OUT_DIR, "03.T27_18C_low_support_removed.tsv"), sep="\t", index=False)
    lp = low[low.sample_type == "pop"]
    print(f"Support rule (alt reads > {MIN_READS}; VAF > {POP_MIN_FREQ:g}% populations / > {SC_MIN_FREQ:g}% single "
          f"colonies; BND exempt): populations {len(lp)} removed (per-sample "
          f"{int((lp.id_source == 'per_sample').sum())}, joint-only {int((lp.id_source == 'joint').sum())}; "
          f"TE-annotated joint-only {int((lp.TE_family_joint_only != '').sum())}); single colonies "
          f"{int((low.sample_type == 'SC').sum())} below the rule")
    calls = pd.concat([c for c in call_rows if len(c)], ignore_index=True)
    calls.to_csv(os.path.join(OUT_DIR, "03.T27_18C_TE_calls.tsv"), sep="\t", index=False)
    print(f"03.T27_18C_TE_calls.tsv: {calls['sample'].nunique()} samples, {len(calls)} TE calls, "
          f"{int(calls.kept.sum())} kept")
    print(calls.groupby(["sample_type", "caller"]).agg(n=("kept", "size"), novel=("novel", "sum"),
                                                        passes_support=("passes_support", "sum"),
                                                        kept=("kept", "sum")).to_string())
    print("Wrote", OUT_DIR)


if __name__ == "__main__":
    main()
