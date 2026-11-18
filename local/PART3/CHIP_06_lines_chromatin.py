#!/usr/bin/env python3
"""Chromatin of new and old passenger copies in all four IPO323 lines: body values and profiles (Supp Fig 13, trial).

Lines and mapping
  WT parent, +dim2 parent, +dim2 18C R2 SC1  ChIP-seq mapped on the WT parent assembly (2wtParent; copies = MAP_01 WT
                                             parent table, as Supp Fig 10; the +dim2 lines have no new insertions in
                                             our tables)
  WT 18C R3 SC2                              SC2_MAPPING = "2wtParent" (default): old copies and the matched other TEs on
                                             the WT parent assembly like the other lines (the same copies -> paired);
                                             the new insertions from the SC2 own assembly (2own; CHIP_03 SC2 table).
                                             "2own": everything from the own assembly (old copies via their copy id,
                                             own matched-TE subset).
  Signal = mean-of-3 log2(ChIP / input) bigwigs, unique and all reads, each with its own 1x input; NORMALIZE:
  genome-wide mean subtracted per line / mark / read type (default), optionally also divided by the genome-wide SD
  ("genome_z"); values in local/out/CHIP/IPO323_lines_genome_norm.tsv.
Groups  (matched other TEs: lib_match.py — same compartment, similar length and similar TE content of the 0.25-2.5 kb
        flanks)
        old passengers split by lib_groups (RNA_02 expressed_* + passenger_5mC_class; expressed without Δ5mC left out),
        new insertions (WT SC2 only), other TEs = matched subset per assembly (one per passenger copy, same core /
        accessory compartment, length within MATCH_LEN, else MATCH_LEN_WIDE, without replacement, seed MATCH_SEED; the
        same rule as CHIP_05).
Body    per copy the mean over the bp with input reads of that read type (MASK_UNCOVERED_BP; as CHIP_05).
Profile 2 kb flanks in 20 bins + body in 30 bins, strand-oriented; per copy and bin the mean over bp with input reads;
        mean +- SE over copies.
Tests   per group and mark, parent vs evolved on the same copies (paired Wilcoxon; WT: parent vs SC2 via the copy id,
        +dim2: parent vs SC1), unique reads, BH over all tests.
Outputs local/out/CHIP/IPO323_lines_body_per_copy.tsv  line, copy, group, compartment, length, body per mark x read type
        local/out/CHIP/IPO323_lines_body_groups.tsv    line, group, mark, n, median + bootstrap CI, mean + CI (unique, all)
        local/out/CHIP/IPO323_lines_body_paired.tsv    genotype, group, mark, n pairs, median change, P, BH
        local/out/CHIP/IPO323_lines_profiles.tsv       line, group, read type, mark, region, bin, x, mean, se, n
        local/out/CHIP/IPO323_SC2_levels.tsv           line 1 (Fig 3d): WT SC2 own assembly, body and 0.25-2.5 kb flank
                                                       level per group (new insertions, passenger groups, matched TEs,
                                                       random TE junctions, genes): median + CI, vs matched TEs (MWU, BH)
        local/out/CHIP/IPO323_lines_levels.tsv         per line / group / mark: body median + bootstrap CI, difference to
                                                       the matched other TEs of that line (CI), Mann-Whitney P, BH (Fig 3d)
        local/out/CHIP/IPO323_lines_vs_otherTEs.tsv    passenger change relative to matched other TEs: median paired
                                                       change of the passenger group minus the change of the matched
                                                       other-TE medians (evolved - parent), bootstrap 95 % CI and P, BH;
                                                       new insertions (metric "level in SC2"): median body of the new
                                                       copies minus that of the matched other TEs in WT SC2
Needs   pyBigWig, scipy.  Run (after MAP_01 both genomes, RNA_02, CHIP_03): python CHIP_06_lines_chromatin.py (~5 min)
"""
import os
import numpy as np
import pandas as pd
import pyBigWig
from scipy import stats
import lib_match

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
OUT = os.path.join(LOCAL_OUT, "CHIP")
CHIP = f"{WP2}/data/08_ChIPseq/FINAL"
PARENT_FEAT = os.path.join(OUT, "kmer_mappability_IPO323_WT_parent_k150.tsv")
SC2_FEAT = os.path.join(OUT, "IPO323_SC2_mappability_per_feature.tsv")
SC2_MAPPING = "2own"          # WT SC2 for the old copies / other TEs: "2wtParent" (same copies and matched-TE set as the
                              # other lines -> fully paired) or "2own"; the new insertions always come from 2own (they
                              # exist only in the SC2 assembly)
LINES = {   # line -> (bigwig folder, feature set)
    "IPO323_WT_parent": (f"{CHIP}/2wtParent/4_bigwig", "parent"),
    "IPO323_WT_18C_R3_SC2": ((f"{CHIP}/2wtParent/4_bigwig", "parent") if SC2_MAPPING == "2wtParent"
                             else (f"{CHIP}/2own/4_bigwig", "sc2")),
    "IPO323_dim2_parent": (f"{CHIP}/2wtParent/4_bigwig", "parent"),
    "IPO323_dim2_18C_R2_SC1": (f"{CHIP}/2wtParent/4_bigwig", "parent"),
}
PAIRS = {"WT": ("IPO323_WT_parent", "IPO323_WT_18C_R3_SC2"), "+dim2": ("IPO323_dim2_parent", "IPO323_dim2_18C_R2_SC1")}
MARKS = ["H3K4me2", "H3K9me3", "H3K27me3"]
NEW = "new insertion"
SUBGROUPS = ["passenger: not expressed", "passenger: expressed, 5mC gain", "passenger: expressed, no 5mC gain"]
OTHER = "other TEs"
RANDOM_J = "random TE junction"
GROUPS = SUBGROUPS + [OTHER, NEW]
ACCESSORY_FROM = 14
MATCH_LEN = (0.8, 1.25)
MATCH_LEN_WIDE = (0.5, 2.0)
MATCH_SEED = 1
MASK_UNCOVERED_BP = True
FLANK = 2000
FLANK_BINS = 20
BODY_BINS = 30
NORMALIZE = "genome_z"        # "genome_mean": subtract the genome-wide mean log2 ratio of that line / mark / read type
                              # (NORM_BIN bins with input >= NORM_MIN_INPUT); "genome_z": also divide by the genome-wide
                              # SD of those bins (also equalises the dynamic range between libraries); "none": raw
NORM_BIN = 1000
NORM_MIN_INPUT = 0.25
N_BOOT = 2000
L1_FLANK = (250, 2500)        # line-1 flank level (Fig 3d): mean over FLANK_FROM-FLANK_TO bp on both sides
L1_N_RANDOM = 1000            # random TE junctions drawn over TE bp of the SC2 assembly (seed L1_SEED)
L1_N_GENES = 1000             # random subset of genes (seed L1_SEED)
L1_SEED = 1
BOOT_SEED = 1


def bh(p):
    p = np.asarray(p, float)
    out = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    if ok.any():
        q = p[ok]
        o = np.argsort(q)
        a = np.minimum.accumulate((q[o] * len(q) / np.arange(1, len(q) + 1))[::-1])[::-1]
        r = np.empty_like(q)
        r[o] = np.minimum(a, 1)
        out[ok] = r
    return out


def median_ci(v, rng):
    v = np.asarray(v, float)
    if len(v) < 2:
        return np.nan, np.nan
    return tuple(np.percentile(np.median(rng.choice(v, (N_BOOT, len(v)), replace=True), axis=1), [2.5, 97.5]))


def match_other(f):
    """flag the matched other-TE subset (lib_match: compartment, length, flank TE content; one per passenger copy)."""
    f["flank_te"] = lib_match.flank_te_fraction(f, f)
    pas = f[f.group2.isin(SUBGROUPS + [NEW])]
    pool = f[f.group2 == "other_pool"]
    used = lib_match.match(pas, pool)
    f.loc[used, "group2"] = OTHER
    q = f.loc[used]
    print(f"    matched TEs {len(q)} / passengers {len(pas)}: flank TE {q.flank_te.mean():.2f} vs "
          f"{pas.flank_te.mean():.2f}, length {q.length.median():.0f} vs {pas.length.median():.0f}")
    return f[f.group2.isin(GROUPS)].copy()


def features():
    import lib_groups                              # RNA_02 subgroups of the old passengers (None -> left out)
    cls = lib_groups.subgroup
    out = {}
    p = pd.read_csv(PARENT_FEAT, sep="\t")
    p = p[p.type == "TE"].reset_index(drop=True)
    p["copy_id"] = p["copy"]
    p["group2"] = np.where(p.group == "passenger", p["copy"].map(cls),
                           np.where(p.group == "other TEs", "other_pool", None))
    s = pd.read_csv(SC2_FEAT, sep="\t")
    s = s[s.type == "TE"].reset_index(drop=True)
    s["copy_id"] = np.where(s.group.str.startswith("passenger"), s.table_copy, s["copy"])
    s["group2"] = np.where(s.group == NEW, NEW, np.where(s.group.str.startswith("passenger"),
                                                       s.copy_id.map(cls), np.where(s.group == "other TEs",
                                                                                    "other_pool", None)))
    for k, d in (("parent", p), ("sc2", s)):
        d["compartment"] = lib_match.compartment(d.chrom)
        out[k] = match_other(d)
        print(f"  {k}: " + ", ".join(f"{g} {n}" for g, n in out[k].group2.value_counts().items()))
    return out


def profile_bins(L, strand):
    fb = FLANK // FLANK_BINS
    edges = np.linspace(FLANK, FLANK + L, BODY_BINS + 1).astype(int)
    body = [("body", i, edges[i], max(edges[i + 1], edges[i] + 1)) for i in range(BODY_BINS)]
    up = [("up", i, i * fb, (i + 1) * fb) for i in range(FLANK_BINS)]
    dn = [("down", i, FLANK + L + i * fb, FLANK + L + (i + 1) * fb) for i in range(FLANK_BINS)]
    if strand == "-":
        up, dn = ([("up", i, a, b) for i, (_, _, a, b) in enumerate(reversed(dn))],
                  [("down", i, a, b) for i, (_, _, a, b) in enumerate(reversed(up))])
        body = [("body", i, a, b) for i, (_, _, a, b) in enumerate(reversed(body))]
    return up + body + dn


def genome_stats(inp, bw, clen):
    """genome-wide mean and SD of the log2 ratio over NORM_BIN bins with input coverage >= NORM_MIN_INPUT."""
    v_all = []
    for c, L in clen.items():
        nb = max(L // NORM_BIN, 1)
        ic = np.array(inp.stats(c, 0, L, type="mean", nBins=nb), float)
        v = np.array(bw.stats(c, 0, L, type="mean", nBins=nb), float)
        v_all.append(v[(np.nan_to_num(ic) >= NORM_MIN_INPUT) & np.isfinite(v)])
    v = np.concatenate(v_all)
    return v.mean(), v.std()


NORM_ROWS = []


def run_line(line, bwdir, f):
    """body values (per copy) and profile accumulators for one line."""
    body = {}
    prof = []
    for mode in ("unique", "all"):
        inp = pyBigWig.open(f"{bwdir}/{line}_input.{mode}.1x.bw")
        bws = {m: pyBigWig.open(f"{bwdir}/{line}_{m}_mean.{mode}.log2ratio.bw") for m in MARKS}
        clen = inp.chroms()
        nrm = {}
        for m in MARKS:
            mu, sd = genome_stats(inp, bws[m], clen) if NORMALIZE != "none" else (0.0, 1.0)
            nrm[m] = (mu, sd if NORMALIZE == "genome_z" else 1.0)
            NORM_ROWS.append({"line": line, "read_type": mode, "mark": m, "genome_mean": mu, "genome_sd": sd,
                              "normalize": NORMALIZE})
        acc = {}
        vals = {m: [] for m in MARKS}
        for r in f.itertuples():
            if r.chrom not in clen:
                for m in MARKS:
                    vals[m].append(np.nan)
                continue
            a0, b0 = r.start - 1 - FLANK, r.end + FLANK
            a, b = max(a0, 0), min(b0, clen[r.chrom])
            pl, pr = a - a0, b0 - b
            iv = np.concatenate([np.zeros(pl), np.nan_to_num(np.array(inp.values(r.chrom, a, b), float)), np.zeros(pr)])
            keep = iv > 0 if MASK_UNCOVERED_BP else np.ones(len(iv), bool)
            vv = {m: (np.concatenate([np.full(pl, np.nan), np.array(bws[m].values(r.chrom, a, b), float),
                                      np.full(pr, np.nan)]) - nrm[m][0]) / nrm[m][1] for m in MARKS}
            L = r.end - r.start + 1
            for m in MARKS:
                x = vv[m][FLANK:FLANK + L][keep[FLANK:FLANK + L]]
                x = x[np.isfinite(x)]
                vals[m].append(x.mean() if len(x) else np.nan)
            for reg, i, x0, x1 in profile_bins(L, r.strand):
                k = keep[x0:x1]
                for m in MARKS:
                    v = vv[m][x0:x1][k]
                    v = v[np.isfinite(v)]
                    if len(v):
                        acc.setdefault((r.group2, m, reg, i), []).append(v.mean())
        for m in MARKS:
            body[f"{m}{'' if mode == 'unique' else '_all'}"] = vals[m]
        for (g, m, reg, i), v in acc.items():
            v = np.asarray(v)
            xx = {"up": -FLANK + (i + 0.5) * FLANK / FLANK_BINS, "body": (i + 0.5) / BODY_BINS,
                  "down": (i + 0.5) * FLANK / FLANK_BINS}[reg]
            prof.append({"line": line, "group": g, "read_type": mode, "mark": m, "region": reg, "bin": i, "x": xx,
                         "mean": v.mean(), "se": v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan,
                         "n": len(v), "n_copies": int((f.group2 == g).sum())})
    b = f[["copy", "copy_id", "group2", "compartment", "chrom", "start", "end", "length"]].rename(
        columns={"group2": "group"}).assign(line=line, **body)
    return b, prof


def sc2_levels(feats):
    """line 1 (Fig 3d): body and near-flank levels within WT SC2 (own assembly) for the passenger groups, the new
    insertions, the matched other TEs, random TE junctions (flank only) and genes; vs the matched TEs."""
    line = "IPO323_WT_18C_R3_SC2"
    bwdir = f"{CHIP}/2own/4_bigwig"
    f = feats["sc2"].copy()
    rng = np.random.default_rng(L1_SEED)
    allf = pd.read_csv(SC2_FEAT, sep="\t")
    te = allf[allf.type == "TE"]
    tl = (te.end - te.start + 1).to_numpy()
    pick = rng.choice(len(te), L1_N_RANDOM, p=tl / tl.sum())
    pos = te.start.to_numpy()[pick] + rng.integers(0, tl[pick])
    rj = pd.DataFrame({"chrom": te.chrom.to_numpy()[pick], "start": pos, "end": pos, "group2": RANDOM_J})
    gn = allf[allf.type == "gene"]
    gn = gn.iloc[rng.choice(len(gn), min(L1_N_GENES, len(gn)), replace=False)][["chrom", "start", "end"]] \
        .assign(group2="gene")
    sites = pd.concat([f[["chrom", "start", "end", "group2"]], rj, gn], ignore_index=True)
    inp = pyBigWig.open(f"{bwdir}/{line}_input.unique.1x.bw")
    bws = {m: pyBigWig.open(f"{bwdir}/{line}_{m}_mean.unique.log2ratio.bw") for m in MARKS}
    clen = inp.chroms()
    nrm = {m: (genome_stats(inp, bws[m], clen) if NORMALIZE != "none" else (0.0, 1.0)) for m in MARKS}
    nrm = {m: (mu, sd if NORMALIZE == "genome_z" else 1.0) for m, (mu, sd) in nrm.items()}
    vals = {(reg, m): [] for reg in ("body", "flank") for m in MARKS}
    for r in sites.itertuples():
        L = clen.get(r.chrom, 0)
        ivs = {"body": [(r.start - 1, r.end)] if r.end > r.start else [],
               "flank": [(r.start - 1 - L1_FLANK[1], r.start - 1 - L1_FLANK[0]), (r.end + L1_FLANK[0], r.end + L1_FLANK[1])]}
        for reg, iv in ivs.items():
            acc = {m: [] for m in MARKS}
            for a, b in iv:
                a, b = max(a, 0), min(b, L)
                if b <= a:
                    continue
                keep = np.nan_to_num(np.array(inp.values(r.chrom, a, b), float)) > 0
                for m in MARKS:
                    v = np.array(bws[m].values(r.chrom, a, b), float)[keep]
                    acc[m].append(v[np.isfinite(v)])
            for m in MARKS:
                v = np.concatenate(acc[m]) if acc[m] else np.array([])
                vals[(reg, m)].append((v.mean() - nrm[m][0]) / nrm[m][1] if len(v) else np.nan)
    for (reg, m), v in vals.items():
        sites[f"{m}_{reg}"] = v
    rows = []
    for reg in ("body", "flank"):
        for m in MARKS:
            ref = sites.loc[sites.group2 == OTHER, f"{m}_{reg}"].dropna().to_numpy()
            for g in [NEW] + SUBGROUPS + [OTHER, RANDOM_J, "gene"]:
                v = sites.loc[sites.group2 == g, f"{m}_{reg}"].dropna().to_numpy()
                if not len(v):
                    continue
                bv = np.median(rng.choice(v, (N_BOOT, len(v))), axis=1)
                r = {"region": reg, "mark": m, "group": g, "n": len(v), "median": np.median(v),
                     "ci95_low": np.percentile(bv, 2.5), "ci95_high": np.percentile(bv, 97.5)}
                if g != OTHER and len(ref):
                    r.update({"diff_vs_otherTEs": np.median(v) - np.median(ref),
                              "P_MWU_vs_otherTEs": stats.mannwhitneyu(v, ref).pvalue})
                rows.append(r)
    out = pd.DataFrame(rows)
    out["P_BH"] = bh(out["P_MWU_vs_otherTEs"])
    out.to_csv(os.path.join(OUT, "IPO323_SC2_levels.tsv"), sep="\t", index=False, float_format="%.5g")
    sites.to_csv(os.path.join(OUT, "IPO323_SC2_levels_per_site.tsv"), sep="\t", index=False, float_format="%.4g")
    print(out.round(3).to_string(index=False))


def main():
    os.makedirs(OUT, exist_ok=True)
    feats = features()
    sc2_levels(feats)
    bodies, profs = [], []
    for line, (bwdir, fs) in LINES.items():
        print(f"  {line} ({fs} copies, {os.path.basename(os.path.dirname(bwdir))})")
        b, p = run_line(line, bwdir, feats[fs])
        bodies.append(b)
        profs += p
    if SC2_MAPPING == "2wtParent":                             # new insertions: SC2 on its own assembly
        line = "IPO323_WT_18C_R3_SC2"
        print(f"  {line} (new insertions, 2own)")
        b, p = run_line(line, f"{CHIP}/2own/4_bigwig", feats["sc2"][feats["sc2"].group2 == NEW])
        bodies.append(b)
        profs += p
    nr = pd.DataFrame(NORM_ROWS)
    nr.to_csv(os.path.join(OUT, "IPO323_lines_genome_norm.tsv"), sep="\t", index=False, float_format="%.5g")
    print(nr.pivot_table(index=["read_type", "mark"], columns="line", values=["genome_mean", "genome_sd"])
          .round(3).to_string())
    B = pd.concat(bodies, ignore_index=True)
    B.to_csv(os.path.join(OUT, "IPO323_lines_body_per_copy.tsv"), sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(profs).sort_values(["line", "group", "read_type", "mark", "region", "bin"]).to_csv(
        os.path.join(OUT, "IPO323_lines_profiles.tsv"), sep="\t", index=False, float_format="%.5g")
    rng = np.random.default_rng(BOOT_SEED)
    rows = []
    for line in LINES:
        for g in GROUPS:
            x = B[(B.line == line) & (B.group == g)]
            if not len(x):
                continue
            for m in MARKS:
                r = {"line": line, "group": g, "mark": m, "n_total": len(x)}
                for pre, col in (("", m), ("all_", f"{m}_all")):
                    v = x[col].dropna().to_numpy()
                    lo, hi = median_ci(v, rng)
                    se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan
                    r.update({f"{pre}n": len(v), f"{pre}median": np.median(v) if len(v) else np.nan,
                              f"{pre}median_ci95_low": lo, f"{pre}median_ci95_high": hi,
                              f"{pre}mean": v.mean() if len(v) else np.nan,
                              f"{pre}ci95_low": v.mean() - 1.96 * se if len(v) else np.nan,
                              f"{pre}ci95_high": v.mean() + 1.96 * se if len(v) else np.nan})
                rows.append(r)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "IPO323_lines_body_groups.tsv"), sep="\t", index=False,
                              float_format="%.4g")
    pr = []
    for gt, (par, ev) in PAIRS.items():
        for g in SUBGROUPS:                                   # same copies in parent and evolved (copy id)
            a = B[(B.line == par) & (B.group == g)].set_index("copy_id")
            e = B[(B.line == ev) & (B.group == g)].set_index("copy_id")
            ids = a.index.intersection(e.index)
            for m in MARKS:
                x, y = a.loc[ids, m], e.loc[ids, m]
                ok = x.notna() & y.notna()
                d = (y - x)[ok]
                pr.append({"genotype": gt, "group": g, "mark": m, "n_pairs": int(ok.sum()),
                           "median_change": d.median() if len(d) else np.nan,
                           "P_paired_wilcoxon": stats.wilcoxon(y[ok], x[ok]).pvalue if ok.sum() > 1 and (d != 0).any()
                           else np.nan})
    P = pd.DataFrame(pr)
    P["P_BH"] = bh(P.P_paired_wilcoxon)
    P.to_csv(os.path.join(OUT, "IPO323_lines_body_paired.tsv"), sep="\t", index=False, float_format="%.5g")

    # passenger change relative to matched other TEs (difference in differences)
    rng = np.random.default_rng(BOOT_SEED)
    dr = []
    for gt, (par, ev) in PAIRS.items():
        oa = B[(B.line == par) & (B.group == OTHER)].set_index("copy_id")
        oe = B[(B.line == ev) & (B.group == OTHER)].set_index("copy_id")
        same = len(oa.index.intersection(oe.index)) == len(oa) == len(oe)    # same matched-TE copies in both lines
        for g in SUBGROUPS:
            a = B[(B.line == par) & (B.group == g)].set_index("copy_id")
            e = B[(B.line == ev) & (B.group == g)].set_index("copy_id")
            ids = a.index.intersection(e.index)
            for m in MARKS:
                x, y = a.loc[ids, m], e.loc[ids, m]
                ok = x.notna() & y.notna()
                pc = (y - x)[ok].to_numpy()                      # paired passenger change
                if same:                                        # paired other-TE change (same copies)
                    oc = (oe.loc[oa.index, m] - oa[m]).dropna().to_numpy()
                    ta, te = oa[m].dropna().to_numpy(), oe[m].dropna().to_numpy()
                    if not len(pc) or not len(oc):
                        continue
                    stat = np.median(pc) - np.median(oc)
                    bs = (np.median(rng.choice(pc, (N_BOOT, len(pc))), axis=1) -
                          np.median(rng.choice(oc, (N_BOOT, len(oc))), axis=1))
                else:                                           # different copy sets: change of the medians
                    ta, te = oa[m].dropna().to_numpy(), oe[m].dropna().to_numpy()
                    if not len(pc) or not len(ta) or not len(te):
                        continue
                    stat = np.median(pc) - (np.median(te) - np.median(ta))
                    bs = (np.median(rng.choice(pc, (N_BOOT, len(pc))), axis=1) -
                          (np.median(rng.choice(te, (N_BOOT, len(te))), axis=1) -
                           np.median(rng.choice(ta, (N_BOOT, len(ta))), axis=1)))
                pb = min(1.0, 2 * min((bs <= 0).mean(), (bs >= 0).mean()) + 1 / N_BOOT)
                dr.append({"genotype": gt, "group": g, "mark": m, "n_pairs": len(pc), "n_other_parent": len(ta),
                           "n_other_evolved": len(te),
                           "rel_parent": np.median(x[ok]) - np.median(ta),
                           "rel_evolved": np.median(y[ok]) - np.median(te),
                           "paired_otherTEs": same,
                           "passenger_change": np.median(pc),
                           "otherTE_change": np.median(oc) if same else np.median(te) - np.median(ta),
                           "change_vs_otherTEs": stat, "ci95_low": np.percentile(bs, 2.5),
                           "ci95_high": np.percentile(bs, 97.5), "P_bootstrap": pb})
    # new insertions (WT SC2 only, no parental copy): level relative to the matched other TEs in WT SC2
    ev = PAIRS["WT"][1]
    nw = B[(B.line == ev) & (B.group == NEW)]
    oe = B[(B.line == ev) & (B.group == OTHER)]
    for m in MARKS:
        a_, b_ = nw[m].dropna().to_numpy(), oe[m].dropna().to_numpy()
        if not len(a_) or not len(b_):
            continue
        stat = np.median(a_) - np.median(b_)
        bs = (np.median(rng.choice(a_, (N_BOOT, len(a_))), axis=1) -
              np.median(rng.choice(b_, (N_BOOT, len(b_))), axis=1))
        dr.append({"genotype": "WT", "group": NEW, "mark": m, "n_pairs": len(a_), "n_other_parent": np.nan,
                   "n_other_evolved": len(b_), "paired_otherTEs": False, "metric": "level in SC2",
                   "rel_parent": np.nan, "rel_evolved": stat, "passenger_change": np.nan, "otherTE_change": np.nan,
                   "change_vs_otherTEs": stat, "ci95_low": np.percentile(bs, 2.5), "ci95_high": np.percentile(bs, 97.5),
                   "P_bootstrap": min(1.0, 2 * min((bs <= 0).mean(), (bs >= 0).mean()) + 1 / N_BOOT)})
    # absolute body levels per line and group (median, bootstrap CI) and the difference to the matched TEs of that line
    lv = []
    for line in LINES:
        o = B[(B.line == line) & (B.group == OTHER)]
        for g in GROUPS:
            x = B[(B.line == line) & (B.group == g)]
            if not len(x):
                continue
            for m in MARKS:
                v, t = x[m].dropna().to_numpy(), o[m].dropna().to_numpy()
                if not len(v):
                    continue
                bv = np.median(rng.choice(v, (N_BOOT, len(v))), axis=1)
                row = {"line": line, "group": g, "mark": m, "n": len(v), "median": np.median(v),
                       "ci95_low": np.percentile(bv, 2.5), "ci95_high": np.percentile(bv, 97.5)}
                if g != OTHER and len(t):
                    bd = bv - np.median(rng.choice(t, (N_BOOT, len(t))), axis=1)
                    row.update({"diff_vs_otherTEs": np.median(v) - np.median(t),
                                "diff_ci95_low": np.percentile(bd, 2.5), "diff_ci95_high": np.percentile(bd, 97.5),
                                "P_MWU_vs_otherTEs": stats.mannwhitneyu(v, t).pvalue})
                lv.append(row)
    LV = pd.DataFrame(lv)
    LV["P_BH"] = bh(LV["P_MWU_vs_otherTEs"]) if "P_MWU_vs_otherTEs" in LV else np.nan
    LV.to_csv(os.path.join(OUT, "IPO323_lines_levels.tsv"), sep="\t", index=False, float_format="%.5g")
    D = pd.DataFrame(dr)
    if "metric" not in D.columns:
        D["metric"] = np.nan
    D["metric"] = D["metric"].fillna("change (evolved - parent)")
    D["P_BH"] = bh(D.P_bootstrap)
    D.to_csv(os.path.join(OUT, "IPO323_lines_vs_otherTEs.tsv"), sep="\t", index=False, float_format="%.5g")
    print("\nchange relative to matched other TEs:")
    print(D[["genotype", "group", "mark", "passenger_change", "otherTE_change", "change_vs_otherTEs", "ci95_low",
             "ci95_high", "P_BH"]].to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    print(P.to_string(index=False, float_format=lambda v: f"{v:.3g}"))


if __name__ == "__main__":
    main()
