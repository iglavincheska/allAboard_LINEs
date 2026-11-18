#!/usr/bin/env python3
"""ChIP-seq QC of the post-evolution lines and mappability of the new passenger insertions (Supp Fig 11).

a  Mappability on the WT 18C R3 SC2 assembly (the evolved WT colony that carries the new insertions; 2own mapping):
   features = MAP_01 table for IPO323_WT_18C_R3_SC2 (Earl Grey TE copies + lifted genes).
   Groups   new insertions   = the TE copy with the largest overlap (>= MIN_OVL of the insertion) with each new
                               insertion of WT R3 SC2 = its pbsv / TrEMOLO calls (TE_01) with the inserted sequence
                               found in the SC2 assembly (lib_sc2_insertions: WT parent -> SC2 PAF; SC2 coordinates)
            old passengers   = the WT-parent passenger copies placed on SC2 (CHIP_00c IPO323_SC2_old_passengers.tsv,
                               lib_liftover; copy_id = the WT-parent copy id), matched the same way, split as in
                               Supp Fig 7 (lib_groups: RNA_02 expressed_* + passenger_5mC_class; expressed copies
                               without a Δ5mC left out).
            other TEs, genes (pilot fam_1058 and passenger-family copies not matched to either table left out)
   k-mer    % of 150-mers unique in the SC2 assembly (MAP_01).
   reads    % uniquely mapped (MAPQ >= 30) read pairs, SC2 ChIP + input (Euler CHIP_read_mappability.slurm 2own
            IPO323_WT_18C_R3_SC2 ...; read_mappability_2own_IPO323_WT_18C_R3_SC2.tsv in local/out/CHIP/); until that
            exists: input proxy = unique / all input coverage (2own <line>_input.{unique,all}.1x.bw), rescaled by the
            unique / all pairs of that input (qc/read_table.tsv) so that it estimates the % of uniquely mapped pairs.
b  Replicate concordance per mark: Spearman correlation of log2(ChIP/input) in 5-kb bins between all 12 ChIP
   replicates (four lines x 3), all on the WT parent assembly (2wtParent), from
   data/08_ChIPseq/FINAL/qc/2wtParent/per_mark_corr/corr_depthnorm_matrix.tsv (chip_corr_norm.py; same samples,
   bins and signal definition as the former PCA).
c  Peak overlap per mark: consensus peaks (>= 2 of 3 replicates) of the four lines on the WT parent assembly
   (2wtParent/6_peaksets/<mark>_<line>.consensus_min2.bed); peaks of all lines merged into regions (any overlap),
   each region labelled with the lines that have a peak there -> UpSet counts (regions and bp); per line: peaks, bp,
   mean unique pairs and FRiP of the replicates (qc/read_table.tsv); gained / lost = regions in the evolved line and
   not its parent / in the parent and not the evolved line.
Outputs  local/out/CHIP/IPO323_SC2_mappability_per_feature.tsv   feature, group, length, k-mer and read mappability
         local/out/CHIP/IPO323_postevol_corr.tsv                   mark, sample_i, sample_j, line_i, line_j,
                                                                   rep_i, rep_j, spearman_rho, same_line
         local/out/CHIP/IPO323_postevol_peak_upset.tsv             mark, combination (lines), n_regions, bp
         local/out/CHIP/IPO323_postevol_peak_lines.tsv             mark, line, peaks, bp, unique pairs, FRiP,
                                                                   gained / lost vs its parent
Needs  pyBigWig.  Run (after MAP_01 IPO323_WT_18C_R3_SC2, CHIP_00a, CHIP_00c): python CHIP_03_postevol_qc.py
"""
import os
import numpy as np
import pandas as pd

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
OUT = os.path.join(LOCAL_OUT, "CHIP")
CHIP = f"{WP2}/data/08_ChIPseq/FINAL"
SC2 = "IPO323_WT_18C_R3_SC2"
KMER_TAB = os.path.join(OUT, f"kmer_mappability_{SC2}_k150.tsv")
READ_MAP = os.path.join(OUT, f"read_mappability_2own_{SC2}.tsv")
COPIES = os.path.join(OUT, "IPO323_SC2_old_passengers.tsv")      # CHIP_00c
READ_TABLE = f"{CHIP}/qc/read_table.tsv"
CORR_TAB = f"{CHIP}/qc/2wtParent/per_mark_corr/corr_depthnorm_matrix.tsv"
PEAKS = f"{CHIP}/2wtParent/6_peaksets"
MARKS = ["H3K4me2", "H3K9me3", "H3K27me3"]
LINES = ["IPO323_WT_parent", "IPO323_WT_18C_R3_SC2", "IPO323_dim2_parent", "IPO323_dim2_18C_R2_SC1"]
PARENT_OF = {"IPO323_WT_18C_R3_SC2": "IPO323_WT_parent", "IPO323_dim2_18C_R2_SC1": "IPO323_dim2_parent"}
MIN_OVL = 0.5            # fraction of the table copy covered by the matched Earl Grey copy
SUBGROUPS = ["passenger: not expressed", "passenger: expressed, 5mC gain", "passenger: expressed, no 5mC gain"]
NEW = "new insertion"


def match(feat, tab):
    """index of the feature (same chrom) with the largest overlap with each table row, if >= MIN_OVL of the row."""
    out = {}
    by = {c: d for c, d in feat.groupby("chrom")}
    for i, r in tab.iterrows():
        d = by.get(r.chrom)
        if d is None:
            continue
        ov = np.minimum(d.end.to_numpy(), r.end) - np.maximum(d.start.to_numpy() - 1, r.start) # 1-based feat, 0/1 tab
        if len(ov) and ov.max() >= MIN_OVL * (r.end - r.start):
            out[i] = d.index[int(np.argmax(ov))]
    return out


def mappability():
    import pyBigWig
    f = pd.read_csv(KMER_TAB, sep="\t")
    f["group2"] = np.where(f.group == "gene", "gene", np.where(f.group == "other TEs", "other TEs", None))
    t = pd.read_csv(COPIES, sep="\t")
    import lib_groups                              # RNA_02 subgroups of the old passengers
    f["table_copy"] = None
    import lib_sc2_insertions
    ins = lib_sc2_insertions.sc2_insertions()
    ins = ins[ins.in_SC2_assembly]
    new = pd.DataFrame({"chrom": ins.sc2_chrom.to_numpy(), "start": ins.sc2_start.astype(int).to_numpy(),
                        "end": ins.sc2_end.astype(int).to_numpy(),
                        "copy_id": [f"{c}:{p}" for c, p in zip(ins.chrom, ins.pos)]})
    old = t[t.group != "new insertions"]
    te = f[f.type == "TE"]
    for rows, is_new in ((new, True), (old, False)):
        m = match(te, rows)
        for i, j in m.items():
            if is_new:
                f.loc[j, "group2"] = NEW
            else:
                f.loc[j, "group2"] = lib_groups.subgroup(rows.loc[i, "copy_id"])     # None -> left out
            f.loc[j, "table_copy"] = rows.loc[i, "copy_id"]
        print(f"  {'new insertions' if is_new else 'old passengers'}: {len(m)} / {len(rows)} matched to an Earl Grey copy")
        if is_new and len(m) < len(rows):
            print("    new insertions without an Earl Grey copy: " +
                  ", ".join(rows.loc[[i for i in rows.index if i not in m], "copy_id"]))
    left = f.group.eq("passenger") & f.group2.isna()
    print(f"  passenger-family copies matched to neither table (left out): {int(left.sum())}")
    print("  groups: " + ", ".join(f"{k} {v}" for k, v in f.group2.value_counts().items()))
    # read-based mappability
    if os.path.exists(READ_MAP):
        rm = pd.read_csv(READ_MAP, sep="\t")
        x = rm[rm["sample"].str.startswith(SC2)].groupby("feature")[["pairs_all", "pairs_unique"]].sum()
        f["read_pct_unique"] = f["copy"].map(100 * x.pairs_unique / x.pairs_all.replace(0, np.nan))
        f["read_pairs_all"] = f["copy"].map(x.pairs_all)
        f["read_source"] = "reads (ChIP + input)"
    else:
        print(f"  NOTE: {READ_MAP} not found (Euler) -> input proxy (unique / all input coverage)")
        rt = pd.read_csv(READ_TABLE, sep="\t")
        r = rt[(rt["mode"] == "2own") & (rt.line == SC2) & (rt.mark == "input")].iloc[0]
        scale = r.pairs_unique_mapq30 / r.pairs_after_dedup_all
        bu = pyBigWig.open(f"{CHIP}/2own/4_bigwig/{SC2}_input.unique.1x.bw")
        ba = pyBigWig.open(f"{CHIP}/2own/4_bigwig/{SC2}_input.all.1x.bw")
        u = np.array([bu.stats(r.chrom, r.start - 1, r.end, type="mean")[0] or np.nan for r in f.itertuples()], float)
        a = np.array([ba.stats(r.chrom, r.start - 1, r.end, type="mean")[0] or np.nan for r in f.itertuples()], float)
        f["read_pct_unique"] = np.clip(100 * scale * u / np.where(a > 0, a, np.nan), 0, 100)
        f["read_source"] = "input proxy"
    f = f[f.group2.notna()].rename(columns={"group": "group_chip01", "group2": "group"})
    f.to_csv(os.path.join(OUT, "IPO323_SC2_mappability_per_feature.tsv"), sep="\t", index=False,
             float_format="%.4g")
    print(f.groupby("group")[["pct_unique_kmer", "read_pct_unique"]].median().round(1).to_string())


def corr():
    p = pd.read_csv(CORR_TAB, sep="\t")
    for k in ("i", "j"):
        p[f"line_{k}"] = "IPO323_" + p[f"sample_{k}"].str.rsplit(" ", n=1).str[0]
        p[f"rep_{k}"] = p[f"sample_{k}"].str.rsplit(" ", n=1).str[1]
    p["same_line"] = p.line_i == p.line_j
    p.to_csv(os.path.join(OUT, "IPO323_postevol_corr.tsv"), sep="\t", index=False, float_format="%.5g")
    off = p[p.sample_i != p.sample_j]
    for mk, d in off.groupby("mark"):
        w, b = d[d.same_line].spearman_rho, d[~d.same_line].spearman_rho
        print(f"  {mk}: within-line rho median {w.median():.3f} (min {w.min():.3f}); "
              f"between-line median {b.median():.3f} (max {b.max():.3f})")


def read_bed(path):
    b = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    return b


def peaks():
    rt = pd.read_csv(READ_TABLE, sep="\t")
    rt = rt[rt["mode"] == "2wtParent"]
    ups, lines = [], []
    for m in MARKS:
        iv = []
        for ln in LINES:
            b = read_bed(f"{PEAKS}/{m}_{ln}.consensus_min2.bed").assign(line=ln)
            iv.append(b)
            q = rt[(rt.line == ln) & (rt.mark == m)]
            lines.append({"mark": m, "line": ln, "peaks": len(b), "bp": int((b.end - b.start).sum()),
                          "unique_pairs_mean": q.pairs_unique_mapq30.mean(), "FRiP_mean": q.FRiP.mean()})
        iv = pd.concat(iv).sort_values(["chrom", "start"]).reset_index(drop=True)
        reg = []                                             # merge overlapping peaks of all lines into regions
        for c, d in iv.groupby("chrom", sort=False):
            cs, ce, mem = None, None, set()
            for r in d.itertuples():
                if cs is None or r.start > ce:
                    if cs is not None:
                        reg.append((c, cs, ce, frozenset(mem)))
                    cs, ce, mem = r.start, r.end, {r.line}
                else:
                    ce, mem = max(ce, r.end), mem | {r.line}
            reg.append((c, cs, ce, frozenset(mem)))
        reg = pd.DataFrame(reg, columns=["chrom", "start", "end", "lines"])
        reg["combo"] = reg.lines.map(lambda s: "|".join(ln for ln in LINES if ln in s))
        u = reg.assign(bp=reg.end - reg.start).groupby("combo").agg(n_regions=("bp", "size"), bp=("bp", "sum"))
        ups.append(u.reset_index().assign(mark=m, n_regions_total=len(reg)))
        for ev, par in PARENT_OF.items():
            g = int(reg.lines.map(lambda s: ev in s and par not in s).sum())
            lo = int(reg.lines.map(lambda s: par in s and ev not in s).sum())
            for d in lines:
                if d["mark"] == m and d["line"] == ev:
                    d.update({"vs_parent": par, "regions_gained": g, "regions_lost": lo})
    ups = pd.concat(ups)[["mark", "combo", "n_regions", "bp", "n_regions_total"]]
    ups.to_csv(os.path.join(OUT, "IPO323_postevol_peak_upset.tsv"), sep="\t", index=False)
    ln = pd.DataFrame(lines)
    ln.to_csv(os.path.join(OUT, "IPO323_postevol_peak_lines.tsv"), sep="\t", index=False, float_format="%.4g")
    print(ln.to_string())


def main():
    os.makedirs(OUT, exist_ok=True)
    print("a) mappability on the SC2 assembly")
    mappability()
    print("b) replicate correlation")
    corr()
    print("c) peak overlap")
    peaks()


if __name__ == "__main__":
    main()
