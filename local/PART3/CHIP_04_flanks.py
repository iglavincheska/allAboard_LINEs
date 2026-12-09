#!/usr/bin/env python3
"""Chromatin change in the flanks of new and old passenger copies after evolution (Supp Fig 12).

Mapping (SC2_MAPPING, command-line argument): "2own" (default) = each line on its own genome: WT parent, +dim2 parent
and +dim2 18C R2 SC1 on the WT parent assembly (their own genome; +dim2 SC1 has no new TEs), WT 18C R3 SC2 on its own
assembly (2own bigwigs / peaks), every site lifted from the WT parent assembly with the minimap2 PAF (lib_liftover.py;
new insertions = edges of the inserted copy in SC2) -> IPO323_flank_*.tsv; "2wtParent" = all four lines on the WT
parent assembly (as before; robustness) -> IPO323_flank_*_2wtParent.tsv. Signal = mean-of-3-replicates log2(ChIP / input) bigwigs (uniquely mapped reads,
data/08_ChIPseq/FINAL/2wtParent/4_bigwig/<line>_<mark>_mean.unique.log2ratio.bw), NORMALIZE: minus the genome-wide mean
of that line and mark and, for "genome_z" (default), divided by its genome-wide SD (1-kb bins with unique input coverage
>= MIN_INPUT_COV); bp with unique input coverage below
MIN_INPUT_COV in a line are left out for that line.

Sites (junctions, WT parent coordinates)
  new insertion          (in the +dim2 comparison: the same sites, which stayed empty - +dim2 SC1 has no new TEs)
                         the new insertions of the WT 18C R3 SC2 colony = its pbsv / TrEMOLO calls (TE_01) with the
                         inserted sequence in the SC2 assembly (lib_sc2_insertions; WT parent position = the empty
                         site in the parent); junctions = the insertion point on both sides
  passenger subgroups    old passenger copies (MAP_01 WT-parent table, fam_148 / 164 / 1222) split as Supp Fig 10
                         (lib_groups, RNA_02): not expressed / expressed, 5mC gain / expressed, no gain; junctions = start (upstream
                         flank) and end (downstream flank) of the copy
  other TEs              matched other-TE copies (lib_match.py: one per old passenger copy, same core / accessory
                         compartment, similar length and flank TE content; as CHIP_06); junctions = copy start / end
  random TE junction     N_RANDOM positions drawn uniformly over TE bp (Earl Grey copies of MAP_01, as the TE universe of
                         Supp Fig 9; seed RANDOM_SEED); junction = the point, both sides
Flanks  both sides pooled by distance from the junction, FLANK_MIN to FLANK_MAX bp, in WINDOW-bp windows (first window
        FLANK_MIN to WINDOW); per site and window the mean over both sides (bp-weighted, NaN where no input).
Delta   evolved - parent of the same genotype (WT: SC2 - WT parent; +dim2: SC1 - +dim2 parent), per site.
a  per window: mean delta +- SE over sites (WT; all groups); plus the TE body of the copies (region = "body", window -1;
   not defined for new insertions / random junctions, which have no body in the parent assembly).
b  peak coverage: % of the FLANK_MIN-B_MAX flank bp covered by consensus peaks (>= 2 / 3 replicates; 6_peaksets) in
   the parent and the evolved line, mean +- SE per group; paired Wilcoxon evolved vs parent per group, change
   (evolved - parent) of each group vs random TE junctions (Mann-Whitney); BH per genotype and test (both genotypes;
   the figure shows +dim2).
c  ANCOVA (two references: random TE junctions, and matched other TEs for the old passengers; column "reference")
   per mark, genotype and flank set (FLANK_MIN-2.5 kb and FLANK_MIN-5 kb): after ~ before + group (OLS, reference =
   random TE junction; groups = passenger subgroups + random; new insertions only with C_WITH_NEW) -> group coefficient
   (adjusted difference from random TE junctions) +- 95 % CI, P.
d  per site mean log2 ratio over the FLANK_MIN-5 kb flanks in each of the four lines (passenger subgroups + random).
Outputs  local/out/CHIP/IPO323_flank_sites.tsv          one row per site: group, junction(s), per line x mark flank
                                                         means (2.5 / 5 kb), peak coverage per line x mark
         local/out/CHIP/IPO323_flank_windows.tsv        genotype, mark, group, window, mean delta, se, n
         local/out/CHIP/IPO323_flank_windows_gmean.tsv  the same on log2(ChIP / input) - genome-wide mean (no SD)
         local/out/CHIP/IPO323_flank_peak_change.tsv    genotype, mark, group, parent / evolved peak coverage, change, P
         local/out/CHIP/IPO323_flank_ancova.tsv         genotype, mark, flank, term, coef, se, CI, P, n;
                                                         P_BH for matched-reference group terms across genotypes,
                                                         marks, flank ranges and groups
         local/out/CHIP/IPO323_flank_interaction.tsv    WT vs +dim2: group x genotype term of one ANCOVA over both
                                                         genotypes (after ~ before x genotype + group x genotype; ref.
                                                         matched TEs / +dim2), per mark and flank, BH
         local/out/CHIP/IPO323_flank_genome_means.tsv   genome-wide mean per line / mark
         local/out/CHIP/IPO323_flank_robust.tsv         rank-based per-site tests vs matched TEs (MWU, Hodges-Lehmann,
                                                         > matched-TE Q75, rank ANCOVA; WT - +dim2 per site), BH
         local/out/CHIP/IPO323_body_ancova.tsv          TE body ANCOVA per genotype / mark (old passengers vs matched
                                                         TEs; genome z), BH; IPO323_body_interaction.tsv: WT x +dim2
         local/out/CHIP/IPO323_flank_slopes.tsv         after ~ before slope per genotype, mark, flank, group
Needs  pyBigWig, scipy.  Run (after MAP_01, RNA_02, CHIP_00a, CHIP_03): python CHIP_04_flanks.py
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
CHIP = f"{WP2}/data/08_ChIPseq/FINAL/2wtParent"
BW = f"{CHIP}/4_bigwig"
PEAKS = f"{CHIP}/6_peaksets"
KMER_TAB = os.path.join(OUT, "kmer_mappability_IPO323_WT_parent_k150.tsv")
MARKS = ["H3K4me2", "H3K9me3", "H3K27me3"]
SC2 = "IPO323_WT_18C_R3_SC2"
SC2_MAPPING = "2own"       # "2own": WT 18C R3 SC2 on its own assembly (sites lifted from the WT parent assembly with
                           # PAF; new insertions = the edges of the inserted copy) -> outputs IPO323_flank_*.tsv;
                           # "2wtParent": all four lines on the WT parent assembly -> IPO323_flank_*_2wtParent.tsv
                           # (robustness); command line: python CHIP_04_flanks.py [2own|2wtParent]
PAF = os.path.join(OUT, "IPO323_WT_parent_to_SC2.paf")      # minimap2 -x asm5 -c --cs SC2.fa WT_parent.fa
SC2_FEAT = os.path.join(OUT, "IPO323_SC2_mappability_per_feature.tsv")   # CHIP_03: SC2 copies incl. new insertions
OWN = f"{WP2}/data/08_ChIPseq/FINAL/2own"
NEW_MATCH_BP = 1000        # a lifted insertion point must lie within this distance of an SC2 new-insertion copy
LEN_RATIO = (0.8, 1.25)    # lifted copy length / parent copy length accepted
PAIRS = {"WT": ("IPO323_WT_parent", "IPO323_WT_18C_R3_SC2"),
         "+dim2": ("IPO323_dim2_parent", "IPO323_dim2_18C_R2_SC1")}
LINES = [l for p in PAIRS.values() for l in p]
NEW = "new insertion"
SUBGROUPS = ["passenger: not expressed", "passenger: expressed, 5mC gain", "passenger: expressed, no 5mC gain"]
RANDOM = "random TE junction"
N_RANDOM = 1000
RANDOM_SEED = 1
FLANK_MIN = 250
FLANK_MAX = 5000
WINDOW = 500
B_MAX = 5000              # b: peak coverage flank FLANK_MIN-B_MAX
C_FLANKS = {"5kb": (250, 5000), "0.25-2.5kb": (250, 2500), "2.5-5kb": (2500, 5000)}   # name -> (from, to) bp
C_WITH_NEW = True         # c: include the new insertions as a group in the WT ANCOVA
MIN_INPUT_COV = 0.25
PEAK_DENOM = "mappable"    # b: flank peak coverage per mappable bp ("mappable", as Supp Fig 10b) or per bp ("all");
                           # applies to the unique-read peaks only - the all-read peaks always use all flank bp
MIN_MAPPABLE_BP = 200      # b: sites with fewer mappable flank bp get no peak coverage
NORM_BIN = 1000
NORMALIZE = "genome_z"    # "genome_mean": subtract the genome-wide mean log2 ratio of the line / mark; "genome_z":
                          # also divide by its genome-wide SD (equalises library dynamic range; as Fig 3c/d, CHIP_06)
OTHER = "other TEs"       # matched other-TE copies (copy edges): one per old passenger copy, same core / accessory
ACCESSORY_FROM = 14       # compartment, length within MATCH_LEN (else MATCH_LEN_WIDE), seed MATCH_SEED (as CHIP_06)
MATCH_LEN = (0.8, 1.25)
MATCH_LEN_WIDE = (0.5, 2.0)
MATCH_SEED = 1


ROBUST_BH_WITHIN = ("mark",)      # BH family of IPO323_flank_robust: ("mark",) = within each mark, across its
#                                   flanks and groups; ("mark", "flank") = within each mark and flank; () would
#                                   pool every test in the table, including marks and flanks never shown


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def add_flank_ancova_bh(table):
    table = table.copy()
    eligible = (table.reference == OTHER) & ~table.term.isin(["intercept", "before"]) & table.P.notna()
    table["P_BH"] = np.nan
    table.loc[eligible, "P_BH"] = bh(table.loc[eligible, "P"].to_numpy())
    return table


def bw_dir(l):
    return f"{OWN}/4_bigwig" if (SC2_MAPPING == "2own" and l == SC2) else BW


def peak_dir(l):
    return f"{OWN}/6_peaksets" if (SC2_MAPPING == "2own" and l == SC2) else PEAKS


def lift_sites(s):
    """SC2 coordinates of every site (own assembly): copies = lifted start / end (same chromosome, length ratio within
    LEN_RATIO), random junctions = lifted point, new insertions = edges of the SC2 new-insertion copy nearest to the
    lifted insertion point (within NEW_MATCH_BP)."""
    import lib_liftover
    lf = lib_liftover.Lift(PAF)
    f = pd.read_csv(SC2_FEAT, sep="\t", low_memory=False)
    newc = f[f.group == NEW]
    out = []
    for r in s.itertuples():
        c, a, b = None, np.nan, np.nan
        if r.group == NEW:
            c0, p = lf.point(r.chrom, r.j_left)
            n = newc[newc.chrom == c0]
            if c0 is not None and len(n):
                dd = np.minimum((n.start - 1 - p).abs(), (n.end - p).abs())
                if dd.min() <= NEW_MATCH_BP:
                    k = dd.idxmin()
                    c, a, b = c0, int(n.loc[k, "start"]) - 1, int(n.loc[k, "end"])
        elif r.j_right > r.j_left:
            c1, a1 = lf.point(r.chrom, r.j_left)
            c2, b1 = lf.point(r.chrom, r.j_right - 1)
            if c1 is not None and c1 == c2 and LEN_RATIO[0] <= (b1 + 1 - a1) / (r.j_right - r.j_left) <= LEN_RATIO[1]:
                c, a, b = c1, a1, b1 + 1
        else:
            c, a = lf.point(r.chrom, r.j_left)
            b = a
        out.append((c, a, b))
    s["sc2_chrom"] = [o[0] for o in out]
    s["sc2_j_left"] = [o[1] for o in out]
    s["sc2_j_right"] = [o[2] for o in out]
    ok = s.sc2_chrom.notna()
    print("lifted to SC2: " + ", ".join(f"{g} {int(ok[s.group == g].sum())}/{int((s.group == g).sum())}"
                                         for g in s.group.unique()))
    return s


def main():
    import sys
    global SC2_MAPPING, SUF
    if len(sys.argv) > 1:
        SC2_MAPPING = sys.argv[1]
    SUF = "" if SC2_MAPPING == "2own" else "_2wtParent"
    print(f"SC2 mapping: {SC2_MAPPING} (outputs IPO323_flank_*{SUF}.tsv)")
    os.makedirs(OUT, exist_ok=True)
    f = pd.read_csv(KMER_TAB, sep="\t")
    te = f[f.type == "TE"].reset_index(drop=True)
    import lib_groups                              # RNA_02 subgroups of the old passengers
    # ---- sites ------------------------------------------------------------------------------------------------
    rows = []
    import lib_sc2_insertions
    ins = lib_sc2_insertions.sc2_insertions()
    print(f"WT R3 SC2 insertion calls: {len(ins)}, with the insertion in the SC2 assembly (used): "
          f"{int(ins.in_SC2_assembly.sum())}")
    for r in ins[ins.in_SC2_assembly].itertuples():
        rows.append({"site": f"{r.chrom}:{r.pos}", "group": NEW, "family": r.fam_label, "chrom": r.chrom,
                     "j_left": int(r.pos), "j_right": int(r.pos)})
    p = te[te.group == "passenger"].copy()
    p["subgroup"] = lib_groups.subgroup_of(p["copy"]).to_numpy()
    p = p[p.subgroup.notna()]                      # expressed copies without a Δ5mC are left out
    for r in p.itertuples():
        g = r.subgroup
        rows.append({"site": r.copy, "group": g, "family": r.family, "chrom": r.chrom, "j_left": r.start - 1,
                     "j_right": r.end})
    # matched other TEs (lib_match: same rule and seed as CHIP_06 on the WT parent assembly)
    te["compartment"] = lib_match.compartment(te.chrom)
    te["flank_te"] = lib_match.flank_te_fraction(te, te)
    used = lib_match.match(te.loc[p.index], te[te.group == "other TEs"])
    for r in te.loc[sorted(used)].itertuples():
        rows.append({"site": r.copy, "group": OTHER, "family": r.family, "chrom": r.chrom, "j_left": r.start - 1,
                     "j_right": r.end})
    rng = np.random.default_rng(RANDOM_SEED)
    tl = (te.end - te.start + 1).to_numpy()
    pick = rng.choice(len(te), N_RANDOM, p=tl / tl.sum())
    for k, i in enumerate(pick):
        r = te.iloc[i]
        pos = int(r.start - 1 + rng.integers(0, tl[i]))
        rows.append({"site": f"random_{k + 1}", "group": RANDOM, "family": r.family, "chrom": r.chrom,
                     "j_left": pos, "j_right": pos})
    s = pd.DataFrame(rows)
    print("sites: " + ", ".join(f"{k} {v}" for k, v in s.group.value_counts().items()))
    own = SC2_MAPPING == "2own"
    if own:
        s = lift_sites(s)

    def coords(l, r):
        """(chrom, j_left, j_right) of site r in the assembly line l is mapped on (None if not lifted)."""
        if own and l == SC2:
            if not isinstance(r.sc2_chrom, str):
                return None, 0, 0
            return r.sc2_chrom, int(r.sc2_j_left), int(r.sc2_j_right)
        return r.chrom, int(r.j_left), int(r.j_right)

    # ---- genome means -----------------------------------------------------------------------------------------
    bws = {(l, m): pyBigWig.open(f"{bw_dir(l)}/{l}_{m}_mean.unique.log2ratio.bw") for l in LINES for m in MARKS}
    inp = {l: pyBigWig.open(f"{bw_dir(l)}/{l}_input.unique.1x.bw") for l in LINES}
    clens = {l: inp[l].chroms() for l in LINES}
    gm, gsd = {}, {}
    for l in LINES:
        acc = {m: [0.0, 0, 0.0] for m in MARKS}
        for c, L in clens[l].items():
            nb = max(L // NORM_BIN, 1)
            ic = np.array(inp[l].stats(c, 0, L, type="mean", nBins=nb), float)
            for m in MARKS:
                v = np.array(bws[(l, m)].stats(c, 0, L, type="mean", nBins=nb), float)
                ok = (np.nan_to_num(ic) >= MIN_INPUT_COV) & np.isfinite(v)
                acc[m][0] += v[ok].sum()
                acc[m][1] += ok.sum()
                acc[m][2] += (v[ok] ** 2).sum()
        for m in MARKS:
            gm[(l, m)] = acc[m][0] / acc[m][1]
            gsd[(l, m)] = np.sqrt(acc[m][2] / acc[m][1] - gm[(l, m)] ** 2) if NORMALIZE == "genome_z" else 1.0
    pd.DataFrame([{"line": l, "mark": m, "genome_mean_log2ratio": gm[(l, m)], "genome_sd": gsd[(l, m)],
                   "normalize": NORMALIZE} for l in LINES for m in MARKS]) \
        .to_csv(os.path.join(OUT, f"IPO323_flank_genome_means{SUF}.tsv"), sep="\t", index=False, float_format="%.5g")
    print("genome means: " + ", ".join(f"{l.replace('IPO323_', '')} {m} {gm[(l, m)]:+.3f}" for l in LINES
                                       for m in MARKS))

    # ---- per site, window, line, mark -------------------------------------------------------------------------
    edges = [FLANK_MIN] + list(range(WINDOW, FLANK_MAX + 1, WINDOW))
    nwin = len(edges) - 1
    W = {(l, m): np.zeros((len(s), nwin, 2)) for l in LINES for m in MARKS}   # [..., 0] = sum, [..., 1] = bp
    # Both lines of a pair are summarised over the SAME bp: a bp contributes only if it passes
    # MIN_INPUT_COV and has a finite value in BOTH lines of that pair. Masking each line separately
    # made the parent and the evolved line average different bp -- the excluded bp are almost all
    # TE-derived (> 93%) and the WT parent input is the shallowest library, so the per-line mask
    # removed ~15x more bp from the parent than from the evolved line and put a composition term
    # into every ancestor-vs-evolved difference. bp are matched by DISTANCE from the junction, not
    # by coordinate, so this also works when SC2 sits on its own assembly (SC2_MAPPING = "2own")
    # and it drops distances lost to contig-end clipping in only one line.
    dall = np.arange(FLANK_MAX + 1)
    win_all = np.clip(np.searchsorted(edges, dall, side="left") - 1, 0, nwin - 1)
    for i, r in enumerate(s.itertuples()):
        for pair_lines in PAIRS.values():
            for side in ("up", "dn"):
                dv, dok = {}, {}
                for l in pair_lines:
                    ch, jl, jr = coords(l, r)
                    cl = clens[l].get(ch)
                    if cl is None:
                        continue
                    a0, b0 = ((jl - FLANK_MAX, jl - FLANK_MIN) if side == "up"
                              else (jr + FLANK_MIN, jr + FLANK_MAX))
                    a, b = max(a0, 0), min(b0, cl)
                    if b <= a:
                        continue
                    pos = np.arange(a, b)
                    dist = (jl - pos) if side == "up" else (pos - jr + 1)
                    sel = (dist >= FLANK_MIN) & (dist <= FLANK_MAX)
                    if not sel.any():
                        continue
                    d = dist[sel]
                    ok = np.zeros(FLANK_MAX + 1, bool)
                    ok[d] = np.nan_to_num(np.array(inp[l].values(ch, a, b), float))[sel] >= MIN_INPUT_COV
                    dok[l] = ok
                    for m in MARKS:
                        vv = np.full(FLANK_MAX + 1, np.nan)
                        vv[d] = np.array(bws[(l, m)].values(ch, a, b), float)[sel]
                        dv[(l, m)] = vv
                if len(dok) < len(pair_lines):      # one line has no data here: no paired comparison
                    continue
                for m in MARKS:
                    shared = np.ones(FLANK_MAX + 1, bool)
                    for l in pair_lines:
                        shared &= dok[l] & np.isfinite(dv[(l, m)])
                    if not shared.any():
                        continue
                    w = win_all[shared]
                    for l in pair_lines:
                        W[(l, m)][i, :, 0] += np.bincount(w, weights=dv[(l, m)][shared], minlength=nwin)
                        W[(l, m)][i, :, 1] += np.bincount(w, minlength=nwin)
    # TE body (copies only: j_right > j_left; new insertions and random junctions have no body in the parent)
    Bsum = {(l, m): np.full(len(s), np.nan) for l in LINES for m in MARKS}
    Braw = {(l, m): np.full(len(s), np.nan) for l in LINES for m in MARKS}    # raw log2 ratio (no normalisation)
    Bmap = {l: np.full(len(s), np.nan) for l in LINES}      # mappable bp per copy per line (bodies stay per-line:
    Blen = {l: np.full(len(s), np.nan) for l in LINES}      # lifted copies differ in length, bp are not 1:1)
    for i, r in enumerate(s.itertuples()):
        if r.group != NEW and r.j_right <= r.j_left:            # random junctions: no body
            continue
        for l in LINES:
            if r.group == NEW and not (own and l == SC2):       # new insertions: body only in SC2 (own assembly)
                continue
            ch, jl, jr = coords(l, r)
            if ch not in clens[l] or jr <= jl:
                continue
            ok_in = np.nan_to_num(np.array(inp[l].values(ch, jl, jr), float)) >= MIN_INPUT_COV
            Bmap[l][i] = int(ok_in.sum())           # mappable bp of this copy in this line
            Blen[l][i] = int(jr - jl)               # copy length in this line
            for m in MARKS:
                v = np.array(bws[(l, m)].values(ch, jl, jr), float)
                ok = ok_in & np.isfinite(v)
                if ok.any():
                    Bsum[(l, m)][i] = (v[ok].mean() - gm[(l, m)]) / gsd[(l, m)]
                    Braw[(l, m)][i] = v[ok].mean()
    for (l, m), v in Bsum.items():
        s[f"{m}_{l}_body"] = v                                   # genome z
        s[f"{m}_{l}_body_raw"] = Braw[(l, m)]                    # raw log2(ChIP / input)
    for l in LINES:
        s[f"{l}_body_mappable_bp"] = Bmap[l]
        s[f"{l}_body_bp"] = Blen[l]
    win_mean = {k: (np.where(v[..., 1] > 0, v[..., 0] / np.where(v[..., 1] > 0, v[..., 1], 1), np.nan) - gm[k])
                / gsd[k] for k, v in W.items()}
    centres = [(FLANK_MIN + WINDOW) / 2] + [w + WINDOW / 2 for w in range(WINDOW, FLANK_MAX, WINDOW)]
    upper = list(range(WINDOW, FLANK_MAX + 1, WINDOW))

    lower = edges[:-1]

    def flank_mean(l, m, rng_bp):
        f0, f1 = rng_bp
        v = W[(l, m)][:, [j for j, (lo_, u) in enumerate(zip(lower, upper)) if lo_ >= f0 and u <= f1], :].sum(1)
        return (np.where(v[:, 1] > 0, v[:, 0] / np.where(v[:, 1] > 0, v[:, 1], 1), np.nan) - gm[(l, m)]) / gsd[(l, m)]

    for l in LINES:
        for m in MARKS:
            for nm, rr in C_FLANKS.items():
                s[f"{m}_{l}_{nm}"] = flank_mean(l, m, rr)                                  # genome z
                s[f"{m}_{l}_{nm}_raw"] = flank_mean(l, m, rr) * gsd[(l, m)] + gm[(l, m)]   # raw log2 ratio

    peak_mb = {}
    # ---- peak coverage ----------------------------------------------------------------------------------------
    # PEAK_DENOM "mappable": % of the mappable flank bp (unique input >= MIN_INPUT_COV in that line) inside consensus
    # peaks (as Supp Fig 10b for the bodies; unmappable bp cannot carry a peak); "all": % of all flank bp
    # peak sets of unique reads (6_peaksets; mappable = unique input) and of all reads incl. multimappers
    # (6_peaksets_all, 08b / 09b_*_all.sh) -> columns peakcov_* / peakcov_all_*; mappable bp = UNIQUE input >=
    # MIN_INPUT_COV for both peak sets
    for rd, pfx in (("unique", "peakcov"), ("all", "peakcov_all")):
        inp_r = {l: pyBigWig.open(f"{bw_dir(l)}/{l}_input.unique.1x.bw") for l in LINES}   # unique input, both
        masks = {}
        for l in LINES:
            for i, r in enumerate(s.itertuples()):
                ch, jl, jr = coords(l, r)
                segs = []
                for a, b in ((jl - B_MAX, jl - FLANK_MIN), (jr + FLANK_MIN, jr + B_MAX)):
                    a, b = max(a, 0), min(b, clens[l].get(ch, 0))
                    if b > a:
                        mk = (np.nan_to_num(np.array(inp_r[l].values(ch, a, b), float)) >= MIN_INPUT_COV) \
                            if PEAK_DENOM == "mappable" else np.ones(b - a, bool)
                        segs.append((a, b, mk))
                masks[(l, i)] = (ch, segs)
        for l in LINES:
            for m in MARKS:
                pf = f"{peak_dir(l)}{'' if rd == 'unique' else '_all'}/{m}_{l}.consensus_min2.bed"
                if not os.path.exists(pf):
                    print(f"  WARNING: {pf} not found - peak coverage ({rd} reads) of {l} {m} left out")
                    s[f"{pfx}_{m}_{l}"] = np.nan
                    peak_mb[(pfx, l, m)] = np.nan
                    continue
                pk = pd.read_csv(pf, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
                by = {c: d.sort_values("start")[["start", "end"]].to_numpy() for c, d in pk.groupby("chrom")}
                peak_mb[(pfx, l, m)] = (pk.end - pk.start).sum() / 1e6
                cov = []
                for i in range(len(s)):
                    ch, segs = masks[(l, i)]
                    tot = cv = 0
                    P = by.get(ch)
                    for a, b, mk in segs:
                        tot += mk.sum()
                        if P is not None:
                            inpk = np.zeros(b - a, bool)
                            for pa, pb in P[(P[:, 1] > a) & (P[:, 0] < b)]:
                                inpk[max(pa, a) - a:min(pb, b) - a] = True
                            cv += (inpk & mk).sum()
                    cov.append(100 * cv / tot if tot >= MIN_MAPPABLE_BP else np.nan)
                s[f"{pfx}_{m}_{l}"] = cov
    s.to_csv(os.path.join(OUT, f"IPO323_flank_sites{SUF}.tsv"), sep="\t", index=False, float_format="%.4g")

    # ---- a: windows -------------------------------------------------------------------------------------------
    wr, br, cr = [], [], []
    for gt, (par, ev) in PAIRS.items():
        for m in MARKS:
            d = win_mean[(ev, m)] - win_mean[(par, m)]
            for g in [NEW] + SUBGROUPS + [OTHER, RANDOM]:   # NEW in +dim2 = the same sites, empty (no insertion)
                idx = (s.group == g).to_numpy()
                for w in range(nwin):
                    x = d[idx, w]
                    x = x[np.isfinite(x)]
                    wr.append({"genotype": gt, "mark": m, "group": g, "window": w, "distance": centres[w],
                               "region": "flank", "mean": x.mean() if len(x) else np.nan,
                               "se": x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else np.nan, "n": len(x)})
                x = (s.loc[idx, f"{m}_{ev}_body"] - s.loc[idx, f"{m}_{par}_body"]).dropna().to_numpy()
                if len(x):                                    # TE body (window -1)
                    wr.append({"genotype": gt, "mark": m, "group": g, "window": -1, "distance": np.nan,
                               "region": "body", "mean": x.mean(),
                               "se": x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else np.nan, "n": len(x)})
                # b: peak coverage parent vs evolved (paired) and change vs random TE junctions / matched TEs;
                # unique-read and all-read peak sets (column "reads")
                for rd, pfx in (("unique", "peakcov"), ("all", "peakcov_all")):
                    q = s.loc[idx, [f"{pfx}_{m}_{par}", f"{pfx}_{m}_{ev}"]].dropna().to_numpy()
                    ch = q[:, 1] - q[:, 0]
                    qr = s.loc[(s.group == RANDOM).to_numpy(), [f"{pfx}_{m}_{par}", f"{pfx}_{m}_{ev}"]].dropna()
                    chr_ = (qr.iloc[:, 1] - qr.iloc[:, 0]).to_numpy()
                    qo = s.loc[(s.group == OTHER).to_numpy(), [f"{pfx}_{m}_{par}", f"{pfx}_{m}_{ev}"]].dropna()
                    cho = (qo.iloc[:, 1] - qo.iloc[:, 0]).to_numpy()
                    pmo = stats.mannwhitneyu(ch, cho).pvalue if (g != OTHER and len(ch) and len(cho)) else np.nan
                    se = (lambda v: v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan)
                    pw = stats.wilcoxon(q[:, 1], q[:, 0]).pvalue if len(q) > 1 and np.any(ch != 0) else np.nan
                    pm = stats.mannwhitneyu(ch, chr_).pvalue if (g != RANDOM and len(ch) and len(chr_)) else np.nan
                    br.append({"genotype": gt, "mark": m, "group": g, "reads": rd, "n": len(q),
                               "parent_pct": q[:, 0].mean() if len(q) else np.nan, "parent_se": se(q[:, 0]),
                               "evolved_pct": q[:, 1].mean() if len(q) else np.nan, "evolved_se": se(q[:, 1]),
                               "change_pct_points": ch.mean() if len(ch) else np.nan, "change_se": se(ch),
                               "parent_peaks_Mb": peak_mb[(pfx, par, m)], "evolved_peaks_Mb": peak_mb[(pfx, ev, m)],
                               "P_paired_wilcoxon": pw, "P_change_vs_random_MWU": pm, "P_change_vs_matched_MWU": pmo})
            # c: ANCOVA after ~ before + group, (1) reference = random TE junctions (groups: old passengers, matched
            # other TEs, new insertions in WT if C_WITH_NEW); (2) reference = matched other TEs (old passengers)
            new_ = [NEW] if C_WITH_NEW else []                  # +dim2: the WT insertion sites, empty in +dim2
            for ref, groups in ((RANDOM, SUBGROUPS + [OTHER] + new_),       # Supp Fig 12
                                (OTHER, new_ + SUBGROUPS + [RANDOM])):      # Fig 3f: everything vs matched TE edges
                for nm in C_FLANKS:
                    q = s[s.group.isin(groups + [ref])][["group", f"{m}_{par}_{nm}", f"{m}_{ev}_{nm}"]].dropna()
                    q.columns = ["group", "before", "after"]
                    X = np.column_stack([np.ones(len(q)), q.before.to_numpy()] +
                                        [(q.group == g).to_numpy(float) for g in groups])
                    y = q.after.to_numpy()
                    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
                    res = y - X @ beta
                    dof = len(y) - X.shape[1]
                    cov = (res @ res / dof) * np.linalg.inv(X.T @ X)
                    se = np.sqrt(np.diag(cov))
                    tcrit = stats.t.ppf(0.975, dof)
                    for k, term in enumerate(["intercept", "before"] + groups):
                        cr.append({"genotype": gt, "mark": m, "flank": nm, "reference": ref, "term": term,
                                   "coef": beta[k], "se": se[k], "ci_lo": beta[k] - tcrit * se[k],
                                   "ci_hi": beta[k] + tcrit * se[k], "P": 2 * stats.t.sf(abs(beta[k] / se[k]), dof),
                                   "n": len(y), "n_group": int((q.group == term).sum()) if term in groups else np.nan})
    pd.DataFrame(wr).to_csv(os.path.join(OUT, f"IPO323_flank_windows{SUF}.tsv"), sep="\t", index=False,
                            float_format="%.5g")
    # genome-mean version of the windows (Fig 3d): log2(ChIP / input) minus the genome-wide mean log2 ratio of the
    # line / mark (removes between-library offsets; no division by the SD)
    win_raw = {k: np.where(v[..., 1] > 0, v[..., 0] / np.where(v[..., 1] > 0, v[..., 1], 1), np.nan) - gm[k]
               for k, v in W.items()}
    rr = []
    for gt, (par, ev) in PAIRS.items():
        for m in MARKS:
            d = win_raw[(ev, m)] - win_raw[(par, m)]
            for g in [NEW] + SUBGROUPS + [OTHER, RANDOM]:
                idx = (s.group == g).to_numpy()
                for w in range(nwin):
                    x = d[idx, w]
                    x = x[np.isfinite(x)]
                    rr.append({"genotype": gt, "mark": m, "group": g, "window": w, "distance": centres[w],
                               "region": "flank", "mean": x.mean() if len(x) else np.nan,
                               "se": x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else np.nan, "n": len(x)})
                x = (Braw[(ev, m)][idx] - gm[(ev, m)]) - (Braw[(par, m)][idx] - gm[(par, m)])
                x = x[np.isfinite(x)]
                if len(x):
                    rr.append({"genotype": gt, "mark": m, "group": g, "window": -1, "distance": np.nan,
                               "region": "body", "mean": x.mean(),
                               "se": x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else np.nan, "n": len(x)})
    pd.DataFrame(rr).to_csv(os.path.join(OUT, f"IPO323_flank_windows_gmean{SUF}.tsv"), sep="\t", index=False,
                            float_format="%.5g")
    b = pd.DataFrame(br)
    for gt, rd in [(g_, r_) for g_ in PAIRS for r_ in ("unique", "all")]:   # BH per genotype and read set
        for col in ("P_paired_wilcoxon", "P_change_vs_random_MWU", "P_change_vs_matched_MWU"):
            k = (b.genotype == gt) & (b.reads == rd) & b[col].notna()
            b.loc[k, col + "_BH"] = bh(b.loc[k, col].to_numpy())
    b.to_csv(os.path.join(OUT, f"IPO323_flank_peak_change{SUF}.tsv"), sep="\t", index=False, float_format="%.5g")
    # line 3: does the change differ between WT and +dim2? one model over both genotypes per mark / flank:
    # after ~ before + genotype + group + group x genotype (reference group = matched other TEs, reference genotype =
    # +dim2); the group x WT term = (WT effect - +dim2 effect) of that group, adjusted for the starting level
    ir = []
    groups = ([NEW] if C_WITH_NEW else []) + SUBGROUPS + [RANDOM]
    for m in MARKS:
        for nm in C_FLANKS:
            parts = []
            for gt, (par, ev) in PAIRS.items():
                q = s[s.group.isin(groups + [OTHER])][["group", f"{m}_{par}_{nm}", f"{m}_{ev}_{nm}"]].dropna()
                q.columns = ["group", "before", "after"]
                parts.append(q.assign(wt=float(gt == "WT")))
            q = pd.concat(parts, ignore_index=True)
            G = [(q.group == g).to_numpy(float) for g in groups]
            X = np.column_stack([np.ones(len(q)), q.before.to_numpy(), q.wt.to_numpy(), q.before.to_numpy() * q.wt.to_numpy()]
                                + G + [gg * q.wt.to_numpy() for gg in G])
            y = q.after.to_numpy()
            beta, *_ = np.linalg.lstsq(X, y, rcond=None)
            res = y - X @ beta
            dof = len(y) - X.shape[1]
            cov = (res @ res / dof) * np.linalg.inv(X.T @ X)
            se = np.sqrt(np.diag(cov))
            tcrit = stats.t.ppf(0.975, dof)
            for k, g in enumerate(groups):
                j = 4 + len(groups) + k
                ir.append({"mark": m, "flank": nm, "group": g, "reference": OTHER, "interaction_WT_minus_dim2": beta[j],
                           "se": se[j], "ci_lo": beta[j] - tcrit * se[j], "ci_hi": beta[j] + tcrit * se[j],
                           "P": 2 * stats.t.sf(abs(beta[j] / se[j]), dof), "n": len(y)})
    I = pd.DataFrame(ir)
    I["P_BH"] = bh(I.P.to_numpy())
    I.to_csv(os.path.join(OUT, f"IPO323_flank_interaction{SUF}.tsv"), sep="\t", index=False, float_format="%.5g")
    print(I[I.flank != "5kb"].round(4).to_string())
    c = add_flank_ancova_bh(pd.DataFrame(cr))
    c = c.sort_values("reference", key=lambda x: x != RANDOM, kind="stable")   # random-junction rows first (S12)
    c.to_csv(os.path.join(OUT, f"IPO323_flank_ancova{SUF}.tsv"), sep="\t", index=False, float_format="%.5g")
    print(c[~c.term.isin(["intercept", "before"])].round(4).to_string())

    # ---- TE body ANCOVA (copies only: old passenger subgroups vs matched other TEs) -------------------------------
    # per genotype and mark: body_after ~ body_before + group (reference = matched other TEs); and one model over both
    # genotypes for WT vs +dim2: after ~ before x genotype + group x genotype (reference +dim2) -> group x WT term
    def ols(X, y):
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        res = y - X @ beta
        dof = len(y) - X.shape[1]
        se_ = np.sqrt(np.diag((res @ res / dof) * np.linalg.inv(X.T @ X)))
        return beta, se_, dof

    ba, bi = [], []
    for m in MARKS:
        parts = []
        for gt, (par, ev) in PAIRS.items():
            q = s[s.group.isin(SUBGROUPS + [OTHER])][["group", f"{m}_{par}_body", f"{m}_{ev}_body"]].dropna()
            q.columns = ["group", "before", "after"]
            parts.append(q.assign(wt=float(gt == "WT")))
            X = np.column_stack([np.ones(len(q)), q.before] + [(q.group == g).to_numpy(float) for g in SUBGROUPS])
            beta, se_, dof = ols(X, q.after.to_numpy())
            tc = stats.t.ppf(0.975, dof)
            for k_, g in enumerate(SUBGROUPS):
                j = 2 + k_
                ba.append({"genotype": gt, "mark": m, "term": g, "reference": OTHER, "coef": beta[j], "se": se_[j],
                           "ci_lo": beta[j] - tc * se_[j], "ci_hi": beta[j] + tc * se_[j],
                           "P": 2 * stats.t.sf(abs(beta[j] / se_[j]), dof), "n": len(q),
                           "n_group": int((q.group == g).sum()), "slope_before": beta[1]})
        q = pd.concat(parts, ignore_index=True)
        G = [(q.group == g).to_numpy(float) for g in SUBGROUPS]
        X = np.column_stack([np.ones(len(q)), q.before, q.wt, q.before * q.wt] + G + [gg * q.wt.to_numpy() for gg in G])
        beta, se_, dof = ols(X, q.after.to_numpy())
        tc = stats.t.ppf(0.975, dof)
        for k_, g in enumerate(SUBGROUPS):
            j = 4 + len(SUBGROUPS) + k_
            bi.append({"mark": m, "group": g, "reference": OTHER, "interaction_WT_minus_dim2": beta[j], "se": se_[j],
                       "ci_lo": beta[j] - tc * se_[j], "ci_hi": beta[j] + tc * se_[j],
                       "P": 2 * stats.t.sf(abs(beta[j] / se_[j]), dof), "n": len(q)})
    if own:                                                    # new insertions: level in SC2 vs matched TEs (no
        par, ev = PAIRS["WT"]                                  # parental body, so no "before"; not an ANCOVA)
        for m in MARKS:
            q = s[s.group.isin([NEW, OTHER])][["group", f"{m}_{ev}_body"]].dropna()
            q.columns = ["group", "after"]
            if (q.group == NEW).sum() < 3:
                continue
            X = np.column_stack([np.ones(len(q)), (q.group == NEW).to_numpy(float)])
            beta, se_, dof = ols(X, q.after.to_numpy())
            tc = stats.t.ppf(0.975, dof)
            ba.append({"genotype": "WT", "mark": m, "term": NEW, "reference": OTHER, "model": "level_SC2",
                       "coef": beta[1], "se": se_[1], "ci_lo": beta[1] - tc * se_[1], "ci_hi": beta[1] + tc * se_[1],
                       "P": 2 * stats.t.sf(abs(beta[1] / se_[1]), dof), "n": len(q),
                       "n_group": int((q.group == NEW).sum()), "slope_before": np.nan,
                       "P_MWU": stats.mannwhitneyu(q.after[q.group == NEW], q.after[q.group == OTHER]).pvalue})
    BA, BI = pd.DataFrame(ba), pd.DataFrame(bi)
    BA["model"] = BA.get("model", pd.Series(index=BA.index, dtype=object)).fillna("ancova")
    BA["P_BH"] = bh(BA.P.to_numpy())
    BI["P_BH"] = bh(BI.P.to_numpy())
    BA.to_csv(os.path.join(OUT, f"IPO323_body_ancova{SUF}.tsv"), sep="\t", index=False, float_format="%.5g")
    BI.to_csv(os.path.join(OUT, f"IPO323_body_interaction{SUF}.tsv"), sep="\t", index=False, float_format="%.5g")
    print("body ANCOVA vs matched TEs:\n" + BA[["genotype", "mark", "term", "coef", "P_BH"]].round(3).to_string(index=False))
    print("body WT - +dim2 interaction:\n" + BI[["mark", "group", "interaction_WT_minus_dim2", "P_BH"]].round(3)
          .to_string(index=False))

    # ---- robustness (rank-based; per site) and slope homogeneity ------------------------------------------------
    # per site change (genome z) in each flank set; every group vs the matched other TEs:
    #   MWU on the change, Hodges-Lehmann shift, fraction of sites above the matched-TE 75th percentile, rank ANCOVA
    #   (Conover & Iman: ranks of before / after, then after_r ~ before_r + group); line 3 (WT vs +dim2): per site
    #   D = change_WT - change_+dim2 (same parent-assembly sites), MWU of D vs the matched TEs' D, HL shift.
    def hl(a, b):
        return float(np.median(np.subtract.outer(a, b))) if len(a) and len(b) else np.nan

    rb, sl = [], []
    groups = [NEW] + SUBGROUPS + [RANDOM]
    for m in MARKS:
        for nm in C_FLANKS:
            ch = {}
            for gt, (par, ev) in PAIRS.items():
                ch[gt] = (s[f"{m}_{ev}_{nm}"] - s[f"{m}_{par}_{nm}"]).to_numpy()
                for g in groups + [OTHER]:                          # slopes within each group
                    k = (s.group == g).to_numpy() & np.isfinite(s[f"{m}_{par}_{nm}"]) & np.isfinite(s[f"{m}_{ev}_{nm}"])
                    if k.sum() > 3:
                        r_ = stats.linregress(s.loc[k, f"{m}_{par}_{nm}"], s.loc[k, f"{m}_{ev}_{nm}"])
                        sl.append({"genotype": gt, "mark": m, "flank": nm, "group": g, "n": int(k.sum()),
                                   "slope": r_.slope, "slope_se": r_.stderr, "intercept": r_.intercept})
            ref = (s.group == OTHER).to_numpy()
            for g in groups:
                gi = (s.group == g).to_numpy()
                row = {"mark": m, "flank": nm, "group": g, "reference": OTHER}
                for gt, (par, ev) in PAIRS.items():
                    a, b = ch[gt][gi], ch[gt][ref]
                    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
                    row[f"n_{gt}"] = len(a)
                    row[f"median_{gt}"] = np.median(a) if len(a) else np.nan
                    row[f"median_ref_{gt}"] = np.median(b) if len(b) else np.nan
                    row[f"HL_{gt}"] = hl(a, b)
                    row[f"P_MWU_{gt}"] = stats.mannwhitneyu(a, b).pvalue if len(a) and len(b) else np.nan
                    q75 = np.quantile(b, 0.75) if len(b) else np.nan
                    row[f"frac_above_refQ75_{gt}"] = float((a > q75).mean()) if len(a) else np.nan
                    q = s.loc[gi | ref, [f"{m}_{par}_{nm}", f"{m}_{ev}_{nm}"]].copy()
                    q["g"] = gi[gi | ref].astype(float)
                    q = q.dropna()
                    if len(q) > 5 and q.g.sum() > 1:
                        X = np.column_stack([np.ones(len(q)), stats.rankdata(q.iloc[:, 0]), q.g])
                        y = stats.rankdata(q.iloc[:, 1])
                        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
                        res = y - X @ beta
                        dof = len(y) - 3
                        se_ = np.sqrt(np.diag((res @ res / dof) * np.linalg.inv(X.T @ X)))
                        row[f"rankANCOVA_coef_{gt}"] = beta[2] / len(q)        # in fraction of the rank range
                        row[f"P_rankANCOVA_{gt}"] = 2 * stats.t.sf(abs(beta[2] / se_[2]), dof)
                D = ch["WT"] - ch["+dim2"]
                a, b = D[gi], D[ref]
                a, b = a[np.isfinite(a)], b[np.isfinite(b)]
                row["median_D_WT_minus_dim2"] = np.median(a) if len(a) else np.nan
                row["HL_D"] = hl(a, b)
                row["P_MWU_D"] = stats.mannwhitneyu(a, b).pvalue if len(a) and len(b) else np.nan
                rb.append(row)
    R = pd.DataFrame(rb)
    # BH within ROBUST_BH_WITHIN, so the correction covers only the tests that are reported together. The
    # figure shows one mark (Fig 3e: H3K27me3), so correcting across all three would charge it for tests that
    # are never shown. Add "flank" here to narrow it further to the one flank that is plotted.
    for col in [c_ for c_ in R.columns if c_.startswith("P_")]:
        k = R[col].notna()
        R.loc[k, col + "_BH"] = R.loc[k].groupby(list(ROBUST_BH_WITHIN))[col].transform(
            lambda p: bh(p.to_numpy()))
    R.to_csv(os.path.join(OUT, f"IPO323_flank_robust{SUF}.tsv"), sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(sl).to_csv(os.path.join(OUT, f"IPO323_flank_slopes{SUF}.tsv"), sep="\t", index=False, float_format="%.4g")
    print(R[R.flank == "0.25-2.5kb"][["mark", "group", "median_WT", "HL_WT", "P_MWU_WT_BH", "median_+dim2",
                                      "HL_D", "P_MWU_D_BH"]].round(3).to_string())


SUF = ""


if __name__ == "__main__":
    main()
