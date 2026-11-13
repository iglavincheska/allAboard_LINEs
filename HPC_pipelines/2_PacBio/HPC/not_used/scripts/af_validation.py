#!/usr/bin/env python3
"""
af_validation.py - checks of the AF-based new SNPs of one strain (step 06b output), using only data we already have.

1. bins      per sample, per class group (per_line = private + within_replicate; multi_replicate) and AF bin:
             n, % C>T/G>A, % of C>T in CpA and CpG context, median depth / sample mean depth,
             median strand balance (min(ADF,ADR)/alt), % of calls within 1 kb of another call of the same sample.
             Real dim2-driven mutations: C>T share and context should NOT change with AF; artefacts pile up at low AF,
             at high depth ratio (duplications), with poor strand balance and in clusters.
2. negctrl   negative control: single colonies and parents are clonal haploids, so sites passing the POPULATION
             criteria at intermediate AF (min-af-pop <= AF < min-af-sc) are artefacts (or duplicated copies).
             Their number = false-positive level of the population calls at that depth; top 100-kb bins listed.
3. sc_pop    calibration, for each single colony + population of the same genotype and replicate: a colony picked
             from the population carries a population mutation of frequency f with probability ~f. For each AF bin of
             the population calls: mean AF vs fraction carried by the colony (colony alt >= share-min-alt and colony
             AF >= 0.5, colony depth >= min-dp). Real low-AF calls: carried ~ mean AF; errors: carried ~ 0.
             Reverse: colony per-line calls seen in the population (>= share-min-alt alt reads) and their median AF.
Outputs (--calls dir): af_validation_bins.tsv, af_validation_negctrl.tsv, af_validation_sc_pop.tsv (also printed).
"""
import argparse, collections, gzip, re, statistics

ap = argparse.ArgumentParser()
for x in ("--strain", "--samples", "--work", "--mpileup", "--ref", "--exclude", "--calls"):
    ap.add_argument(x, required=True)
ap.add_argument("--min-alt", type=int, default=4)
ap.add_argument("--min-af-pop", type=float, default=0.10)
ap.add_argument("--min-af-sc", type=float, default=0.80)
ap.add_argument("--min-dp", type=int, default=15)
ap.add_argument("--max-depth-x", type=float, default=2.5)
ap.add_argument("--share-min-alt", type=int, default=2)
a = ap.parse_args()


def stype(s):
    if re.search(r"(-PB|_parent)$", s) or s == "6_3D7+dim2_c13":
        return "parent"
    return "SC" if "_SC" in s else "pop"


def replicate(s):
    m = re.search(r"_(R\d+)(?:_|$)", s)
    return m.group(1) if m else s


rows = [l.rstrip("\n").split("\t") for l in open(a.samples) if l.strip() and not l.startswith("#")]
rows = [r for r in rows if r[1] == a.strain]
groups = collections.defaultdict(lambda: {"parent": None, "evolved": []})
for sid, st, gt, par, *_ in rows:
    if par == "True":
        groups[gt]["parent"] = sid
    else:
        groups[gt]["evolved"].append(sid)
parent_of = {e: g["parent"] for g in groups.values() for e in g["evolved"]}
group_of = {s: gt for gt, g in groups.items() for s in [g["parent"]] + g["evolved"]}
samples = [r[0] for r in rows]


def mean_depth(s):
    L = d = 0
    for l in open(f"{a.work}/02_align/{s}.coverage.tsv"):
        f = l.split("\t")
        if l.startswith("#") or f[0] == "mt":
            continue
        L += int(f[2]); d += float(f[6]) * int(f[2])
    return d / L


mdp = {s: mean_depth(s) for s in samples}
excl = collections.defaultdict(list)
for l in open(a.exclude):
    f = l.split()
    if len(f) >= 3:
        excl[f[0]].append((int(f[1]), int(f[2])))

# reference (for sequence context)
ref = {}; name = None; buf = []
for l in open(a.ref):
    if l.startswith(">"):
        if name:
            ref[name] = "".join(buf).upper()
        name, buf = l[1:].split()[0], []
    else:
        buf.append(l.strip())
if name:
    ref[name] = "".join(buf).upper()

# read counts (same parsing as snp_callers.py)
counts = {}
with gzip.open(a.mpileup, "rt") as fh:
    for l in fh:
        if l.startswith("##"):
            continue
        f = l.rstrip("\n").split("\t")
        if l.startswith("#"):
            vs = f[9:]
            continue
        c, pos, r0, alts = f[0], int(f[1]), f[3], f[4].split(",")
        if len(r0) != 1 or any(s < pos <= e for s, e in excl.get(c, [])):
            continue
        keys = f[8].split(":")
        per = [dict(zip(keys, x.split(":"))) for x in f[9:]]
        for i, alt in enumerate(alts, start=1):
            if alt == "<*>" or len(alt) != 1:
                continue
            d = {}
            for s, p in zip(vs, per):
                v = {t: [int(x) if x != "." else 0 for x in p.get(t, "0").split(",")] for t in ("AD", "ADF", "ADR")}
                g = lambda t, j: v[t][j] if j < len(v[t]) else 0
                d[s] = (g("AD", 0), g("AD", i), g("ADF", i), g("ADR", i))
            counts[(c, pos, r0, alt)] = d


def af(s, k):
    r, al = counts[k][s][:2]
    return al / max(r + al, 1)


def depth_ok(s, k):
    dp = sum(counts[k][s][:2])
    return a.min_dp <= dp <= a.max_depth_x * mdp[s]


def is_ct(k):
    return (k[2], k[3]) in (("C", "T"), ("G", "A"))


def context(k):   # 'CpA', 'CpG' or 'other' for C>T/G>A (strand of the C)
    c, pos, r0, alt = k
    s = ref.get(c, "")
    if not is_ct(k) or pos < 2 or pos >= len(s):
        return None
    nxt = s[pos] if r0 == "C" else {"A": "T", "C": "G", "G": "C", "T": "A"}.get(s[pos - 2], "N")
    return {"A": "CpA", "G": "CpG"}.get(nxt, "other")


def med(v):
    return round(statistics.median(v), 3) if v else "NA"


def pct(n, d):
    return round(100 * n / d, 1) if d else "NA"


def clustered(keys):
    by = collections.defaultdict(list)
    for k in keys:
        by[k[0]].append(k[1])
    out = set()
    for c, v in by.items():
        v.sort()
        for i, p in enumerate(v):
            if (i > 0 and p - v[i - 1] <= 1000) or (i + 1 < len(v) and v[i + 1] - p <= 1000):
                out.add((c, p))
    return out


def describe(s, keys):
    keys = [k for k in keys if k in counts]
    ct = [k for k in keys if is_ct(k)]
    ctx = collections.Counter(context(k) for k in ct)
    cl = clustered(keys)
    return {"n": len(keys), "pct_CT_GA": pct(len(ct), len(keys)), "pct_CpA_of_CT": pct(ctx["CpA"], len(ct)),
            "pct_CpG_of_CT": pct(ctx["CpG"], len(ct)),
            "median_depth_ratio": med([sum(counts[k][s][:2]) / mdp[s] for k in keys]),
            "median_strand_balance": med([min(counts[k][s][2:]) / max(counts[k][s][1], 1) for k in keys]),
            "pct_clustered_1kb": pct(sum((k[0], k[1]) in cl for k in keys), len(keys))}


# final calls of step 06b
final = {}
for s in samples:
    if stype(s) == "parent":
        continue
    d = {}
    for l in open(f"{a.calls}/{s}.final.bed"):
        if l.startswith("#") or not l.strip():
            continue
        f = l.rstrip("\n").split("\t")
        d[(f[0], int(f[2]), f[3], f[4])] = f[5]
    final[s] = d

BINS = [(a.min_af_pop, 0.2), (0.2, 0.3), (0.3, 0.5), (0.5, a.min_af_sc), (a.min_af_sc, 1.01)]
blab = lambda lo, hi: f"{lo:.2f}-{min(hi, 1):.2f}"


def write(name, table):
    cols = []
    for r in table:
        cols += [k for k in r if k not in cols]
    txt = "\t".join(cols) + "\n" + "".join("\t".join(str(r.get(k, "")) for k in cols) + "\n" for r in table)
    open(f"{a.calls}/{name}", "w").write(txt)
    print(f"== {name}\n{txt}")


# 1. bins
t1 = []
for s, d in final.items():
    for grp, cls in (("per_line", ("private", "within_replicate")), ("multi_replicate", ("multi_replicate",))):
        ks = [k for k, c in d.items() if c in cls and k in counts]
        bins = BINS if stype(s) == "pop" else [(0, 1.01)]
        for lo, hi in bins:
            sub = [k for k in ks if lo <= af(s, k) < hi]
            if sub:
                t1.append({"sample": s, "type": stype(s), "class": grp, "AF_bin": blab(lo, hi), **describe(s, sub)})
write("af_validation_bins.tsv", t1)

# 2. negative control: clonal samples, population criteria, intermediate AF
t2 = []
for s in samples:
    if stype(s) == "pop":
        continue
    p = parent_of.get(s)
    hits = []
    for k, d in counts.items():
        r, al, f_, r_ = d[s]
        if al < a.min_alt or f_ < 1 or r_ < 1 or not depth_ok(s, k):
            continue
        if not (a.min_af_pop <= af(s, k) < a.min_af_sc):
            continue
        if p and not (depth_ok(p, k) and d[p][1] == 0):
            continue
        hits.append(k)
    bins = collections.Counter((k[0], k[1] // 100000 * 100) for k in hits)
    top = ";".join(f"{c}:{b}kb={n}" for (c, b), n in bins.most_common(5))
    t2.append({"sample": s, "type": stype(s), "vs_parent": p or "none (own assembly)",
               "mean_depth": round(mdp[s], 1), **describe(s, hits), "top_100kb_bins": top or "-"})
write("af_validation_negctrl.tsv", t2)

# 3. single colony vs population of the same genotype and replicate
t3 = []
for sc in [s for s in final if stype(s) == "SC"]:
    for pop in [s for s in final if stype(s) == "pop" and group_of[s] == group_of[sc]
                and replicate(s) == replicate(sc)]:
        for grp, cls in (("per_line", ("private", "within_replicate")), ("multi_replicate", ("multi_replicate",))):
            ks = [k for k, c in final[pop].items() if c in cls and k in counts]
            for lo, hi in BINS:
                sub = [k for k in ks if lo <= af(pop, k) < hi and sum(counts[k][sc][:2]) >= a.min_dp]
                if not sub:
                    continue
                car = [k for k in sub if counts[k][sc][1] >= a.share_min_alt and af(sc, k) >= 0.5]
                t3.append({"colony": sc, "population": pop, "direction": "pop_calls_in_colony", "class": grp,
                           "AF_bin": blab(lo, hi), "n": len(sub), "mean_pop_AF": round(statistics.mean(af(pop, k) for k in sub), 3),
                           "pct_carried": pct(len(car), len(sub))})
        ks = [k for k, c in final[sc].items() if c in ("private", "within_replicate") and k in counts]
        seen = [k for k in ks if counts[k][pop][1] >= a.share_min_alt]
        t3.append({"colony": sc, "population": pop, "direction": "colony_calls_in_pop", "class": "per_line",
                   "AF_bin": "all", "n": len(ks), "median_pop_AF_if_seen": med([af(pop, k) for k in seen]),
                   "pct_carried": pct(len(seen), len(ks))})
write("af_validation_sc_pop.tsv", t3)
