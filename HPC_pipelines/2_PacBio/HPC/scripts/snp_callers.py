#!/usr/bin/env python3
"""
snp_callers.py - new SNPs of the evolved lines of one strain from three callers, and their agreement.

Each evolved sample is compared with the parent of the same genotype (WT lines vs WT ancestor, dim2 lines vs dim2
parent). Parent "absent" is always judged from read counts (bcftools mpileup, step 06b): depth >= --min-dp (and
<= --max-depth-x x its mean depth) and <= --parent-max-alt alt reads.

  AF      allele frequency from read counts (all evolved samples): alt reads >= --min-alt, on both strands,
          depth >= --min-dp and <= --max-depth-x x the sample's mean nuclear depth,
          AF = alt / (ref + alt) >= --min-af-pop (T27 populations) or --min-af-sc (single colonies)
  clair3  Clair3 haploid PASS SNPs (single colonies only), parent absent as above; calls at sites without read-count
          data (< --min-alt alt reads in every sample) are counted as not testable
  gatk    step-06 GATK novel SNPs (<sample>.novel_snps.bed), read as they are
  clairs  (validation, optional: --clairs-dir) ClairS somatic SNVs of each evolved sample vs its parent (step 06e),
          FILTER PASS, outside the exclusion BED; compared with the AF calls at the same AF threshold (populations
          --min-af-pop, single colonies --min-af-sc). Not used for the final calls.

Single colonies: consensus = called by >= 2 of the three callers (<sample>.consensus.bed).
Populations: the AF calls are the result (GATK ploidy-1 calls only detect majority alleles).
Clair3 calls must also pass the depth window of the AF calls and have AF >= --clair3-min-af in the read counts
(removes e.g. differences between duplicated copies, which appear at ~50 %).

Sharing (final calls = SC consensus, population AF calls; per genotype group): a site counts as present in another
evolved sample of the group if that sample has >= --share-min-alt alt reads (lenient, so low-frequency carriers count):
  private          only in this sample
  within_replicate also in other samples of the SAME replicate only (single colony + its own population)
  multi_replicate  in >= 2 replicates -> arose before the lines split (or recurrent); excluded from per-line counts
per_line = private + within_replicate. Each call is also flagged C>T/G>A and in_TE (--te-bed, optional).
Parents: SNPs against their own strain's WT-ancestor assembly = false positives for the WT ancestor (Clair3 PASS,
GATK parent_snps, AF >= --min-af-sc); for the dim2 parent they are differences between the two ancestors.

Outputs (--out): <sample>.AF.bed, <sample>.clair3.bed, <sample>.consensus.bed (SC), <sample>.final.bed (with class,
         replicates, C>T, in_TE), caller_comparison.tsv, novel_snp_classes.tsv
"""
import argparse, collections, gzip, os, re

ap = argparse.ArgumentParser()
for a in ("--strain", "--samples", "--work", "--mpileup", "--exclude", "--out"):
    ap.add_argument(a, required=True)
ap.add_argument("--min-alt", type=int, default=4)
ap.add_argument("--min-af-pop", type=float, default=0.10)
ap.add_argument("--min-af-sc", type=float, default=0.80)
ap.add_argument("--min-dp", type=int, default=15)
ap.add_argument("--parent-max-alt", type=int, default=0)
ap.add_argument("--max-depth-x", type=float, default=2.5)
ap.add_argument("--clair3-min-af", type=float, default=0.7)
ap.add_argument("--share-min-alt", type=int, default=2)
ap.add_argument("--te-bed", default="")
ap.add_argument("--clairs-dir", default="", help="step-06e output: <dir>/<sample>/output.vcf.gz (optional)")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)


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
samples = [r[0] for r in rows]


def mean_depth(s):
    p = f"{a.work}/02_align/{s}.coverage.tsv"
    L = d = 0
    for l in open(p):
        if l.startswith("#"):
            continue
        f = l.split("\t")
        if f[0] == "mt":
            continue
        L += int(f[2]); d += float(f[6]) * int(f[2])
    return d / L


maxdp = {s: a.max_depth_x * mean_depth(s) for s in samples}
excl = collections.defaultdict(list)
for l in open(a.exclude):
    f = l.split()
    if len(f) >= 3:
        excl[f[0]].append((int(f[1]), int(f[2])))


def excluded(c, pos):   # pos 1-based
    return any(s < pos <= e for s, e in excl.get(c, []))


# ---- read counts per site and alt allele -------------------------------------------------------------------
counts = {}   # (chrom, pos, ref, alt) -> {sample: (ref_reads, alt_reads, alt_fwd, alt_rev)}
with gzip.open(a.mpileup, "rt") as fh:
    for l in fh:
        if l.startswith("##"):
            continue
        f = l.rstrip("\n").split("\t")
        if l.startswith("#"):
            vcf_samples = f[9:]
            missing = [s for s in samples if s not in vcf_samples]
            if missing:
                raise SystemExit(f"ERROR: samples not in mpileup VCF (read group SM): {missing}")
            continue
        c, pos, ref, alts = f[0], int(f[1]), f[3], f[4].split(",")
        if len(ref) != 1 or excluded(c, pos):
            continue
        keys = f[8].split(":")
        per = [dict(zip(keys, x.split(":"))) for x in f[9:]]
        for i, alt in enumerate(alts, start=1):
            if alt == "<*>" or len(alt) != 1:
                continue
            d = {}
            for s, p in zip(vcf_samples, per):
                ad = [int(x) if x != "." else 0 for x in p.get("AD", "0").split(",")]
                adf = [int(x) if x != "." else 0 for x in p.get("ADF", "0").split(",")]
                adr = [int(x) if x != "." else 0 for x in p.get("ADR", "0").split(",")]
                g = lambda v, j: v[j] if j < len(v) else 0
                d[s] = (g(ad, 0), g(ad, i), g(adf, i), g(adr, i))
            counts[(c, pos, ref, alt)] = d


def depth_ok(s, ref_n, alt_n):
    dp = ref_n + alt_n
    return a.min_dp <= dp <= maxdp[s]


def parent_absent(p, key):
    if key not in counts:
        return None                     # not testable
    r, al, _, _ = counts[key][p]
    return depth_ok(p, r, al) and (a.parent_max_alt < 0 or al <= a.parent_max_alt)   # < 0: no limit


# ---- AF calls ------------------------------------------------------------------------------------------------
af_calls = collections.defaultdict(dict)    # sample -> key -> (alt, dp, af)
for key, d in counts.items():
    for e, p in parent_of.items():
        r, al, af_, ar_ = d[e]
        if al < a.min_alt or af_ < 1 or ar_ < 1 or not depth_ok(e, r, al):
            continue
        af = al / (r + al)
        if af < (a.min_af_sc if stype(e) == "SC" else a.min_af_pop):
            continue
        if parent_absent(p, key):
            af_calls[e][key] = (al, r + al, af)

# ---- Clair3 calls (single colonies + parents) ------------------------------------------------------------------
def clair3(s):
    out = {}
    p = f"{a.work}/04_SNPs/clair3/{s}/merge_output.vcf.gz"
    if not os.path.exists(p):
        return None
    with gzip.open(p, "rt") as fh:
        for l in fh:
            if l.startswith("#"):
                continue
            f = l.rstrip("\n").split("\t")
            if f[6] != "PASS" or len(f[3]) != 1:
                continue
            gt = f[9].split(":")[0]
            for i, alt in enumerate(f[4].split(","), start=1):
                if len(alt) == 1 and str(i) in re.split(r"[/|]", gt) and not excluded(f[0], int(f[1])):
                    out[(f[0], int(f[1]), f[3], alt)] = float(f[5]) if f[5] != "." else None
    return out


cl_calls, cl_untestable, cl_raw = {}, {}, {}
for s in samples:
    if stype(s) == "pop":
        continue
    c3 = clair3(s)
    if c3 is None:
        continue
    cl_raw[s] = c3
    if stype(s) == "SC":
        p = parent_of[s]
        keep, nt = {}, 0
        for key, q in c3.items():
            pa = parent_absent(p, key)
            if pa is None:
                nt += 1
                continue
            r_, al_, _, _ = counts[key][s]
            if not pa or not depth_ok(s, r_, al_) or al_ / max(r_ + al_, 1) < a.clair3_min_af:
                continue
            keep[key] = q
        cl_calls[s], cl_untestable[s] = keep, nt

# ---- GATK (step 06) ------------------------------------------------------------------------------------------------
def gatk(s):
    p = f"{a.work}/04_SNPs/novel/{a.strain}/{s}.novel_snps.bed"
    if not os.path.exists(p):
        return None
    return {(f[0], int(f[2]), f[3], f[4]) for f in (l.rstrip("\n").split("\t") for l in open(p))
            if f and not f[0].startswith("#")}


def clairs(s):     # ClairS PASS SNVs of sample s -> {key: tumour AF}; None if not run
    p = f"{a.clairs_dir}/{s}/output.vcf.gz"
    if not a.clairs_dir or not os.path.exists(p):
        return None
    out = {}
    with gzip.open(p, "rt") as fh:
        for l in fh:
            if l.startswith("#"):
                continue
            f = l.rstrip("\n").split("\t")
            if f[6] != "PASS" or len(f[3]) != 1 or excluded(f[0], int(f[1])):
                continue
            d = dict(zip(f[8].split(":"), f[9].split(":")))
            try:
                af_ = float(d["AF"])
            except (KeyError, ValueError):
                ad = [int(x) for x in d.get("AD", "0,0").split(",") if x.isdigit()]
                af_ = ad[1] / max(sum(ad), 1) if len(ad) > 1 else 0.0
            for alt in f[4].split(","):
                if len(alt) == 1:
                    out[(f[0], int(f[1]), f[3], alt)] = af_
    return out


def write_bed(path, keys, extra=None):
    with open(path, "w") as fh:
        fh.write("#chrom\tstart\tend\tref\talt" + ("\t" + "\t".join(extra[0]) if extra else "") + "\n")
        for k in sorted(keys):
            c, pos, ref, alt = k
            ex = ("\t" + "\t".join(map(str, extra[1](k)))) if extra else ""
            fh.write(f"{c}\t{pos - 1}\t{pos}\t{ref}\t{alt}{ex}\n")


# ---- TE overlap ----------------------------------------------------------------------------------------------------
te = collections.defaultdict(list)
if a.te_bed and os.path.exists(a.te_bed):
    for l in open(a.te_bed):
        f = l.split("\t")
        if len(f) >= 3 and not l.startswith("#"):
            te[f[0]].append((int(f[1]), int(f[2])))
    for c in te:
        te[c].sort()
    if not any(c in te for c in {k[0] for k in counts}):
        print(f"WARNING: no chromosome of {a.te_bed} matches the reference - in_TE not available")
        te = collections.defaultdict(list)
import bisect
te_starts = {c: [x[0] for x in v] for c, v in te.items()}
def in_te(c, pos):
    if c not in te:
        return None if not te else False
    i = bisect.bisect_right(te_starts[c], pos - 1) - 1
    return any(te[c][j][0] < pos <= te[c][j][1] for j in range(max(0, i - 50), i + 1))
def ct(k):
    return (k[2], k[3]) in (("C", "T"), ("G", "A"))

# ---- final calls + sharing classes --------------------------------------------------------------------------------
final = {}
for s in samples:
    if stype(s) == "pop":
        final[s] = set(af_calls[s])
    elif stype(s) == "SC":
        G_ = gatk(s) or set()
        v_ = collections.Counter(list(af_calls[s]) + list(cl_calls.get(s, {})) + list(G_))
        final[s] = {k for k, v in v_.items() if v >= 2}
cls_of = {}
for g in groups.values():
    ev = g["evolved"]
    for s in ev:
        for k in final.get(s, ()):
            carriers = [x for x in ev if k in final.get(x, ()) or (k in counts and counts[k][x][1] >= a.share_min_alt)]
            reps = sorted({replicate(x) for x in carriers})
            c_ = "private" if len(carriers) == 1 else ("within_replicate" if len(reps) == 1 else "multi_replicate")
            cls_of[(s, k)] = (c_, carriers, reps)
cls_rows = []
for s in samples:
    if s not in final:
        continue
    with open(f"{a.out}/{s}.final.bed", "w") as fh:
        fh.write("#chrom\tstart\tend\tref\talt\tclass\treplicates\tn_samples\tCT_GA\tin_TE\tAF\n")
        for k in sorted(final[s]):
            c_, car, reps = cls_of[(s, k)]
            af_ = round(counts[k][s][1] / max(sum(counts[k][s][:2]), 1), 3) if k in counts else "NA"
            fh.write(f"{k[0]}\t{k[1] - 1}\t{k[1]}\t{k[2]}\t{k[3]}\t{c_}\t{','.join(reps)}\t{len(car)}\t{int(ct(k))}\t"
                     f"{'NA' if in_te(k[0], k[1]) is None else int(in_te(k[0], k[1]))}\t{af_}\n")
    by = collections.defaultdict(list)
    for k in final[s]:
        by[cls_of[(s, k)][0]].append(k)
    per_line = by["private"] + by["within_replicate"]
    pct = lambda L: round(100 * sum(ct(k) for k in L) / len(L), 1) if L else "NA"
    te_n = [in_te(k[0], k[1]) for k in per_line]
    cls_rows.append({"sample": s, "type": stype(s), "replicate": replicate(s), "final": len(final[s]),
                     "private": len(by["private"]), "within_replicate": len(by["within_replicate"]),
                     "multi_replicate": len(by["multi_replicate"]), "per_line": len(per_line),
                     "pct_CT_GA_per_line": pct(per_line), "pct_CT_GA_multi_replicate": pct(by["multi_replicate"]),
                     "per_line_in_TE": "NA" if any(x is None for x in te_n) else sum(bool(x) for x in te_n),
                     "per_line_outside_TE": "NA" if any(x is None for x in te_n) else sum(not x for x in te_n)})
with open(f"{a.out}/novel_snp_classes.tsv", "w") as fh:
    if cls_rows:
        fh.write("\t".join(cls_rows[0]) + "\n")
        fh.writelines("\t".join(str(v) for v in r.values()) + "\n" for r in cls_rows)
print(open(f"{a.out}/novel_snp_classes.tsv").read())

table = []
for s in samples:
    t = stype(s)
    row = {"sample": s, "type": t, "parent": parent_of.get(s, "self"), "mean_depth": round(maxdp[s] / a.max_depth_x, 1)}
    if t == "parent":
        g = None
        pp = f"{a.work}/04_SNPs/novel/{a.strain}/{s}.parent_snps.bed"
        if os.path.exists(pp):
            g = sum(1 for l in open(pp) if l.strip() and not l.startswith("#"))
        fixed = sum(1 for k, d in counts.items()
                    if d[s][1] >= a.min_alt and depth_ok(s, d[s][0], d[s][1]) and d[s][1] / sum(d[s][:2]) >= a.min_af_sc)
        row.update({"parent_SNPs_vs_own_assembly_clair3": len(cl_raw.get(s, {})) if s in cl_raw else "NA",
                    "parent_SNPs_vs_own_assembly_gatk": g if g is not None else "NA",
                    "parent_SNPs_vs_own_assembly_AF": fixed})
        table.append(row)
        continue
    A = set(af_calls[s])
    CS = clairs(s)
    if CS is not None:
        thr = a.min_af_sc if t == "SC" else a.min_af_pop
        write_bed(f"{a.out}/{s}.clairs.bed", set(CS), (["clairs_AF"], lambda k: (round(CS[k], 3),)))
        Cs = {k for k, v in CS.items() if v >= thr}
        row.update({"clairs": len(Cs), "AF&clairs": len(A & Cs),
                    "pct_AF_confirmed_by_clairs": round(100 * len(A & set(CS)) / len(A), 1) if A else "NA",
                    "clairs_not_in_AF": len(Cs - A)})
    write_bed(f"{a.out}/{s}.AF.bed", A, (["alt_reads", "depth", "AF"],
                                        lambda k: (af_calls[s][k][0], af_calls[s][k][1], round(af_calls[s][k][2], 3))))
    G = gatk(s)
    row.update({"AF": len(A), "gatk": len(G) if G is not None else "NA"})
    if t == "SC":
        C = set(cl_calls.get(s, {}))
        write_bed(f"{a.out}/{s}.clair3.bed", C)
        Gs = G or set()
        votes = collections.Counter(list(A) + list(C) + list(Gs))
        cons = {k for k, v in votes.items() if v >= 2}
        write_bed(f"{a.out}/{s}.consensus.bed", cons)
        row.update({"clair3": len(C) if s in cl_calls else "NA", "clair3_not_testable": cl_untestable.get(s, "NA"),
                    "AF&clair3": len(A & C), "AF&gatk": len(A & Gs), "clair3&gatk": len(C & Gs),
                    "all3": len(A & C & Gs), "consensus_ge2": len(cons)})
    else:
        Gs = G or set()
        row.update({"AF&gatk": len(A & Gs), "gatk_not_in_AF": len(Gs - A),
                    "AF_freq_median": round(sorted(v[2] for v in af_calls[s].values())[len(A) // 2], 3) if A else "NA"})
    table.append(row)

cols = []
for r in table:
    cols += [k for k in r if k not in cols]
with open(f"{a.out}/caller_comparison.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in table:
        fh.write("\t".join(str(r.get(k, "")) for k in cols) + "\n")
print(open(f"{a.out}/caller_comparison.tsv").read())
