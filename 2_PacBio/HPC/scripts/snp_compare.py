#!/usr/bin/env python3
"""
snp_compare.py - new SNPs of the evolved lines of one strain from three approaches, side by side.

GATK decides where a variant is; read counts decide its frequency and whether it is new:
  counts   read counts only (bcftools mpileup, step 06b): the criteria below at every counted site
  hc_pool  HaplotypeCaller ploidy-N joint calls (step 06g, PASS): the evolved sample carries the alt allele (>= 1 of N
           copies) AND the read-count criteria below hold
  mutect2  Mutect2 evolved vs parent (step 05d, FilterMutectCalls PASS SNVs) AND the read-count criteria below hold
Read-count criteria (as in snp_callers.py): evolved sample >= --min-alt alt reads with >= 1 on each strand, depth
--min-dp to --max-depth-x x its mean nuclear depth, AF >= --min-af-pop (populations) / --min-af-sc (single colonies);
parent of the same genotype: depth --min-dp to --max-depth-x x its mean, <= --parent-max-alt alt reads.
Raw GATK calls that fail the read-count criteria are counted by reason (first failing criterion).

Sharing classes (per site, method-independent): a site is present in another evolved sample of the genotype if that
sample has it in any call set or has >= --share-min-alt alt reads; private / within_replicate (same replicate only) /
multi_replicate (>= 2 replicates; founder). per_line = private + within_replicate.

Outputs (--out):
  <sample>.calls.tsv   union of the three sets: flags per method, alt reads, depth, AF (read counts), class, C>T/G>A
  <sample>.union.bed   the same sites as BED (input of the read-level check, step 06f)
  final_snps.tsv       FINAL SNP SET of the strain: Mutect2 PASS + read-count criteria, one row per sample and SNP:
                       strain, sample, genotype, dim2_status, type, replicate, chrom, pos, ref, alt, AF, alt_reads, depth,
                       sharing (shared / line_specific), class, replicates, n_samples, CT_GA, parent_alt_reads, parent_depth
  method_comparison.tsv  per sample: raw and final counts per method, overlaps, per-line / founder counts per method,
                         % C>T/G>A per method, raw GATK calls failing the read counts by reason
"""
import argparse, collections, gzip, os, re

ap = argparse.ArgumentParser()
for x in ("--strain", "--samples", "--work", "--mpileup", "--exclude", "--out"):
    ap.add_argument(x, required=True)
ap.add_argument("--pool-vcf", default=""); ap.add_argument("--mutect2-dir", default="")
ap.add_argument("--min-alt", type=int, default=4); ap.add_argument("--min-af-pop", type=float, default=0.10)
ap.add_argument("--min-af-sc", type=float, default=0.80); ap.add_argument("--min-dp", type=int, default=15)
ap.add_argument("--parent-max-alt", type=int, default=0, help="parent: at most this many alt reads; < 0 = no limit"); ap.add_argument("--max-depth-x", type=float, default=2.5)
ap.add_argument("--share-min-alt", type=int, default=2)
ap.add_argument("--both-strands", type=int, default=1, help="1: >= 1 alt read on each strand required; 0: not required")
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
group_of = {e: gt for gt, g in groups.items() for e in g["evolved"]}
samples = [r[0] for r in rows]
evolved = [s for s in samples if s in parent_of]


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
excluded = lambda c, p: any(s < p <= e for s, e in excl.get(c, []))

# ---- read counts -------------------------------------------------------------------------------------------------
counts = {}
with gzip.open(a.mpileup, "rt") as fh:
    for l in fh:
        if l.startswith("##"):
            continue
        f = l.rstrip("\n").split("\t")
        if l.startswith("#"):
            vs = f[9:]
            miss = [s for s in samples if s not in vs]
            if miss:
                raise SystemExit(f"ERROR: samples not in mpileup VCF: {miss}")
            continue
        c, pos, r0, alts = f[0], int(f[1]), f[3], f[4].split(",")
        if len(r0) != 1 or excluded(c, pos):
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


def why_not(e, k):
    """first read-count criterion the call fails, or None if it passes"""
    if k not in counts:
        return "not_counted"            # < min-alt alt reads in every sample (site absent from the mpileup)
    p = parent_of[e]
    r, al, af_, ar_ = counts[k][e]
    dp = r + al
    if not (a.min_dp <= dp <= a.max_depth_x * mdp[e]):
        return "depth"
    if al < a.min_alt:
        return "few_alt_reads"
    if a.both_strands and (af_ < 1 or ar_ < 1):
        return "one_strand"
    if al / dp < (a.min_af_sc if stype(e) == "SC" else a.min_af_pop):
        return "low_AF"
    pr, pal = counts[k][p][:2]
    if not (a.min_dp <= pr + pal <= a.max_depth_x * mdp[p]):
        return "parent_depth"
    if a.parent_max_alt >= 0 and pal > a.parent_max_alt:
        return "parent_has_alt"
    return None


# ---- call sets -----------------------------------------------------------------------------------------------------
C = {e: {k for k in counts if why_not(e, k) is None} for e in evolved}

H_raw = {e: set() for e in evolved}
if a.pool_vcf and os.path.exists(a.pool_vcf):
    with gzip.open(a.pool_vcf, "rt") as fh:
        for l in fh:
            if l.startswith("##"):
                continue
            f = l.rstrip("\n").split("\t")
            if l.startswith("#"):
                col = {s: i for i, s in enumerate(f)}; continue
            if f[6] != "PASS" or len(f[3]) != 1 or excluded(f[0], int(f[1])):
                continue
            fk = f[8].split(":")
            for e in evolved:
                gt = dict(zip(fk, f[col[e]].split(":"))).get("GT", ".")
                al = set(re.split(r"[/|]", gt)) - {"0", "."}
                for i, alt in enumerate(f[4].split(","), start=1):
                    if str(i) in al and len(alt) == 1:
                        H_raw[e].add((f[0], int(f[1]), f[3], alt))
else:
    H_raw = None
    print("note: no HaplotypeCaller pool VCF - hc_pool columns empty")


def read_m2(e):
    p = f"{a.mutect2_dir}/{e}.PASS.snvs.vcf.gz"
    if not a.mutect2_dir or not os.path.exists(p):
        return None
    out = set()
    with gzip.open(p, "rt") as fh:
        for l in fh:
            if l.startswith("#"):
                continue
            f = l.split("\t")
            if len(f[3]) == 1 and not excluded(f[0], int(f[1])):
                out |= {(f[0], int(f[1]), f[3], x) for x in f[4].split(",") if len(x) == 1}
    return out


M_raw = {e: read_m2(e) for e in evolved}
H = {e: ({k for k in H_raw[e] if why_not(e, k) is None} if H_raw is not None else set()) for e in evolved}
M = {e: ({k for k in M_raw[e] if why_not(e, k) is None} if M_raw[e] is not None else set()) for e in evolved}

# ---- sharing classes (per genotype group) -------------------------------------------------------------------------
U = {e: C[e] | H[e] | M[e] for e in evolved}
cls = {}
for g in groups.values():
    ev = g["evolved"]
    for e in ev:
        for k in U[e]:
            car = [x for x in ev if k in U[x] or (k in counts and counts[k][x][1] >= a.share_min_alt)]
            reps = sorted({replicate(x) for x in car})
            cls[(e, k)] = ("private" if len(car) == 1 else "within_replicate" if len(reps) == 1 else "multi_replicate",
                           reps, len(car))
ct = lambda k: (k[2], k[3]) in (("C", "T"), ("G", "A"))

# ---- outputs -----------------------------------------------------------------------------------------------------
DIM2 = {("IPO323", "WT"): "-dim2", ("3D7", "WT"): "-dim2", ("IR0126B", "WT"): "+dim2", ("IR0148B", "WT"): "+dim2"}
dim2_status = lambda g: DIM2.get((a.strain, g), {"+dim2": "-dim2", "-dim2": "+dim2"}[DIM2[(a.strain, "WT")]] if g != "WT" else "NA")
with open(f"{a.out}/final_snps.tsv", "w") as fh:
    fh.write("strain\tsample\tgenotype\tdim2_status\ttype\treplicate\tchrom\tpos\tref\talt\tAF\talt_reads\tdepth\t"
             "sharing\tclass\treplicates\tn_samples\tCT_GA\tparent_alt_reads\tparent_depth\n")
    for e in evolved:
        g = group_of[e]
        for k in sorted(M[e]):
            r, al = counts[k][e][:2]
            pr_, pal_ = counts[k][parent_of[e]][:2]
            c_, reps, n_ = cls[(e, k)]
            fh.write(f"{a.strain}\t{e}\t{g}\t{dim2_status(g)}\t{stype(e)}\t{replicate(e)}\t{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t"
                     f"{round(al / (r + al), 3)}\t{al}\t{r + al}\t{'shared' if c_ == 'multi_replicate' else 'line_specific'}\t"
                     f"{c_}\t{','.join(reps)}\t{n_}\t{int(ct(k))}\t{pal_}\t{pr_ + pal_}\n")

table = []
for e in evolved:
    with open(f"{a.out}/{e}.calls.tsv", "w") as fh, open(f"{a.out}/{e}.union.bed", "w") as bed:
        fh.write("chrom\tpos\tref\talt\tcounts\thc_pool\tmutect2\talt_reads\tdepth\tAF\tclass\treplicates\tn_samples\tCT_GA\tparent_alt_reads\tparent_depth\n")
        bed.write("#chrom\tstart\tend\tref\talt\tmethods\tclass\tAF\n")
        for k in sorted(U[e]):
            r, al = counts[k][e][:2] if k in counts else (0, 0)
            c_, reps, n_ = cls[(e, k)]
            meth = ",".join(m for m, S_ in (("counts", C), ("hc_pool", H), ("mutect2", M)) if k in S_[e])
            af = round(al / (r + al), 3) if r + al else "NA"
            pr_, pal_ = counts[k][parent_of[e]][:2] if k in counts else (0, 0)
            fh.write(f"{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t{int(k in C[e])}\t{int(k in H[e])}\t{int(k in M[e])}\t{al}\t"
                     f"{r + al}\t{af}\t{c_}\t{','.join(reps)}\t{n_}\t{int(ct(k))}\t{pal_}\t{pr_ + pal_}\n")
            bed.write(f"{k[0]}\t{k[1] - 1}\t{k[1]}\t{k[2]}\t{k[3]}\t{meth}\t{c_}\t{af}\n")
    row = {"sample": e, "type": stype(e), "replicate": replicate(e), "parent": parent_of[e],
           "mean_depth": round(mdp[e], 1),
           "hc_pool_raw": len(H_raw[e]) if H_raw is not None else "NA",
           "mutect2_raw": len(M_raw[e]) if M_raw[e] is not None else "NA",
           "counts": len(C[e]), "hc_pool": len(H[e]) if H_raw is not None else "NA",
           "mutect2": len(M[e]) if M_raw[e] is not None else "NA",
           "hc&mutect2": len(H[e] & M[e]), "hc&counts": len(H[e] & C[e]), "mutect2&counts": len(M[e] & C[e]),
           "all3": len(H[e] & M[e] & C[e]), "only_counts": len(C[e] - H[e] - M[e]),
           "only_hc_pool": len(H[e] - C[e] - M[e]), "only_mutect2": len(M[e] - C[e] - H[e])}
    for lab, S_ in (("counts", C[e]), ("hc_pool", H[e]), ("mutect2", M[e])):
        pl = [k for k in S_ if cls[(e, k)][0] != "multi_replicate"]
        row[f"{lab}_per_line"] = len(pl)
        row[f"{lab}_founder"] = len(S_) - len(pl)
        row[f"{lab}_pct_CT_GA_per_line"] = round(100 * sum(map(ct, pl)) / len(pl), 1) if pl else "NA"
        par_alt = lambda k: k in counts and counts[k][parent_of[e]][1] > 0
        row[f"{lab}_per_line_parent_alt"] = sum(map(par_alt, pl))      # line-specific SNPs with >= 1 alt read in the parent
        row[f"{lab}_founder_parent_alt"] = sum(map(par_alt, [k for k in S_ if k not in pl]))
    for lab, R_ in (("hc_pool", H_raw[e] if H_raw is not None else None), ("mutect2", M_raw[e])):
        if R_ is not None:
            why = collections.Counter(why_not(e, k) for k in R_)
            why.pop(None, None)
            row[f"{lab}_raw_failing_counts"] = ";".join(f"{w}={n}" for w, n in why.most_common()) or "-"
    table.append(row)
cols = []
for r in table:
    cols += [k for k in r if k not in cols]
with open(f"{a.out}/method_comparison.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    fh.writelines("\t".join(str(r.get(k, "")) for k in cols) + "\n" for r in table)
print(open(f"{a.out}/method_comparison.tsv").read())
