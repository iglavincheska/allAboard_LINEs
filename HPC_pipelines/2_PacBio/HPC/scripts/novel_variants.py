#!/usr/bin/env python3
"""
novel_variants.py snp|sv <vcf.gz> <samples.tsv> <strain> <outdir> [--parent-min-dp N]

Novel variants of each evolved sample relative to the parent of the SAME genotype (WT lines vs WT ancestor,
dim2 lines vs dim2 parent (+dim2 in IPO323/3D7, -dim2 in IR0126B/IR0148B)); all samples are in one jointly genotyped VCF of the strain.
  snp: ALT genotype in the sample; parent genotype called and REF ('0').
       Also writes the parents' own ALT calls (<parent>.parent_snps.bed): ~0 expected for the WT ancestor
       (mapped to its own assembly), differences between the ancestors for the dim2 parent.
  sv : ALT allele in the sample's genotype; parent 0/0 with no ALT-supporting read (AD) and DP >= --parent-min-dp.
Output: <outdir>/<sample>.novel_snps.bed | .novel_svs.bed, and novel_<type>_counts.tsv
"""
import sys, gzip, os, argparse, collections

ap = argparse.ArgumentParser()
ap.add_argument("kind", choices=["snp", "sv"])
ap.add_argument("vcf"); ap.add_argument("samples"); ap.add_argument("strain"); ap.add_argument("outdir")
ap.add_argument("--parent-min-dp", type=int, default=5)
ap.add_argument("--work", help="snp: pipeline WORK dir; genotypes with DP > --max-depth-x x the sample's mean nuclear "
                               "depth (02_align/<sample>.coverage.tsv) are treated as missing")
ap.add_argument("--max-depth-x", type=float, default=2.5)
a = ap.parse_args()

groups = collections.defaultdict(lambda: {"parent": [], "evolved": []})
for line in open(a.samples):
    if line.startswith("#") or not line.strip():
        continue
    sid, strain, gt, is_par = line.rstrip("\n").split("\t")[:4]
    if strain == a.strain:
        groups[gt]["parent" if is_par == "True" else "evolved"].append(sid)
for g, d in groups.items():
    if len(d["parent"]) != 1:
        sys.exit(f"ERROR: {a.strain} {g}: expected one parent, got {d['parent']}")

def alleles(gt):
    return gt.replace("|", "/").split("/")

def is_alt(gt):
    return any(x not in ("0", ".") for x in alleles(gt))

def is_ref(gt):
    return all(x == "0" for x in alleles(gt))

def toint(x):
    try:
        return int(x)
    except ValueError:
        return 0

os.makedirs(a.outdir, exist_ok=True)
maxdp = {}
if a.kind == "snp" and a.work:
    for d_ in groups.values():
        for s_ in d_["parent"] + d_["evolved"]:
            L_ = dd_ = 0
            for l_ in open(f"{a.work}/02_align/{s_}.coverage.tsv"):
                f_ = l_.split("\t")
                if l_.startswith("#") or f_[0] == "mt":
                    continue
                L_ += int(f_[2]); dd_ += float(f_[6]) * int(f_[2])
            maxdp[s_] = a.max_depth_x * dd_ / L_
rows = collections.defaultdict(list)
cols = None
with gzip.open(a.vcf, "rt") as fh:
    for line in fh:
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            cols = {s: i for i, s in enumerate(f)}
            missing = [s for d in groups.values() for s in d["parent"] + d["evolved"] if s not in cols]
            if missing:
                sys.exit(f"ERROR: samples not in VCF: {missing}")
            continue
        chrom, pos, vid, ref, alt, info = f[0], int(f[1]), f[2], f[3], f[4], f[7]
        keys = f[8].split(":")
        def fmt(s):
            x = dict(zip(keys, f[cols[s]].split(":")))
            if s in maxdp and toint(x.get("DP", "0")) > maxdp[s]:
                x["GT"] = "."            # too deep for this sample (collapsed repeat / duplication)
            return x
        if a.kind == "snp":
            base = [chrom, str(pos - 1), str(pos), ref, alt]
        else:
            inf = dict(kv.split("=", 1) if "=" in kv else (kv, "") for kv in info.split(";"))
            end = inf.get("END", str(pos))
            base = [chrom, str(pos - 1), end, vid, inf.get("SVTYPE", "NA"), inf.get("SVLEN", "NA")]
        for g, d in groups.items():
            p = fmt(d["parent"][0])
            if a.kind == "snp":
                if is_alt(p["GT"]):
                    rows[d["parent"][0]].append(base)
                parent_absent = is_ref(p["GT"])
            else:
                ad = p.get("AD", ".").split(",")
                p_alt = sum(toint(x) for x in ad[1:])
                parent_absent = is_ref(p["GT"]) and p_alt == 0 and toint(p.get("DP", "0")) >= a.parent_min_dp
            if not parent_absent:
                continue
            for e in d["evolved"]:
                x = fmt(e)
                if is_alt(x["GT"]):
                    extra = [x.get("AD", "."), x.get("DP", ".")] if a.kind == "sv" else [x.get("AD", "."), x.get("DP", "."), x.get("GQ", ".")]
                    rows[e].append(base + extra)

tag = "novel_snps" if a.kind == "snp" else "novel_svs"
head = ("#chrom\tstart\tend\tref\talt\tAD\tDP\tGQ\n" if a.kind == "snp"
        else "#chrom\tstart\tend\tid\tsvtype\tsvlen\tAD\tDP\n")
counts = [["sample", "genotype", "parent", "n"] + (["INS", "DEL", "DUP", "INV", "other"] if a.kind == "sv" else [])]
for g, d in sorted(groups.items()):
    par = d["parent"][0]
    if a.kind == "snp":
        with open(os.path.join(a.outdir, f"{par}.parent_snps.bed"), "w") as out:
            out.write("#chrom\tstart\tend\tref\talt\n"); out.writelines("\t".join(r) + "\n" for r in rows[par])
        counts.append([par, g, "self (parent_snps)", str(len(rows[par]))])
    for e in d["evolved"]:
        with open(os.path.join(a.outdir, f"{e}.{tag}.bed"), "w") as out:
            out.write(head); out.writelines("\t".join(r) + "\n" for r in rows[e])
        c = [e, g, par, str(len(rows[e]))]
        if a.kind == "sv":
            t = [r[4] for r in rows[e]]
            c += [str(t.count(k)) for k in ("INS", "DEL", "DUP", "INV")] + [str(sum(k not in ("INS", "DEL", "DUP", "INV") for k in t))]
        counts.append(c)
with open(os.path.join(a.outdir, f"novel_{a.kind}_counts.tsv"), "w") as out:
    out.writelines("\t".join(c) + "\n" for c in counts)
print("\n".join("\t".join(c) for c in counts))
