#!/usr/bin/env python3
"""
00.assembly_stats.py - Supplementary table: assemblies used as references for the experimental evolution
(WT ancestors of the four strains + IPO323 single colonies WT 18C R3 SC2 and +dim2 18C R2 SC1).

Inputs
  final assemblies   /Users/iglavinchesk/WP2/data/00_genomes/post_evol_assemblies/ragtag/*.clean.fasta / *.renamed.clean.fa
                     = chromosomes placed by RagTag (unplaced and mitochondrial contigs removed)
  RagTag AGPs        /Users/iglavinchesk/WP2/data/00_genomes/assembly_agp/<sample>.ragtag.scaffold.agp
                     (RagTag run with -u: every hifiasm primary contig is listed -> hifiasm contig statistics)
  mitochondrial ref  /Users/iglavinchesk/WP2/data/00_genomes/IPO323.fa (sequence 'mt')

Per assembly (one row)
  hifiasm   primary contigs, total bp, contig N50                                      (from the AGP)
  RagTag    contigs placed, gaps (100 bp), contigs removed: mitochondrial / unplaced   (from the AGP; mitochondrial =
            'mito_flagged_*' / 'mt*' objects, or contig IDs verified by 31-mer containment, see MITO_IDS)
  final     chromosomes, core (1-13) / accessory chromosomes, total bp, N50, largest, GC (no N), gaps, N bp,
            telomeric ends (>= --tel-min CCCTAA/TTAGGG copies in the terminal --tel-window bp), chromosomes with
            telomeres at both ends, mitochondrial sequence inside chromosomes (31-mers of the IPO323 mt genome; blocks
            > 1 kb reported and written to a BED for exclusion from variant calls)
  check     the final chromosome lengths are compared with the placed objects of the AGP (must be identical)
Outputs  /Users/iglavinchesk/WP2/FINAL/tables/00.assembly_stats.tsv
         /Users/iglavinchesk/WP2/FINAL/tables/00.assembly_stats_per_chromosome.tsv
         /Users/iglavinchesk/WP2/FINAL/tables/00.assembly_mito_blocks.bed   (regions to exclude from SNP/SV calls)
"""
import os, re, csv, argparse
from pathlib import Path

ROOT = Path(os.environ.get("WP2") or ("/Users/iglavinchesk/WP2" if os.path.exists("/Users/iglavinchesk/WP2")
                                      else os.path.expanduser("~/mnt/WP2")))
A = ROOT / "data/00_genomes/post_evol_assemblies/ragtag"
AGP = ROOT / "data/00_genomes/assembly_agp"
MT_REF = ROOT / "data/00_genomes/IPO323.fa"
OUT = ROOT / "FINAL/tables"

ASM = [  # label, sample id (AGP), type, final file, RagTag reference
    ("3D7 WT ancestor", "3D7_WT_parent", "ancestor", A / "3D7_WT_parent.clean.fasta", "ST99CH_3D7"),
    ("IPO323 WT ancestor", "IPO323_WT_parent", "ancestor", A / "IPO323_WT_parent.clean.fasta", "IPO323 (no chr 18)"),
    ("IR0126B WT ancestor", "IR0126B_WT_parent", "ancestor", A / "IR0126B_WT_parent.clean.fasta", "IR01_26b"),
    ("IR0148B WT ancestor", "IR0148B_WT_parent", "ancestor", A / "IR0148B_WT_parent.clean.fasta", "IR01_48b"),
    ("IPO323 WT 18C R3 SC2", "IPO323_WT_18C_R3_sc", "single colony", A / "IPO323_WT_18C_R3_sc.renamed.clean.fa",
     "IPO323 (no chr 18) + IPO323 mt"),
    ("IPO323 +dim2 18C R2 SC1", "IPO323_dim2_18C_R2_sc", "single colony", A / "IPO323_dim2_18C_R2_sc.renamed.clean.fa",
     "IPO323 (no chr 18)"),
]
# mitochondrial contigs that kept their ptg names in the AGP; verified (>= 95 % IPO323-mt 31-mers) in the unfiltered
# *.renamed.fa (labelled mt_*)
MITO_IDS = {"IPO323_WT_18C_R3_sc": {"ptg000025c", "ptg000029l", "ptg000034l", "ptg000035l", "ptg000037l"},
            "IPO323_dim2_18C_R2_sc": {"ptg000017c", "ptg000022l", "ptg000023c"}}
# contigs added to the final assembly by hand after RagTag (unplaced because the reference lacks the chromosome)
ADDED = {"IR0126B_WT_parent": {"ptg000017l": "IR01_26b.chr_22_RagTag"}}
NOTE = {"IR0126B_WT_parent": "chr 22 = hifiasm contig ptg000017l (634,337 bp, telomeres at both ends), not in the "
                             "IR01_26b reference; added by hand (= chr 22 of Zt10)",
        "IPO323_dim2_18C_R2_sc": "chr 11 sequence not placed as a separate scaffold"}


def read_fasta(path, only=None):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None and (only is None or name == only):
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            elif only is None or name == only:
                buf.append(line.strip())
    if name is not None and (only is None or name == only):
        seqs[name] = "".join(buf).upper()
    return seqs


def read_agp(path):
    objs, comps = {}, []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        objs[f[0]] = max(objs.get(f[0], 0), int(f[2]))
        if f[4] == "W":
            comps.append((f[0], f[5], int(f[7])))
    return objs, comps


def n50(lengths):
    s, t, c = sorted(lengths, reverse=True), sum(lengths), 0
    for x in s:
        c += x
        if c >= t / 2:
            return x


def chrom_number(name):
    m = re.search(r"(?:chr_)?(\d+)(?:_RagTag)+$", name)
    return int(m.group(1)) if m else None


def norm(name):
    return re.sub(r"(_RagTag)+$", "", name)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tel-window", type=int, default=500)
    p.add_argument("--tel-min", type=int, default=10)
    p.add_argument("-k", type=int, default=31)
    p.add_argument("--block-gap", type=int, default=2000)
    a = p.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    k = a.k
    mt = read_fasta(MT_REF, only="mt")["mt"]
    tr = str.maketrans("ACGT", "TGCA")
    mtk = set()
    for s in (mt, mt.translate(tr)[::-1]):
        mtk.update(s[i:i + k] for i in range(len(s) - k + 1))

    rows, crows, bed = [], [], []
    for label, sid, typ, f, ref in ASM:
        seqs = read_fasta(f)
        objs, comps = read_agp(AGP / f"{sid}.ragtag.scaffold.agp")
        L_ctg = [c[2] for c in comps]
        is_mt = lambda o, c: o.startswith(("mito_flagged", "mt_")) or o == "mt_RagTag" or c in MITO_IDS.get(sid, set())
        placed_obj = {o for o in objs if not o.startswith(("ptg", "mito_flagged", "mt"))}
        placed = [c for c in comps if c[0] in placed_obj]
        added = ADDED.get(sid, {})
        mito = [c for c in comps if c[0] not in placed_obj and is_mt(c[0], c[1])]
        unpl = [c for c in comps if c[0] not in placed_obj and not is_mt(c[0], c[1]) and c[1] not in added]
        split_ok = True
        # check: final chromosome lengths == AGP placed objects (+ added contigs)
        expect = {norm(o): objs[o] for o in placed_obj}
        for c, newname in added.items():
            expect[norm(newname)] = [x[2] for x in comps if x[1] == c][0]
        got = {norm(n): len(s) for n, s in seqs.items()}
        mism = sorted(n for n in set(expect) | set(got) if expect.get(n) != got.get(n))

        L = [len(s) for s in seqs.values()]
        gc = sum(s.count("G") + s.count("C") for s in seqs.values())
        nonN = sum(len(s) - s.count("N") for s in seqs.values())
        nums = sorted(n for n in (chrom_number(c) for c in seqs) if n is not None)
        tel_ends, t2t, mtblocks = 0, 0, []
        for c, s in seqs.items():
            left = s[:a.tel_window].count("CCCTAA") + s[:a.tel_window].count("TTAGGG") >= a.tel_min
            right = s[-a.tel_window:].count("CCCTAA") + s[-a.tel_window:].count("TTAGGG") >= a.tel_min
            tel_ends += left + right
            t2t += left and right
            hits = [i for i in range(0, len(s) - k + 1, 10) if s[i:i + k] in mtk]
            blocks, st, pr = [], None, None
            for h in hits:
                if st is None:
                    st = pr = h
                elif h - pr > a.block_gap:
                    blocks.append((st, pr + k)); st = pr = h
                else:
                    pr = h
            if st is not None:
                blocks.append((st, pr + k))
            blocks = [b for b in blocks if b[1] - b[0] > 1000]
            for b in blocks:
                bed.append((c, b[0], b[1], f.name))
                mtblocks.append(f"{norm(c)}:{b[0] + 1}-{b[1]}")
            ns = [m.end() - m.start() for m in re.finditer("N+", s)]
            crows.append(dict(assembly=label, chromosome=c, number=chrom_number(c), length=len(s),
                              GC=round(100 * (s.count("G") + s.count("C")) / max(1, len(s) - s.count("N")), 2),
                              gaps=len(ns), N_bp=sum(ns), telomere_start=left, telomere_end=right,
                              mito_blocks=";".join(f"{b[0] + 1}-{b[1]}" for b in blocks)))
        rows.append({
            "assembly": label, "type": typ, "RagTag reference": ref,
            "hifiasm primary contigs": len(L_ctg), "hifiasm total (bp)": sum(L_ctg), "hifiasm contig N50 (bp)": n50(L_ctg),
            "contigs placed": len(placed) + len(added), "scaffolding gaps": len(placed) - len(placed_obj),
            "removed: mitochondrial contigs": len(mito) if split_ok else "n.a.",
            "removed: mitochondrial (bp)": sum(c[2] for c in mito) if split_ok else "n.a.",
            "removed: unplaced contigs": len(unpl) if split_ok else len(unpl) + len(mito),
            "removed: unplaced (bp)": sum(c[2] for c in unpl) if split_ok else sum(c[2] for c in unpl + mito),
            "chromosomes": len(seqs), "core chromosomes (1-13)": sum(1 for n in nums if n <= 13),
            "accessory chromosomes": ",".join(str(n) for n in nums if n > 13) or "none",
            "total (bp)": sum(L), "N50 (bp)": n50(L), "largest (bp)": max(L), "GC (%)": round(100 * gc / nonN, 2),
            "N (bp)": sum(s.count("N") for s in seqs.values()),
            "telomeric ends": f"{tel_ends}/{2 * len(seqs)}", "telomere-to-telomere chromosomes": t2t,
            "mitochondrial sequence in chromosomes": ", ".join(mtblocks) or "none",
            "final = AGP": "yes" if not mism else "NO: " + ",".join(mism), "note": NOTE.get(sid, "")})
        print(f"{label}: {len(seqs)} chr, {sum(L):,} bp; hifiasm {len(L_ctg)} ctg; final=AGP {not mism}; mt {mtblocks}")
    for name, data in (("00.assembly_stats.tsv", rows), ("00.assembly_stats_per_chromosome.tsv", crows)):
        with open(OUT / name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(data[0]), delimiter="\t")
            w.writeheader(); w.writerows(data)
    with open(OUT / "00.assembly_mito_blocks.bed", "w") as fh:
        for b in bed:
            fh.write("\t".join(map(str, b)) + "\n")
    print(f"wrote {OUT}/00.assembly_stats*.tsv, 00.assembly_mito_blocks.bed")


if __name__ == "__main__":
    main()
