#!/usr/bin/env python3
"""fam_1058 autonomous drivers ("engines") in the four WT parental assemblies of this study (IPO323, ST99CH_3D7,
IR01_26b, IR01_48b; Supp Table 5). Only the four parents are run; the ~20 pangenome reference assemblies of the
earlier TE_03_fam1058_engines_pangenome.py are not, and the definitions, thresholds and output columns are the same.

Per genome:
  copies       fam_1058 copies of the Earl Grey GFF (ZYMTRI_2023_FAMILY_1058; fragments on the same strand
               <= ENGINE_MERGE_GAP bp apart joined), cut from the genome in their own (sense) orientation
  RT+EN        one sense ATG ORF (>= ENGINE_MIN_ORF_AA aa) with both an RT (Pfam RVT_1) and an EN (ERT) hmmsearch hit
  3' match     the last THREE_P_WINDOW bp of the copy align (same orientation, >= ENGINE_MIN_3P_BP bp,
               >= ENGINE_MIN_3P_ID %) to a fam_148 / 164 / 1222 copy of the SAME genome
  ORF1         ATG ORF >= ORF1_MIN aa upstream of the RT+EN ORF (overlap <= 100 nt, gap <= 500 nt)
  ORF1 (any)   independent of ORF2: a sense ATG ORF >= ORF1_MIN aa (90 % of the active ORF1) with a blastp hit
               (E <= 1e-5) to the active ORF1 protein — counted in every copy, with or without an RT+EN ORF
               (per genome: ORF1_any; Supp Table 5a)
  ORF status   complete = full N-terminus (blastp vs ORF2 of the ACTIVE copy, start within ENGINE_NTERM_TOL aa of
               its ATG) and a stop codon inside the copy
  codon sites  the start / stop codons of ORF1 and ORF2 of the active copy and the ORF1/ORF2 junction (ATGTTAG: ORF2
               ATG overlapping the ORF1 stop) located in every copy: a window of SITE_FLANK bp on each side of the
               site is aligned to the copy (blastn-short, sense, best HSP covering the site); columns = the copy's
               bases at that site ("" = site not in the copy) and *_kept = identical to the active copy. Kept codon =
               the site is conserved, not that the ORF reading through it is intact (that is ORF1 / RT+EN)
  intact ORF1  = ORF1 (any) above
  intact ORF2  = one ATG ORF with RT + EN that is >= ENGINE_ORF2_MIN_FRAC of the active ORF2 (no premature stop)
  both intact  = intact ORF1 and intact ORF2 in the SAME copy (Supp Table 5a: the transposition-capable copies)
  potentially_active = RT+EN in one ORF + 3' match + complete ORF + YxDD + ORF1 + ORF2 >= 0.9 x active ORF2
Reference ("active") copy = the transposed fam_1058 insertion of IPO323 WT (LINE_01 section-8 representative,
  sense): local/out/LINEs/05.LINEs.1_3prime_fam1058_representative.fa; every copy is also blasted against it
  (identity_to_active = best HSP, active_coverage = fraction of the active copy aligned).

Genomes: PARENTS = the four WT parental assemblies (ragtag, clean) with their Earl Grey GFFs (renamed, clean).

Outputs (OUT_DIR = local/out/TE/fam1058_parents/):
  fam1058_engines_per_genome.tsv   one row per parent
  fam1058_engines_copies.tsv       one row per fam_1058 copy
  fam1058_potentially_active.fa    sequences of the potentially active copies (sense)
Needs on PATH: blastn, blastp, makeblastdb (BLAST+), hmmsearch (HMMER).
Run: python LINE_03_fam1058_engines_parents.py   (after LINE_01; LINE_05 reads its per-copy table)
"""
import os
import re
import shutil
import subprocess
import tempfile
import numpy as np
import pandas as pd

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
OUT_DIR = os.path.join(LOCAL_OUT, "TE", "fam1058_parents")
ACTIVE_FA = f"{LOCAL_OUT}/LINEs/05.LINEs.1_3prime_fam1058_representative.fa"
DOMAIN_HMMS = {"RT (RVT_1)": f"{WP2}/RVT_1.hmm", "EN (ERT)": f"{WP2}/ERT.hmm"}
PARENTS = {f"{s} WT parent": (f"{WP2}/data/00_genomes/post_evol_assemblies/ragtag/{s}_WT_parent.clean.fasta",
                              f"{WP2}/data/01_annotations/new_parent_assemblies/{s}_WT_parent.renamed.clean.filteredRepeats.gff")
           for s in ["IPO323", "3D7", "IR0126B", "IR0148B"]}

# ---- thresholds: as in 05.LINEs section 8/9
ENGINE_FAMILY = "1058"
NONAUTO_FAMILIES = ["148", "164", "1222"]
HMM_USE_GA_CUTOFF = True
HMM_EVALUE = 1e-5
ENGINE_MIN_ORF_AA = 100
ENGINE_MERGE_GAP = 200
THREE_P_WINDOW = 200
ENGINE_MIN_3P_ID = 70
ENGINE_MIN_3P_BP = 50
ENGINE_NTERM_TOL = 10
ENGINE_SENSE_ONLY = True
ENGINE_ORF_LEN_TOL = 0
ENGINE_ACTIVE_ORF_AA = None
ENGINE_REQUIRE_YXDD = True
ENGINE_REQUIRE_COMPLETE_ORF = True
ENGINE_REQUIRE_ORF1 = True
ENGINE_ORF1_MIN_AA = None
ENGINE_ORF1_MIN_FRAC = 0.9
ENGINE_ORF1_MAX_OVERLAP_NT = 100
ENGINE_ORF1_MAX_GAP_NT = 500
ENGINE_ORF2_MIN_FRAC = 0.9
FULL_COPY_COV = 0.9        # a copy is "full length" if it covers >= this fraction of the active copy

SITE_FLANK = 30            # codon sites: bp aligned on each side of the site
BLAST_COLS = ["qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "qlen", "slen",
              "evalue", "bitscore", "sstrand"]
STOPS = {"TAA", "TAG", "TGA"}
CODON = {a + b + c: aa for (a, b, c), aa in zip(
    [(x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


# ---------------------------------------------------------------- helpers (from 05.LINEs)
def read_fasta(path):
    recs, name, buf = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf).upper()))
                name, buf = line[1:], []
            else:
                buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf).upper()))
    return recs


def write_fasta(path, recs):
    with open(path, "w") as fh:
        for h, s in recs:
            fh.write(f">{h}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")


def fam_of(name):
    m = re.search(r"fam(?:ily)?_(\d+)(?!\d)", str(name), re.I)
    return m.group(1) if m else ""


def merged_len(intervals):
    tot, cur = 0, None
    for a, b in sorted((min(x), max(x)) for x in intervals):
        if cur is None or a > cur[1]:
            if cur:
                tot += cur[1] - cur[0] + 1
            cur = [a, b]
        else:
            cur[1] = max(cur[1], b)
    return tot + (cur[1] - cur[0] + 1 if cur else 0)


def revcomp(x):
    return x.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def ckey(name):
    """Chromosome key shared by the FASTA headers and the GFF (chr_N / N_RagTag / mt); else the name itself."""
    m_ = re.search(r"(chr_?\d+|\d+_RagTag|mt)", name, re.I)
    if not m_:
        return name
    k_ = m_.group(1).lower()
    return "chr_" + re.sub(r"\D", "", k_) if re.search(r"\d", k_) else k_


def all_atg_orfs(seq, min_aa):
    out = []
    for strand, x in (("+", seq), ("-", revcomp(seq))):
        for fr in range(3):
            cod = [x[i:i + 3] for i in range(fr, len(x) - 2, 3)]
            atg = None
            for ci, c in enumerate(cod + ["TAA"]):
                if c in STOPS:
                    if atg is not None and ci - atg >= min_aa:
                        nt = "".join(cod[atg:ci])
                        out.append({"orf_strand": strand, "frame": fr + 1, "start_nt": fr + 3 * atg + 1, "aa": ci - atg,
                                    "runs_to_end": ci == len(cod),
                                    "protein": "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))})
                    atg = None
                elif c == "ATG" and atg is None:
                    atg = ci
    return out


def find_orf1(orfs, orf2, min_aa):
    if orf2 is None:
        return None
    s2, best = orf2["start_nt"], None
    for o in orfs:
        if o["orf_strand"] != orf2["orf_strand"] or o["start_nt"] >= s2 or o["aa"] < min_aa:
            continue
        gap = s2 - (o["start_nt"] + 3 * o["aa"] + 2) - 1
        if -ENGINE_ORF1_MAX_OVERLAP_NT <= gap <= ENGINE_ORF1_MAX_GAP_NT and (best is None or o["aa"] > best["aa"]):
            best = dict(o, gap_to_orf2=gap)
    return best


def orf1_like(orfs_by_copy, ref_prot, min_aa, tag):
    """copy -> length (aa) of its longest sense ATG ORF >= min_aa with a blastp hit (E <= 1e-5) to the active ORF1."""
    cand = {f"c{ci}_o{k}": (ci, o) for ci, os_ in orfs_by_copy.items() for k, o in enumerate(os_)
            if o["orf_strand"] == "+" and o["aa"] >= min_aa}
    if not cand or not ref_prot:
        return {}
    qf, sf, of = (os.path.join(TMP, f"orf1_{tag}.{x}") for x in ("q.faa", "s.faa", "tsv"))
    write_fasta(qf, [(k, o["protein"]) for k, (_, o) in cand.items()])
    write_fasta(sf, [("ORF1", ref_prot)])
    subprocess.run(["blastp", "-query", qf, "-subject", sf, "-evalue", "1e-5", "-seg", "no",
                    "-outfmt", "6 qseqid", "-out", of], check=True)
    hit = set(open(of).read().split()) if os.path.getsize(of) else set()
    out = {}
    for k in hit:
        ci, o = cand[k]
        out[ci] = max(out.get(ci, 0), o["aa"])
    return out


def orf_completeness(prots, stops, tag, ref_prot):
    """N-terminus vs ORF2 of the active copy (its ATG = conserved start) + stop codon inside the copy."""
    cols = ["nterm_offset_aa", "ORF_has_stop", "ORF_status", "ORF_complete"]
    if not prots:
        return pd.DataFrame(columns=cols)
    qf, sf, of = (os.path.join(TMP, f"nterm_{tag}.{x}") for x in ("q.faa", "s.faa", "tsv"))
    ids = {f"q{i}": k for i, k in enumerate(prots)}            # FASTA ids without spaces (genome names have them)
    write_fasta(qf, [(q, prots[k]) for q, k in ids.items()])
    write_fasta(sf, [("ACTIVE", ref_prot)])
    subprocess.run(["blastp", "-query", qf, "-subject", sf, "-evalue", "1e-5", "-seg", "no",
                    "-outfmt", "6 qseqid sstart qstart bitscore", "-out", of], check=True)
    off = {}
    if os.path.getsize(of):
        b = pd.read_csv(of, sep="\t", names=["q", "sstart", "qstart", "bits"], dtype={"q": str})
        for q_, d in b.groupby("q"):
            h = d.sort_values("bits", ascending=False).iloc[0]
            off[ids[q_]] = (int(h.sstart - h.qstart), int(h.qstart) <= ENGINE_NTERM_TOL)
    rows = {}
    for k in prots:
        o, ok = off.get(k, (np.nan, False))
        stop = bool(stops[k])
        if not ok:
            st_ = "N-term not aligned"
        else:
            st_ = {(False, True): "complete", (True, True): "N-truncated", (False, False): "no stop",
                   (True, False): "N-truncated, no stop"}[(o > ENGINE_NTERM_TOL, stop)]
        rows[k] = {"nterm_offset_aa": o, "ORF_has_stop": stop, "ORF_status": st_, "ORF_complete": st_ == "complete"}
    return pd.DataFrame.from_dict(rows, orient="index")[cols]


def vs_active(seqs, tag):
    qf, sf, of = (os.path.join(TMP, f"act_{tag}.{x}") for x in ("q.fa", "s.fa", "tsv"))
    write_fasta(qf, list(seqs.items()))
    write_fasta(sf, [("active", ACT_SEQ)])
    subprocess.run(["blastn", "-task", "blastn", "-query", qf, "-subject", sf, "-evalue", "1e-10", "-dust", "no",
                    "-outfmt", "6 " + " ".join(BLAST_COLS), "-out", of], check=True)
    if not os.path.getsize(of):
        return {}
    b = pd.read_csv(of, sep="\t", names=BLAST_COLS, dtype={"qseqid": str})
    b = b[b.sstrand == "plus"]
    return {q_: (round(d.sort_values("bitscore").pident.iloc[-1], 2),
                 round(merged_len(zip(d.sstart, d.send)) / len(ACT_SEQ), 3)) for q_, d in b.groupby("qseqid")}


def codon_sites(seqs, sites, tag):
    """sites: name -> (start, end) on the active copy (1-based, inclusive). Returns {copy: {name: bases}} with the
    copy's bases aligned to the site ("" = no HSP covering the whole site; gaps removed)."""
    qs = []
    for nm, (a_, b_) in sites.items():
        w0 = max(1, a_ - SITE_FLANK)
        qs.append((nm, ACT_SEQ[w0 - 1:b_ + SITE_FLANK], a_ - w0 + 1, b_ - w0 + 1))
    qf, sf, of = (os.path.join(TMP, f"sites_{tag}.{x}") for x in ("q.fa", "s.fa", "tsv"))
    write_fasta(qf, [(nm, w) for nm, w, _, _ in qs])
    write_fasta(sf, list(seqs.items()))
    subprocess.run(["makeblastdb", "-in", sf, "-dbtype", "nucl"], check=True, stdout=subprocess.DEVNULL)
    subprocess.run(["blastn", "-task", "blastn-short", "-query", qf, "-db", sf, "-evalue", "1e-3", "-dust", "no",
                    "-strand", "plus", "-max_target_seqs", "100000", "-outfmt",
                    "6 qseqid sseqid qstart qend sstart send bitscore qseq sseq", "-out", of], check=True)
    out = {}
    if not os.path.getsize(of):
        return out
    b = pd.read_csv(of, sep="\t", names=["q", "s", "qs", "qe", "ss", "se", "bit", "qa", "sa"],
                    dtype={"q": str, "s": str}).sort_values("bit", ascending=False)
    pos = {nm: (p0, p1) for nm, _, p0, p1 in qs}
    for r in b.itertuples():
        p0, p1 = pos[r.q]
        if r.qs > p0 or r.qe < p1 or r.s in out and r.q in out[r.s]:
            continue                                            # HSP does not cover the site / better HSP used
        qi, got = r.qs - 1, []
        for qc, sc in zip(r.qa, r.sa):
            if qc != "-":
                qi += 1
            if p0 <= qi <= p1 and not (qc == "-" and qi == p1):
                got.append(sc)
        out.setdefault(r.s, {})[r.q] = "".join(got).replace("-", "")
    return out


def gff_copies(gff_path, fams, genome):
    frag = []
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f_ = line.rstrip("\n").split("\t")
            if len(f_) < 9:
                continue
            at = dict(kv.split("=", 1) for kv in f_[8].split(";") if "=" in kv)
            fm = fam_of(at.get("Name", ""))
            if fm in fams and ckey(f_[0]) in genome:
                frag.append((fm, ckey(f_[0]), int(f_[3]) - 1, int(f_[4]), f_[6]))
    out = []
    if not frag:
        return out
    for (fm, c, st), d in pd.DataFrame(frag, columns=["fam", "chrom", "start", "end", "strand"]) \
            .sort_values("start").groupby(["fam", "chrom", "strand"]):
        cur = None
        for a, b in zip(d.start, d.end):
            if cur and a - cur[1] <= ENGINE_MERGE_GAP:
                cur[1] = max(cur[1], b)
            else:
                if cur:
                    out.append((fm, c, st, cur[0], cur[1]))
                cur = [a, b]
        if cur:
            out.append((fm, c, st, cur[0], cur[1]))
    res = []
    for fm, c, st, a, b in out:
        sq = genome[c][1][a:b].upper()
        res.append({"fam": fm, "copy": f"{genome[c][0]}:{a + 1}-{b}({st})", "length": b - a,
                    "seq": revcomp(sq) if st == "-" else sq})
    return res


def hmm_hits(prots, tag):
    hits = {dn: set() for dn in DOMAIN_HMMS}
    if not prots:
        return hits
    pf = os.path.join(TMP, f"{tag}.faa")
    write_fasta(pf, prots)
    for dn, hmm in DOMAIN_HMMS.items():
        with open(hmm) as fh:
            has_ga = any(line.startswith("GA ") for line in fh)
        tb = os.path.join(TMP, f"{tag}_{re.sub(r'[^A-Za-z0-9]+', '_', dn)}.tbl")
        cut = ["--cut_ga"] if (HMM_USE_GA_CUTOFF and has_ga) else ["-E", str(HMM_EVALUE), "--domE", str(HMM_EVALUE)]
        subprocess.run(["hmmsearch", "--tblout", tb, "--noali", "-o", os.devnull, *cut, hmm, pf], check=True)
        with open(tb) as fh:
            hits[dn] = {line.split()[0] for line in fh if line.strip() and not line.startswith("#")}
    return hits


# ---------------------------------------------------------------- genome list
def genome_list():
    out = {}
    for k, (fa, gff) in PARENTS.items():
        if os.path.exists(fa) and os.path.exists(gff):
            out[k] = (fa, gff)
        else:
            print(f"  {k}: genome or GFF not found — skipped")
    return out


# ---------------------------------------------------------------- main
def main():
    global TMP, ACT_SEQ
    for tool in ("blastn", "blastp", "makeblastdb", "hmmsearch"):
        if shutil.which(tool) is None:
            raise SystemExit(f"ERROR: {tool} not on PATH (activate the environment with BLAST+ and HMMER)")
    for hmm in DOMAIN_HMMS.values():
        if not os.path.exists(hmm):
            raise SystemExit(f"ERROR: HMM not found: {hmm}")
    os.makedirs(OUT_DIR, exist_ok=True)
    TMP = tempfile.mkdtemp(prefix="fam1058_par_")

    # active copy: ORF2 (longest sense ATG ORF) and ORF1
    ACT_SEQ = read_fasta(ACTIVE_FA)[0][1]
    ao = [o for o in all_atg_orfs(ACT_SEQ, ENGINE_MIN_ORF_AA) if o["orf_strand"] == "+"]
    a2 = max(ao, key=lambda o: o["aa"])
    act_prot, act_len = a2["protein"], ENGINE_ACTIVE_ORF_AA or a2["aa"]
    a1 = find_orf1(ao, a2, ENGINE_MIN_ORF_AA)
    orf1_min = ENGINE_ORF1_MIN_AA or (round(ENGINE_ORF1_MIN_FRAC * a1["aa"]) if a1 else 250)
    sites = {"ORF2_ATG": (a2["start_nt"], a2["start_nt"] + 2),
             "ORF2_stop": (a2["start_nt"] + 3 * a2["aa"], a2["start_nt"] + 3 * a2["aa"] + 2)}
    if a1:
        s1 = a1["start_nt"] + 3 * a1["aa"]
        sites.update({"ORF1_ATG": (a1["start_nt"], a1["start_nt"] + 2), "ORF1_stop": (s1, s1 + 2),
                      "ORF1_ORF2_junction": (min(a2["start_nt"], s1), max(a2["start_nt"], s1) + 2)})
    site_ref = {k: ACT_SEQ[a_ - 1:b_] for k, (a_, b_) in sites.items()}
    print("Active-copy codon sites: " + ", ".join(f"{k} {a_}-{b_} {site_ref[k]}" for k, (a_, b_) in sites.items()))
    print(f"Active copy: {len(ACT_SEQ)} bp, ORF2 = {act_len} aa, ORF1 = {a1['aa'] if a1 else 'none'} aa "
          f"(ORF1 criterion >= {orf1_min} aa)")

    summ, per, pool = [], [], {}
    for gname, (gfa, ggff) in genome_list().items():
        genome = {ckey(h.split()[0]): (h.split()[0], x) for h, x in read_fasta(gfa)}
        cps = gff_copies(ggff, set(NONAUTO_FAMILIES) | {ENGINE_FAMILY}, genome)
        eng = [c for c in cps if c["fam"] == ENGINE_FAMILY]
        part = [c for c in cps if c["fam"] in NONAUTO_FAMILIES]
        tag = re.sub(r"[^A-Za-z0-9]+", "_", gname)
        if not cps:
            print(f"  {gname}: no fam_{ENGINE_FAMILY}/148/164/1222 copy found — check that GFF and FASTA chromosome "
                  f"names match")
        # RT + EN in one ORF
        prots, owner, orfs = [], {}, {}
        for ci, c in enumerate(eng):
            o_ = [o for o in all_atg_orfs(c["seq"], ENGINE_MIN_ORF_AA) if o["orf_strand"] == "+" or not ENGINE_SENSE_ONLY]
            c["longest_ORF_aa"] = max((o["aa"] for o in o_), default=0)
            c["_o"] = o_
            for k, o in enumerate(o_):
                pid = f"c{ci}_o{k}"
                prots.append((pid, o["protein"]))
                owner[pid], orfs[pid] = ci, o
        hits = hmm_hits(prots, f"eng_{tag}")
        rt_n, en_n = list(DOMAIN_HMMS)
        both = hits[rt_n] & hits[en_n]
        rten = {owner[pid] for pid in both}
        for pid in sorted(both, key=lambda p: -orfs[p]["aa"]):          # longest RT+EN ORF per copy
            pool.setdefault(f"{gname}|c{owner[pid]}", orfs[pid])
        # 3' end vs same-genome partner copies
        match3 = {}
        if eng and part:
            q = os.path.join(TMP, f"{tag}_3p.fa")
            s = os.path.join(TMP, f"{tag}_partners.fa")
            write_fasta(q, [(f"c{ci}", c["seq"][-THREE_P_WINDOW:]) for ci, c in enumerate(eng)])
            write_fasta(s, [(f"p{pi}|{c['fam']}", c["seq"]) for pi, c in enumerate(part)])
            subprocess.run(["makeblastdb", "-in", s, "-dbtype", "nucl"], check=True, stdout=subprocess.DEVNULL)
            o3 = os.path.join(TMP, f"{tag}_3p.tsv")
            subprocess.run(["blastn", "-task", "blastn", "-query", q, "-db", s, "-evalue", "1e-5", "-dust", "no",
                            "-max_target_seqs", "10000", "-outfmt", "6 " + " ".join(BLAST_COLS), "-out", o3], check=True)
            if os.path.getsize(o3):
                b = pd.read_csv(o3, sep="\t", names=BLAST_COLS, dtype={"qseqid": str, "sseqid": str})
                b = b[(b.sstrand == "plus") & (b.length >= ENGINE_MIN_3P_BP) & (b.pident >= ENGINE_MIN_3P_ID)]
                for q_, d in b.groupby("qseqid"):
                    match3[int(q_[1:])] = (d.pident.max(), ",".join(sorted({x.split("|")[1] for x in d.sseqid})))
        orf1 = {ci: find_orf1(eng[ci]["_o"], pool[f"{gname}|c{ci}"], orf1_min) for ci in rten}
        orf1_any = orf1_like({ci: c["_o"] for ci, c in enumerate(eng)}, a1["protein"] if a1 else "", orf1_min, tag)
        va = vs_active({f"c{ci}": c["seq"] for ci, c in enumerate(eng)}, tag) if eng else {}
        cs = codon_sites({f"c{ci}": c["seq"] for ci, c in enumerate(eng)}, sites, tag) if eng else {}
        for ci, c in enumerate(eng):
            per.append({"genome": gname, "_key": f"{gname}|c{ci}", "copy": c["copy"], "length": c["length"],
                        "identity_to_active": va.get(f"c{ci}", (np.nan, 0))[0],
                        "active_coverage": va.get(f"c{ci}", (np.nan, 0))[1],
                        "longest_ORF_aa": c["longest_ORF_aa"],
                        "longest_ORF_eq_active": abs(c["longest_ORF_aa"] - act_len) <= ENGINE_ORF_LEN_TOL,
                        "RT_EN_same_ORF": ci in rten, "three_prime_match": ci in match3,
                        "has_ORF1": bool(orf1.get(ci)), "ORF1_aa": orf1[ci]["aa"] if orf1.get(ci) else 0,
                        "ORF1_any": ci in orf1_any, "ORF1_any_aa": orf1_any.get(ci, 0),
                        **{k: cs.get(f"c{ci}", {}).get(k, "") for k in sites},
                        **{f"{k}_kept": cs.get(f"c{ci}", {}).get(k, "") == site_ref[k] for k in sites},
                        "max_3prime_identity": match3.get(ci, (np.nan, ""))[0],
                        "3prime_partner_families": match3.get(ci, (np.nan, ""))[1], "_seq": c["seq"]})
        summ.append({"genome": gname, f"fam{ENGINE_FAMILY}_copies": len(eng),
                     "partner_copies_148_164_1222": len(part), "ORF1_any": len(orf1_any),
                     "RT_EN_same_ORF": len(rten),
                     "3prime_match_148_164_1222": len(match3)})
        print(f"  {gname}: {len(eng)} fam_{ENGINE_FAMILY} copies, {len(orf1_any)} with ORF1, {len(rten)} RT+EN in one ORF, "
              f"{len(match3)} with a 3' match")

    t = pd.DataFrame(summ)
    p = pd.DataFrame(per)
    if p.empty:
        raise SystemExit("No fam_1058 copies found in any genome.")
    comp = orf_completeness({k: o["protein"] for k, o in pool.items()},
                            {k: not o["runs_to_end"] for k, o in pool.items()}, "pan", act_prot)
    p = p.join(comp, on="_key")
    p["YxDD_in_RT_ORF"] = p._key.map(lambda k: bool(re.search("Y.DD", pool[k]["protein"])) if k in pool else False)
    p["ORF_status"] = p.ORF_status.fillna("no RT+EN ORF")
    p["ORF_complete"] = p.ORF_complete.fillna(False).astype(bool)
    p["two_ORFs"] = p.RT_EN_same_ORF & p.has_ORF1
    p["RT_EN_ORF_aa"] = p._key.map(lambda k: pool[k]["aa"] if k in pool else 0)
    p["ORF2_full_length"] = p.RT_EN_ORF_aa >= ENGINE_ORF2_MIN_FRAC * act_len
    p["potentially_active"] = p.RT_EN_same_ORF & p.three_prime_match & \
        (p.ORF_complete | (not ENGINE_REQUIRE_COMPLETE_ORF)) & (p.YxDD_in_RT_ORF | (not ENGINE_REQUIRE_YXDD)) & \
        (p.has_ORF1 | (not ENGINE_REQUIRE_ORF1)) & p.ORF2_full_length
    cnt = lambda mask: t.genome.map(p[mask].groupby("genome").size()).fillna(0).astype(int)
    t["RT_EN_two_ORFs"] = cnt(p.two_ORFs)
    t["RT_EN_complete_ORF"] = cnt(p.ORF_complete)
    t["RT_EN_YxDD"] = cnt(p.RT_EN_same_ORF & p.YxDD_in_RT_ORF)
    t["RT_EN_3prime_complete_ORF"] = cnt(p.RT_EN_same_ORF & p.three_prime_match & p.ORF_complete)
    t[f"longest_ORF_{act_len}aa"] = cnt(p.longest_ORF_eq_active)
    t[f"longest_ORF_{act_len}aa_RT_EN_3prime"] = cnt(p.longest_ORF_eq_active & p.RT_EN_same_ORF & p.three_prime_match)
    t["potentially_active"] = cnt(p.potentially_active)
    t["copies_ge99pct_to_active"] = cnt(p.identity_to_active >= 99)
    for k in sites:                                   # copies whose codon site is identical to the active copy
        t[f"{k}_kept"] = cnt(p[f"{k}_kept"])
    p["all_sites_kept"] = p[[f"{k}_kept" for k in sites]].all(axis=1)
    t["all_sites_kept"] = cnt(p.all_sites_kept)                 # copies keeping every codon site at once
    p["all_sites_ORF1_RT_EN"] = p.all_sites_kept & p.ORF1_any & p.RT_EN_same_ORF
    t["all_sites_ORF1_RT_EN"] = cnt(p.all_sites_ORF1_RT_EN)     # ... and ORF1 + RT/EN in one ORF in the same copy
    # Supp Table 5a: full-length copies and the two intact ORFs
    p["full_length_copy"] = p.active_coverage >= FULL_COPY_COV
    p["ORF1_intact"] = p.ORF1_any
    p["ORF2_intact"] = p.RT_EN_same_ORF & p.ORF2_full_length
    p["ORF1_ORF2_intact"] = p.ORF1_intact & p.ORF2_intact
    t["full_length_copies"] = cnt(p.full_length_copy)
    t["ORF1_intact"] = cnt(p.ORF1_intact)
    t["ORF2_intact"] = cnt(p.ORF2_intact)
    t["ORF1_ORF2_intact"] = cnt(p.ORF1_ORF2_intact)

    t.to_csv(os.path.join(OUT_DIR, "fam1058_engines_per_genome.tsv"), sep="\t", index=False)
    p.drop(columns=["_key", "_seq"]).to_csv(os.path.join(OUT_DIR, "fam1058_engines_copies.tsv"), sep="\t", index=False)
    write_fasta(os.path.join(OUT_DIR, "fam1058_potentially_active.fa"),
                [(f"{g}|{c}|{n}bp|id_to_active={i}", sq) for g, c, n, i, sq in
                 p.loc[p.potentially_active, ["genome", "copy", "length", "identity_to_active", "_seq"]].to_numpy()])
    shutil.rmtree(TMP, ignore_errors=True)
    print("\n" + t.to_string(index=False))
    print(f"\nWrote {OUT_DIR}")


if __name__ == "__main__":
    main()
