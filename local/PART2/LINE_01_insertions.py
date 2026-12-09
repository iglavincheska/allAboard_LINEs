#!/usr/bin/env python3
"""
LINE_01_insertions.py
------------------------------
Sequence analysis of the unique new TE insertions of IPO323 WT (source tables for Fig 2, Supp Fig 4 and the
downstream LINE / MOTIF / RIP / RNA / GENE scripts).

Runs after LINE_00_insertion_fasta.py. Input = the UNIQUE new TE insertions of IPO323 WT
(local/out/LINEs/fasta/LINE00_IPO323_WT_TE_unique.fa: populations + single colonies, TE gains (INS/DUP) that pass
the novelty, read-support and frequency filters of TE_00_inputs.py; calls of a population and its single colony,
or of different replicates, within 10 bp (TE_01 SAME_SITE_BP) = one insertion; one sequence per insertion:
pbsv ALT (per-sample or joint VCF) > TrEMOLO > reference DUP segment, population first) and the unique-insertion
table of TE_01_SV_TE.py (local/out/TE/05.T27_TE_unique_IPO323_WT.tsv: samples, pop / SC).
Annotated family = family of the unique insertion in TE_01 / LINE_00 (most frequent family among its calls).

1. Alignment of every insertion to the consensus of its annotated family (blastn, both strands, all HSPs):
     frac_consensus_covered : part of the consensus covered by the insertion (HSPs merged)
     frac_insertion_covered : part of the insertion explained by the consensus
     cons_start / cons_end  : first / last consensus base covered (consensus orientation, 5' -> 3')
   Class: an end is truncated only if >= TRUNC_FRAC (5%) of the consensus length is missing at that end:
     full-length / 5'-truncated / 3'-truncated / both ends truncated / no hit (no HSP to the annotated consensus).
   The strand of this alignment orients every insertion in the TE (sense) orientation used below (no hit: strand
   of the best library hit). Insertions whose best library hit is another family are listed in the log.
2. All-vs-all similarity (all families): sense-oriented, blastn; pair identity = best HSP, coverage = HSP length /
   shorter sequence. Identity matrix (pairs with coverage >= MIN_COV; others empty); UPGMA tree on
   d = 1 - identity/100 x coverage (Fig 2).
3. Sequence groups: average-linkage clusters of all insertions (fam_1058 included; GROUP_EXCLUDE empty) with mean
   pairwise identity >= GROUP_IDENTITY (99%). Pairs whose best HSP covers < GROUP_MIN_COV (80%) of the SHORTER
   sequence count as unrelated (distance 1), so a short shared stretch cannot join two copies, while a truncated
   copy still joins the full-length copies it is part of. Groups are numbered by size (G1 = largest; the labels
   change when the insertion set changes); one-member clusters = "singleton". Per group: size, families,
   truncation classes, pop / SC, replicates, within-group median / min identity (pairs with coverage >= MIN_COV).
4. Replicate activity: per group the number of unique insertions in R1/R2/R3 (pop + SC), number of replicates in
   which the group is active (1 / 2 / all 3), insertions found in > 1 replicate.
5. Consensus per group: MAFFT alignment of the members (sense); majority base per column; columns kept if
   >= CONS_MIN_FRAC of the members spanning them have a base (truncated copies don't vote).
6. Parent matches of each group CONSENSUS (5; PARENT_USE_CONSENSUS; not grouped / no consensus: the longest
   pbsv insertion): parental loci (megablast; HSPs within LOCUS_MERGE bp joined) with identity >= MATCH_IDENTITY
   (99%) over >= MIN_MATCH_BP, full-length (>= FULL_QCOV of the representative), full-length 100%; every locus
   with the overlapping annotated parental copy (Earl Grey GFF) and the fraction of that copy covered.
7. Longest ORF of every insertion (ATG..stop and stop-to-stop, 6 frames of the sense sequence) and the RT (Pfam
   RVT_1) / EN (ERT) domains in its longest ATG ORF (hmmsearch).
8. 3' end shared with fam_1058: the fam_1058 representative (= the transposed, active copy: longest pbsv insertion
   of the group(s) containing fam_1058 insertions) vs every other group's consensus (blastn, all HSPs).
   8b. control: the shared 3' stretches blasted against the whole parent assembly; hits assigned to the annotated
   TE they overlap — are they confined to fam 148/164/1222/1058?
   8c. the whole consensus of every passenger group blasted against the parent assembly; hits classed by the
   overlapping TE: passenger (fam 148/164/1222) / pilot (fam_1058) / other TE / no TE annotation (Supp Fig 4g).
9. Structure of the transposed fam_1058 copy: sense ATG ORFs, RT / EN domains, CCHC / YxDD motifs, shared 3' tail,
   UTRs.

Outputs (local/out/LINEs/; reader in brackets):
  05.LINEs.1_identity_matrix.tsv               2    [Fig2, LINE_02, TE_SIM_01]
  05.LINEs.1_UPGMA.nwk                         2    [Fig2]
  05.LINEs.1_sequence_groups.tsv               3    [Fig2]
  05.LINEs.1_insertion_groups.tsv              3    [Fig2, LINE_02, GENE_04, MOTIF_01]
  05.LINEs.1_group_replicate_activity.tsv      4    [LINE_02]
  05.LINEs.1_group_consensus.fa                5    [MOTIF_01, MOTIF_10, RIP_01, RIP_02]
  05.LINEs.1_representative_parent_matches.tsv 6    [LINE_02]
  05.LINEs.1_representative_parent_loci.tsv    6    [SuppFig4]
  05.LINEs.1_longest_ORF_per_insertion.tsv     7    [LINE_02, SuppFig4]
  05.LINEs.1_3prime_fam1058_representative.fa  8    [RNA_02, LINE_03]
  05.LINEs.1_3prime_vs_fam1058_hsps.tsv        8    [Fig2]
  05.LINEs.1_3prime_control_genome_hits.tsv    8b   [SuppFig4]
  05.LINEs.1_passenger_genome_hits.tsv         8c   [SuppFig4, SuppTables]
  05.LINEs.1_group_consensus_vs_library.tsv    8d   [SuppTables]
  05.LINEs.1_engine_structure.tsv              9    [Fig2]
Section summaries are printed to the log. No figures (all figures are made in figures/).
The parental fam_1058 engine search (old sections 8/9) is LINE_03_fam1058_engines_parents.py; the active copy vs
parental copies (old section 11) is LINE_04 / LINE_05. Full previous version: LINE_01_insertions.py.bak_full.
Requires blastn/makeblastdb, mafft, hmmsearch on PATH.
"""

import os
import re
import subprocess
import tempfile

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage, to_tree
from scipy.spatial.distance import squareform

LINE = "IPO323_WT"
CONDITION = "18C"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
FASTA_DIR = os.path.join(LOCAL_OUT, "LINEs", "fasta")
IN_FASTA = os.path.join(FASTA_DIR, f"LINE00_{LINE}_TE_unique.fa")
TABLE_DIR = os.path.join(LOCAL_OUT, "TE")
UNIQUE_TABLE = os.path.join(TABLE_DIR, f"05.T27_TE_unique_{LINE}.tsv")   # all samples of each insertion
TE_LIBRARY = f"{WP2}/data/01_annotations/ZymTri_2023.manCurTE.v1_0.fasta"
PARENT_FASTA = f"{WP2}/data/00_genomes/post_evol_assemblies/ragtag/IPO323_WT_parent.clean.fasta"
PARENT_GFF = (f"{WP2}/data/01_annotations/new_parent_assemblies/"
              "IPO323_WT_parent.renamed.clean.filteredRepeats.gff")
OUT_DIR = os.path.join(LOCAL_OUT, "LINEs")
os.makedirs(OUT_DIR, exist_ok=True)

MAX_EVALUE = 1e-10
TRUNC_FRAC = 0.05         # 1: an end counts as truncated if >= this fraction of the consensus is missing there
MIN_COV = 0.5             # 2/3: identity matrix / within-group identity: pairs aligned over < this fraction of the
#                           shorter sequence are left empty
GROUP_MIN_COV = 0.8       # 3: sequence groups use only pairs whose best HSP covers >= this fraction of the shorter one
GROUP_IDENTITY = 99       # 3: sequence groups = average-linkage clusters with mean pairwise identity >= this (%)
GROUP_EXCLUDE = []        # 3: families not grouped (shown as "not grouped"); [] = everything, fam_1058 included
CONS_MIN_FRAC = 0.5       # 5: consensus column kept if >= this fraction of the members spanning it have a base
MAFFT = "mafft"           # 5: MAFFT executable
MAFFT_THREADS = 1         # 5: >1 thread makes MAFFT non-deterministic (consensus changes between runs)
PARENT_USE_CONSENSUS = True   # 6: search the parent with the group CONSENSUS (5) instead of the longest insertion
MATCH_IDENTITY = 99       # 6: parent matches with identity >= this (%)
FULL_QCOV = 0.95          # 6: a match covering >= this fraction of the representative = full-length
MIN_MATCH_BP = 100        # 6: shortest match counted (identity >= MATCH_IDENTITY, any length)
LOCUS_MERGE = 500         # 6: HSPs on the same chromosome/strand closer than this = one parental locus
DOMAIN_HMMS = {"RT (RVT_1)": f"{WP2}/RVT_1.hmm",      # 7/9: Pfam PF00078, reverse transcriptase
               "EN (ERT)": f"{WP2}/ERT.hmm"}          #      endonuclease-reverse transcriptase model
HMM_USE_GA_CUTOFF = True  # 7/9: Pfam gathering cutoff (--cut_ga) if the HMM has a GA line; else -E below
HMM_EVALUE = 1e-5
ENGINE_FAMILY = "1058"    # 8: autonomous family; group representatives are aligned to its representative
END_TOL_3P = 50           # 8/9: a shared stretch ending within this many bp of a 3' end "reaches" that 3' end
N_REP_GROUPS_3P = None    # 8: groups aligned to fam_1058 (None = all groups)
CONTROL_MIN_BP = 50       # 8b: genome-wide hits of the shared 3' stretch shorter than this are ignored
CONTROL_FAMILIES = ["148", "164", "1222", "1058"]   # 8b: families expected to carry the shared 3' stretch
PASSENGER_FAMILIES = ["148", "164", "1222"]   # 8c: non-autonomous passenger families (pilot = ENGINE_FAMILY)
ENGINE_MAP_MIN_ORF_AA = 100   # 9: sense-strand ATG ORFs at least this long are listed (ORF1, ORF2, ...)
ENGINE_MAP_EXTRA_HMMS = {}    # 9: optional extra domain HMMs, e.g. {"RNase H": f"{WP2}/RNase_H.hmm"}
ENGINE_MAP_MOTIFS = {"CCHC knuckle": r"C..C....H....C", "YxDD": r"Y.DD"}   # 9: protein motifs
#                               (CCHC searched in ORFs without RT; YxDD only inside the RT domain)
BLAST_COLS = ["qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "qlen", "slen",
              "evalue", "bitscore", "sstrand"]
STOPS = {"TAA", "TAG", "TGA"}
CODON = {a + b + c: aa for (a, b, c), aa in zip(
    [(x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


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
    m = re.search(r"fam(?:ily)?_(\d+)(?!\d)", str(name), re.I)   # GFF names are upper case (ZYMTRI_2023_FAMILY_148)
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


def blast(query, subject, out, evalue=None):
    subprocess.run(["blastn", "-task", "blastn", "-query", query, "-subject", subject,
                    "-evalue", str(MAX_EVALUE if evalue is None else evalue),
                    "-dust", "no", "-outfmt", "6 " + " ".join(BLAST_COLS), "-out", out], check=True)
    if os.path.getsize(out) == 0:
        return pd.DataFrame(columns=BLAST_COLS)
    return pd.read_csv(out, sep="\t", names=BLAST_COLS, dtype={"qseqid": str, "sseqid": str})


def revcomp(x):
    return x.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def orf_protein(seq, strand, start, n_aa):
    if not n_aa or pd.isna(start):
        return ""
    x = seq if strand == "sense" else revcomp(seq)
    nt = x[int(start) - 1:int(start) - 1 + 3 * int(n_aa)]
    return "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))


def longest_orfs(seq):
    best_atg = (0, None, None, None, False)      # (aa, strand, frame, start_nt, open_end)
    best_open = (0, None, None, None)
    for strand, x in (("sense", seq), ("antisense", revcomp(seq))):
        L = len(x)
        for fr in range(3):
            cod = [x[i:i + 3] for i in range(fr, L - 2, 3)]
            run_start, atg_pos = 0, None
            for ci, c in enumerate(cod + ["TAA"]):          # sentinel stop closes the last stretch
                last = ci == len(cod)
                if c in STOPS:
                    n_open = ci - run_start
                    if n_open > best_open[0]:
                        best_open = (n_open, strand, fr + 1, fr + 3 * run_start + 1)
                    if atg_pos is not None and ci - atg_pos > best_atg[0]:
                        best_atg = (ci - atg_pos, strand, fr + 1, fr + 3 * atg_pos + 1, last)
                    run_start, atg_pos = ci + 1, None
                elif c == "ATG" and atg_pos is None:
                    atg_pos = ci
    return best_atg, best_open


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


tmp = tempfile.mkdtemp(prefix="lines1_")

# ---------------------------------------------------------------------------
# input
# ---------------------------------------------------------------------------
rows = []
for h, s in read_fasta(IN_FASTA):
    f = h.split("|")   # cluster<N>|family|sample|chrom:pos|svid|caller|src=...|len=...
    rows.append({"id": f[0], "annotated_family": f[1], "fam": fam_of(f[1]), "rep_sample": f[2], "locus": f[3],
                 "svid": f[4], "caller": f[5], "seq_source": f[6].replace("src=", ""), "length": len(s), "seq": s})
ins = pd.DataFrame(rows)
if ins.id.duplicated().any():
    raise SystemExit(f"{IN_FASTA}: duplicated IDs — not the unique-insertion FASTA")
ins["cluster"] = ins.id.str.replace("cluster", "", regex=False).astype(int)
if os.path.exists(UNIQUE_TABLE):
    u = pd.read_csv(UNIQUE_TABLE, sep="\t")[["cluster", "found_in", "samples"]]
    ins = ins.merge(u, on="cluster", how="left")
ins["samples"] = ins.get("samples", ins.rep_sample).fillna(ins.rep_sample).astype(str)
bad = ins[~ins.samples.map(lambda x: all(f"_{CONDITION}_" in s_ for s_ in x.split(",")))]
if len(bad):
    print(f"  WARNING: {len(bad)} insertions with samples outside {CONDITION} removed: {bad.id.tolist()[:5]}")
    ins = ins.drop(bad.index).reset_index(drop=True)
ins["family_label"] = np.where(ins.fam != "", "fam_" + ins.fam, ins.annotated_family)
print(f"{len(ins)} unique insertions ({CONDITION})")

# ---------------------------------------------------------------------------
# 1. alignment to the consensus of the annotated family (class, sense strand)
# ---------------------------------------------------------------------------
lib = {h.split()[0]: s for h, s in read_fasta(TE_LIBRARY)}
cons_of_fam = {}
for name in lib:
    f = fam_of(name)
    if f and f not in cons_of_fam:
        cons_of_fam[f] = name
q = os.path.join(tmp, "ins.fa")
write_fasta(q, list(zip(ins.id, ins.seq)))

# best hit in the whole library (for the family-mismatch flag)
allhits = blast(q, TE_LIBRARY, os.path.join(tmp, "lib.tsv"))
best_lib = allhits.groupby(["qseqid", "sseqid"]).bitscore.sum().reset_index() \
                  .sort_values("bitscore", ascending=False).drop_duplicates("qseqid").set_index("qseqid").sseqid

out = []
for r in ins.itertuples():
    cname = cons_of_fam.get(r.fam)
    rec = {"id": r.id, "family_label": r.family_label, "length": r.length, "found_in": getattr(r, "found_in", ""),
           "seq_source": r.seq_source, "consensus": cname or "", "consensus_len": len(lib[cname]) if cname else np.nan,
           "best_lib_hit": best_lib.get(r.id, ""), "best_lib_family_differs": False}
    rec["best_lib_family_differs"] = bool(rec["best_lib_hit"]) and fam_of(rec["best_lib_hit"]) != r.fam
    h = allhits[(allhits.qseqid == r.id) & (allhits.sseqid == cname)] if cname else allhits.iloc[0:0]
    if h.empty:
        rec.update({"class": "no hit", "frac_consensus_covered": 0.0, "frac_insertion_covered": 0.0,
                    "cons_start": np.nan, "cons_end": np.nan, "identity": np.nan, "strand_vs_genome": "?"})
    else:
        strand = h.groupby("sstrand").bitscore.sum().idxmax()      # main orientation
        h = h[h.sstrand == strand]
        s0, s1 = np.minimum(h.sstart, h.send), np.maximum(h.sstart, h.send)
        L = rec["consensus_len"]
        fc = merged_len(zip(s0, s1)) / L
        cs, ce = int(s0.min()), int(s1.max())
        t5 = (cs - 1) >= TRUNC_FRAC * L          # missing at the 5' end
        t3 = (L - ce) >= TRUNC_FRAC * L          # missing at the 3' end
        cls = ("both ends truncated" if t5 and t3 else "5'-truncated" if t5 else "3'-truncated" if t3
               else "full-length")
        rec.update({"missing_5prime_bp": cs - 1, "missing_3prime_bp": int(L - ce)})
        rec.update({"class": cls, "frac_consensus_covered": round(fc, 3),
                    "frac_insertion_covered": round(merged_len(zip(h.qstart, h.qend)) / r.length, 3),
                    "cons_start": cs, "cons_end": ce, "identity": round(np.average(h.pident, weights=h.length), 2),
                    "strand_vs_genome": "+" if strand == "plus" else "-"})
    out.append(rec)
al = pd.DataFrame(out)

print(f"\n1. insertions vs the consensus of the annotated family (an end is truncated if >= {TRUNC_FRAC:.0%} of the "
      f"consensus is missing there):\n{al.groupby('family_label')['class'].value_counts().unstack(fill_value=0).to_string()}")
diff = al[al.best_lib_family_differs]
if len(diff):
    print(f"\n  {len(diff)} insertions whose best library hit is another family than annotated:\n"
          f"{diff[['id', 'family_label', 'length', 'best_lib_hit', 'class', 'frac_consensus_covered']].to_string(index=False)}")

# sense orientation (strand of the consensus alignment, else of the best library hit) and replicates
lib_strand = allhits.sort_values("bitscore", ascending=False).drop_duplicates("qseqid").set_index("qseqid").sstrand
sim = ins.merge(al[["id", "class", "strand_vs_genome"]], on="id")
sim["strand"] = [st if st in "+-" and st != "" else ("-" if lib_strand.get(i) == "minus" else "+")
                 for i, st in zip(sim.id, sim.strand_vs_genome)]
sim["seq_or"] = [revcomp(x) if st == "-" else x for x, st in zip(sim.seq, sim.strand)]
write_fasta(os.path.join(OUT_DIR, "05.LINEs.1_oriented.fa"), list(zip(sim.id, sim.seq_or)))
sim["found_in"] = sim.get("found_in", pd.Series("?", index=sim.index)).fillna("?")
reps_ = sim.samples.map(lambda x: sorted(set(re.findall(r"_(R\d+)(?=_|,|$)", x))))
sim["replicate"] = [r_[0] if len(r_) == 1 else (">1 replicate" if r_ else "?") for r_ in reps_]
sim["rep_set"] = [",".join(r_) for r_ in reps_]        # all replicates (pop + SC) carrying the insertion

# ---------------------------------------------------------------------------
# 2. all-vs-all similarity of the insertions: identity matrix + UPGMA tree
# ---------------------------------------------------------------------------
n = len(sim)
if n >= 2:
    qo = os.path.join(tmp, "or.fa")
    write_fasta(qo, list(zip(sim.id, sim.seq_or)))
    subprocess.run(["makeblastdb", "-in", qo, "-dbtype", "nucl"], check=True, stdout=subprocess.DEVNULL)
    out_aa = os.path.join(tmp, "aa.tsv")
    subprocess.run(["blastn", "-task", "blastn", "-query", qo, "-db", qo, "-evalue", str(MAX_EVALUE), "-dust", "no",
                    "-max_target_seqs", str(n + 10), "-outfmt", "6 " + " ".join(BLAST_COLS), "-out", out_aa],
                   check=True)
    aa = pd.read_csv(out_aa, sep="\t", names=BLAST_COLS, dtype={"qseqid": str, "sseqid": str}) \
        if os.path.getsize(out_aa) else pd.DataFrame(columns=BLAST_COLS)
    aa = aa[aa.qseqid != aa.sseqid].sort_values("bitscore", ascending=False)
    aa["pair"] = [tuple(sorted(x)) for x in zip(aa.qseqid, aa.sseqid)]
    aa = aa.drop_duplicates("pair")
    aa["coverage"] = (aa.length / np.minimum(aa.qlen, aa.slen)).clip(upper=1)
    aa["distance"] = 1 - aa.pident / 100 * aa.coverage
    aa.drop(columns="pair").to_csv(os.path.join(OUT_DIR, "05.LINEs.1_pairs.tsv"), sep="\t", index=False)
    ids = sim.id.tolist()
    ix = {k: i for i, k in enumerate(ids)}
    D = np.ones((n, n))
    I_ = np.full((n, n), np.nan)
    I_grp = np.full((n, n), np.nan)        # identity of pairs used for the sequence groups (coverage >= GROUP_MIN_COV)
    np.fill_diagonal(D, 0)
    np.fill_diagonal(I_, 100)
    np.fill_diagonal(I_grp, 100)
    for a, b, d_, p_, c_ in zip(aa.qseqid, aa.sseqid, aa.distance, aa.pident, aa.coverage):
        D[ix[a], ix[b]] = D[ix[b], ix[a]] = d_
        if c_ >= MIN_COV:
            I_[ix[a], ix[b]] = I_[ix[b], ix[a]] = p_
        if c_ >= GROUP_MIN_COV:
            I_grp[ix[a], ix[b]] = I_grp[ix[b], ix[a]] = p_
    pd.DataFrame(I_, index=ids, columns=ids).round(2).to_csv(
        os.path.join(OUT_DIR, "05.LINEs.1_identity_matrix.tsv"), sep="\t")
    Z = linkage(squareform(D, checks=False), method="average")

    def newick(node, names):
        def rec(nd, parent_h):
            h = nd.dist / 2
            if nd.is_leaf():
                return f"{names[nd.id]}:{parent_h:.5f}"
            return f"({rec(nd.left, h)},{rec(nd.right, h)}):{parent_h - h:.5f}"
        h0 = node.dist / 2
        return f"({rec(node.left, h0)},{rec(node.right, h0)});"
    leaf = [re.sub(r"[^\w.-]+", "_", f"{i}_{f}") for i, f in zip(sim.id, sim.family_label)]
    with open(os.path.join(OUT_DIR, "05.LINEs.1_UPGMA.nwk"), "w") as fh:
        fh.write(newick(to_tree(Z), leaf) + "\n")

    # -----------------------------------------------------------------------
    # 3. sequence groups (mean pairwise identity >= GROUP_IDENTITY over pairs with coverage >= GROUP_MIN_COV;
    #    GROUP_EXCLUDE not grouped); per group: size, families, classes, within-group identity
    # -----------------------------------------------------------------------
    gmask = ~sim.fam.isin(GROUP_EXCLUDE).to_numpy()
    gi = np.where(gmask)[0]
    sim["seq_group"] = ["not grouped (" + fl + ")" for fl in sim.family_label]
    if len(gi) >= 2:
        Dg = np.where(np.isnan(I_grp), 1.0, 1 - I_grp / 100)[np.ix_(gi, gi)]
        np.fill_diagonal(Dg, 0)
        raw = fcluster(linkage(squareform(Dg, checks=False), method="average"),
                       t=1 - GROUP_IDENTITY / 100, criterion="distance")
        sz = pd.Series(raw).value_counts()
        rk = {g_: i + 1 for i, g_ in enumerate(sz.index)}
        sim.loc[sim.index[gi], "seq_group"] = [f"G{rk[g_]}" if sz[g_] > 1 else "singleton" for g_ in raw]
    elif len(gi) == 1:
        sim.loc[sim.index[gi], "seq_group"] = "singleton"
    grows = []
    for g_, d in sim[sim.seq_group.str.match(r"G\d+$")].groupby("seq_group"):
        k = d.index.to_numpy()
        sub = I_[np.ix_(k, k)][np.triu_indices(len(k), 1)]
        grows.append({"seq_group": g_, "n": len(d), "pct_of_grouped": round(100 * len(d) / max(len(gi), 1), 1),
                      "families": "; ".join(f"{f} ({c})" for f, c in d.family_label.value_counts().items()),
                      "classes": "; ".join(f"{c} ({v})" for c, v in d["class"].value_counts().items()),
                      "pop": int((d.found_in == "pop").sum()), "SC": int((d.found_in == "SC").sum()),
                      "pop_and_SC": int((d.found_in == "pop + SC").sum()),
                      **{r_: int((d.replicate == r_).sum()) for r_ in ["R1", "R2", "R3", ">1 replicate"]},
                      "within_median_identity": round(float(np.nanmedian(sub)), 3) if np.isfinite(sub).any() else np.nan,
                      "within_min_identity": round(float(np.nanmin(sub)), 3) if np.isfinite(sub).any() else np.nan,
                      "within_pairs_below_MIN_COV": int(np.isnan(sub).sum()),
                      "length_min": int(d.length.min()), "length_median": int(d.length.median()),
                      "length_max": int(d.length.max()), "insertions": ",".join(d.id)})
    groups = pd.DataFrame(grows)
    if len(groups):
        groups = groups.assign(o=groups.seq_group.str[1:].astype(int)).sort_values("o").drop(columns="o")
        groups["cum_pct"] = groups.pct_of_grouped.cumsum().round(1)
    groups.to_csv(os.path.join(OUT_DIR, "05.LINEs.1_sequence_groups.tsv"), sep="\t", index=False)
    sim[["id", "family_label", "class", "found_in", "replicate", "length", "strand", "seq_group"]].to_csv(
        os.path.join(OUT_DIR, "05.LINEs.1_insertion_groups.tsv"), sep="\t", index=False)
    print(f"\n3. sequence groups (mean identity >= {GROUP_IDENTITY}%, pairs with coverage >= {GROUP_MIN_COV:.0%}, "
          f"{len(gi)} insertions, "
          f"fam {GROUP_EXCLUDE} not grouped): {len(groups)} groups, "
          f"{int((sim.seq_group == 'singleton').sum())} singletons")
    if len(groups):
        print(groups[["seq_group", "n", "pct_of_grouped", "cum_pct", "within_median_identity",
                      "within_min_identity", "families", "classes"]].to_string(index=False))

    # -----------------------------------------------------------------------
    # 4. replicate activity per group: in how many independent replicates did each group insert?
    #     count = number of unique insertions of the group present in a replicate (pop or SC of that replicate);
    #     an insertion found in >1 replicate is counted in each (and flagged: independent lines should not
    #     share an insertion -> parent-filter miss or hotspot)
    # -----------------------------------------------------------------------
    REPS = ["R1", "R2", "R3"]
    act_keys = (groups.seq_group.tolist() if len(groups) else []) + \
        sorted(g_ for g_ in sim.seq_group.unique() if str(g_).startswith("not grouped"))
    arows = []
    for g_ in act_keys:
        d = sim[sim.seq_group == g_]
        sets = d.rep_set.str.split(",")
        cnt = {r_: int(sets.map(lambda x, r_=r_: r_ in x).sum()) for r_ in REPS}
        act = [r_ for r_ in REPS if cnt[r_] > 0]
        arows.append({"seq_group": g_, "n": len(d), **cnt, "n_replicates_active": len(act),
                      "replicates_active": ",".join(act),
                      "activity": ("all 3 replicates" if len(act) == 3 else
                                   f"2 replicates ({','.join(act)})" if len(act) == 2 else
                                   f"1 replicate ({act[0]})" if act else "none"),
                      "insertions_in_gt1_replicate": int((sets.map(len) > 1).sum())})
    sing = sim[sim.seq_group == "singleton"]
    if len(sing):
        ss = sing.rep_set.str.split(",")
        arows.append({"seq_group": "singletons", "n": len(sing),
                      **{r_: int(ss.map(lambda x, r_=r_: r_ in x).sum()) for r_ in REPS},
                      "n_replicates_active": np.nan, "replicates_active": "", "activity": "(each singleton = 1 insertion)",
                      "insertions_in_gt1_replicate": int((ss.map(len) > 1).sum())})
    act_tab = pd.DataFrame(arows)
    act_tab.to_csv(os.path.join(OUT_DIR, "05.LINEs.1_group_replicate_activity.tsv"), sep="\t", index=False)
    print(f"\n4. replicate activity of the sequence groups (insertions per replicate; pop + SC):\n"
          f"{act_tab.to_string(index=False)}")
    if len(act_tab):
        multi = act_tab[act_tab.n_replicates_active >= 2]
        print(f"  groups active in >1 replicate: {multi.seq_group.tolist()}; "
              f"in 1 replicate only: {act_tab[act_tab.n_replicates_active == 1].seq_group.tolist()}")

    # -----------------------------------------------------------------------
    # 5. consensus per group: MAFFT alignment of the sense-oriented members; majority base per column; a column
    #    is kept if >= CONS_MIN_FRAC of the members spanning it have a base (5'-truncated copies don't vote)
    # -----------------------------------------------------------------------
    have_mafft = subprocess.run(["which", MAFFT], capture_output=True).returncode == 0
    group_consensus = {}      # group -> consensus sequence (used in 6 and 8)
    eng_g = sorted(set(sim.loc[sim.fam == ENGINE_FAMILY, "seq_group"]) & set(groups.seq_group if len(groups) else []))
    aln_groups = list(dict.fromkeys((groups.seq_group.tolist() if len(groups) else []) + eng_g))   # all groups
    if not have_mafft:
        print(f"  WARNING: {MAFFT} not on PATH — group consensus skipped")
    elif aln_groups:
        def mafft_align(recs, tag, mode=("--auto",)):
            fin = os.path.join(tmp, f"mafft_{tag}.fa")
            write_fasta(fin, recs)
            outp = subprocess.run([MAFFT, *mode, "--thread", str(MAFFT_THREADS), "--quiet", fin],
                                  capture_output=True, text=True, check=True).stdout
            aln, nm = {}, None
            for line in outp.splitlines():
                if line.startswith(">"):
                    nm = line[1:].split()[0]
                    aln[nm] = []
                elif nm:
                    aln[nm].append(line.strip().upper())
            return {k: "".join(v) for k, v in aln.items()}

        def consensus(aln):
            seqs_ = list(aln.values())
            L_ = len(seqs_[0])
            span = []
            for x in seqs_:
                nz = [i for i, ch_ in enumerate(x) if ch_ != "-"]
                span.append((nz[0], nz[-1]) if nz else (L_, -1))
            cons, keep = [], []
            for i in range(L_):
                spanning = [x[i] for x, (a_, b_) in zip(seqs_, span) if a_ <= i <= b_]
                bases = [b for b in spanning if b != "-"]
                if spanning and len(bases) >= CONS_MIN_FRAC * len(spanning):
                    cons.append(max("ACGT", key=bases.count) if bases else "N")
                    keep.append(i)
            return "".join(cons), keep, span

        cons_rows = []
        for g_ in aln_groups:
            d = sim[sim.seq_group == g_]
            if len(d) == 1:
                aln = {d.id.iloc[0]: d.seq_or.iloc[0]}
            else:
                aln = mafft_align(list(zip(d.id, d.seq_or)), g_)
            cs, _, _ = consensus(aln)
            fam_g = d.family_label.value_counts().index[0]
            cons_rows.append((f"{g_}_consensus|{fam_g}|n={len(d)}|{len(cs)}bp", cs))
            group_consensus[g_] = cs
            print(f"  5. {g_}: {len(d)} members aligned, consensus {len(cs)} bp")
        write_fasta(os.path.join(OUT_DIR, "05.LINEs.1_group_consensus.fa"), cons_rows)

# ---------------------------------------------------------------------------
# 6. parent matches of the group representatives
#    representative = the group CONSENSUS (5; PARENT_USE_CONSENSUS), else (no consensus / not grouped) the longest
#    insertion with a pbsv sequence (pbsv_ALT; else the longest). Searched in the parent assembly (megablast). HSPs
#    on the same chromosome/strand within LOCUS_MERGE bp = one parental locus; per locus: merged fraction of the
#    representative covered (qcov) and length-weighted identity.
#      n_loci_ge99       loci with identity >= MATCH_IDENTITY over >= MIN_MATCH_BP (any length)
#      n_full_ge99       ... and qcov >= FULL_QCOV (full-length match of the representative)
#      n_full_100        full-length and 100% identical
#    Loci are annotated with the overlapping parental TE copy (Earl Grey GFF) and the fraction of that copy
#    covered (1 = the whole parental copy is matched).
# ---------------------------------------------------------------------------
if n >= 1 and os.path.exists(PARENT_FASTA):
    def chrom_key(name):
        m_ = re.search(r"(chr_?\d+|\d+_RagTag|mt)", name, re.I)
        if not m_:
            return name
        k_ = m_.group(1).lower()
        return "chr_" + re.sub(r"\D", "", k_) if re.search(r"\d", k_) else k_

    rep_rows = []
    keys = (groups.seq_group.tolist() if n >= 2 and len(groups) else []) + \
        sorted(g_ for g_ in sim.seq_group.unique() if str(g_).startswith("not grouped"))
    for g_ in keys:
        d = sim[sim.seq_group == g_]
        d = d.assign(pb=d.seq_source.str.startswith("pbsv_ALT").astype(int)).sort_values(["pb", "length"],
                                                                                          ascending=False)
        r = d.iloc[0]
        gcons = globals().get("group_consensus", {})
        if PARENT_USE_CONSENSUS and g_ in gcons:
            # group consensus (MAFFT, majority base; 5) — sense orientation like the insertions
            rep_rows.append({"seq_group": g_, "group_n": len(d), "rep_id": f"{g_}_consensus",
                             "rep_family": d.family_label.value_counts().index[0],
                             "group_family": d.family_label.value_counts().index[0],
                             "rep_len": len(gcons[g_]), "rep_source": "consensus", "rep_class": "consensus",
                             "seq": gcons[g_]})
            continue
        rep_rows.append({"seq_group": g_, "group_n": len(d), "rep_id": r.id, "rep_family": r.family_label,
                         "group_family": d.family_label.value_counts().index[0],   # majority annotation
                         "rep_len": int(r.length), "rep_source": r.seq_source, "rep_class": r["class"],
                         "seq": r.seq_or})
    reps5 = pd.DataFrame(rep_rows)
    rep_fa = os.path.join(tmp, "group_representatives.fa")
    write_fasta(rep_fa, [(f"{i}|{g_.replace(' ', '_')}|{f}|{L}bp", x) for i, g_, f, L, x in
                         zip(reps5.rep_id, reps5.seq_group, reps5.rep_family, reps5.rep_len, reps5.seq)])
    genome = {}
    for h, x in read_fasta(PARENT_FASTA):
        genome[h.split()[0]] = x
    gen_fa = os.path.join(tmp, "parent.fa")
    write_fasta(gen_fa, list(genome.items()))
    subprocess.run(["makeblastdb", "-in", gen_fa, "-dbtype", "nucl"], check=True, stdout=subprocess.DEVNULL)
    out_g = os.path.join(tmp, "rep_parent.tsv")
    subprocess.run(["blastn", "-task", "megablast", "-query", rep_fa, "-db", gen_fa, "-evalue", str(MAX_EVALUE),
                    "-dust", "no", "-max_target_seqs", "1000", "-max_hsps", "1000", "-outfmt",
                    "6 " + " ".join(BLAST_COLS), "-out", out_g], check=True)
    gh = pd.read_csv(out_g, sep="\t", names=BLAST_COLS, dtype={"qseqid": str, "sseqid": str}) \
        if os.path.getsize(out_g) else pd.DataFrame(columns=BLAST_COLS)
    gh["rep_id"] = gh.qseqid.str.split("|").str[0]
    gh["s0"] = np.minimum(gh.sstart, gh.send) - 1
    gh["s1"] = np.maximum(gh.sstart, gh.send)

    gff = []
    if os.path.exists(PARENT_GFF):
        with open(PARENT_GFF) as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) >= 9:
                    at = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
                    gff.append((chrom_key(f[0]), int(f[3]) - 1, int(f[4]), f[6], at.get("Name", f[2])))
    gff = pd.DataFrame(gff, columns=["chrom", "start", "end", "strand", "name"])

    def parental_copy(chrom, a, b):
        d = gff[(gff.chrom == chrom_key(chrom)) & (gff.start < b) & (gff.end > a)] if len(gff) else gff
        if d.empty:
            return "", np.nan, np.nan
        ov = (np.minimum(d.end, b) - np.maximum(d.start, a)).clip(lower=0)
        r_ = d.loc[ov.idxmax()]
        same = gff[(gff.chrom == r_.chrom) & (gff.name == r_["name"]) & (gff.strand == r_.strand) &
                   (gff.start < b + 200) & (gff.end > a - 200)]          # fragments of the same copy
        c0, c1 = int(same.start.min()), int(same.end.max())
        return f"{r_['name']} {chrom}:{c0 + 1}-{c1}({r_.strand})", c1 - c0, round((min(b, c1) - max(a, c0)) / (c1 - c0), 3)

    loci_rows = []
    for rr_ in reps5.itertuples():
        h = gh[gh.rep_id == rr_.rep_id].sort_values(["sseqid", "sstrand", "s0"])
        for (chrom, strand), hh in h.groupby(["sseqid", "sstrand"]):
            cur = []
            for row in hh.itertuples():
                if cur and row.s0 - max(x.s1 for x in cur) > LOCUS_MERGE:
                    loci_rows.append((rr_, chrom, strand, cur))
                    cur = []
                cur.append(row)
            if cur:
                loci_rows.append((rr_, chrom, strand, cur))
    loci = []
    for rr_, chrom, strand, hs in loci_rows:
        qcov = merged_len([(x.qstart, x.qend) for x in hs]) / rr_.rep_len
        alen = sum(x.length for x in hs)
        ident = sum(x.pident * x.length for x in hs) / alen
        a, b = min(x.s0 for x in hs), max(x.s1 for x in hs)
        cp, cplen, cpfrac = parental_copy(chrom, a, b)
        loci.append({"seq_group": rr_.seq_group, "rep_id": rr_.rep_id, "rep_len": rr_.rep_len,
                     "parent_locus": f"{chrom}:{a + 1}-{b}", "strand": "+" if strand == "plus" else "-",
                     "aligned_bp": alen, "qcov": round(qcov, 3), "identity": round(ident, 3),
                     "full_length": qcov >= FULL_QCOV, "parent_copy": cp, "parent_copy_len": cplen,
                     "frac_parent_copy_covered": cpfrac,
                     "group_family": rr_.group_family,
                     "parent_copy_family": f"fam_{fam_of(cp)}" if fam_of(cp) else ("other TE" if cp else "not annotated"),
                     "family_match": (f"fam_{fam_of(cp)}" == rr_.group_family) if fam_of(cp) else np.nan})
    loci = pd.DataFrame(loci)
    if len(loci):
        loci = loci.sort_values(["seq_group", "full_length", "identity", "qcov"], ascending=[True, False, False, False])
    loci.to_csv(os.path.join(OUT_DIR, "05.LINEs.1_representative_parent_loci.tsv"), sep="\t", index=False)

    out5 = []
    for rr_ in reps5.itertuples():
        lo = loci[loci.rep_id == rr_.rep_id] if len(loci) else loci
        ge = lo[(lo.identity >= MATCH_IDENTITY) & (lo.aligned_bp >= MIN_MATCH_BP)] if len(lo) else lo
        full = ge[ge.full_length] if len(ge) else ge
        best = lo.iloc[0] if len(lo) else None
        out5.append({"seq_group": rr_.seq_group, "group_n": rr_.group_n, "rep_id": rr_.rep_id,
                     "rep_family": rr_.rep_family, "rep_len": rr_.rep_len, "rep_source": rr_.rep_source,
                     "rep_class": rr_.rep_class,
                     f"n_loci_ge{MATCH_IDENTITY:g}": len(ge), f"n_full_ge{MATCH_IDENTITY:g}": len(full),
                     "n_full_100": int((full.identity >= 100).sum()) if len(full) else 0,
                     "best_locus": best.parent_locus if best is not None else "",
                     "best_identity": best.identity if best is not None else np.nan,
                     "best_qcov": best.qcov if best is not None else np.nan,
                     "best_parent_copy": best.parent_copy if best is not None else "",
                     "best_frac_parent_copy_covered": best.frac_parent_copy_covered if best is not None else np.nan,
                     "group_family": rr_.group_family,
                     "best_parent_copy_family": best.parent_copy_family if best is not None else "",
                     "best_family_matches_group": best.family_match if best is not None else np.nan})
    res5 = pd.DataFrame(out5)
    res5.to_csv(os.path.join(OUT_DIR, "05.LINEs.1_representative_parent_matches.tsv"), sep="\t", index=False)
    print(f"\n6. parent matches of the group representatives (identity >= {MATCH_IDENTITY}%; any length = >= "
          f"{MIN_MATCH_BP} bp; full-length = >= {FULL_QCOV:.0%} of the representative):")
    print(res5.drop(columns=["rep_id", "best_parent_copy"]).to_string(index=False))

elif not os.path.exists(PARENT_FASTA):
    print(f"  WARNING: {PARENT_FASTA} not found — parent matches skipped")

# ---------------------------------------------------------------------------
# 7. longest ORF and protein domains of every insertion
#    The sense-oriented sequence (TE orientation, as in 2) is scanned in all 6 frames.
#      ATG ORF     : longest ATG ... stop (stop not counted; an ORF running into the sequence end counts, flagged)
#      open frame  : longest stretch without a stop codon (stop-to-stop; finds ORFs whose ATG is missing, e.g. in
#                    5'-truncated copies)
#    orf_strand: "sense" = same orientation as the TE consensus, "antisense" = reverse complement.
#    Domains: RT (Pfam RVT_1) and EN (ERT) in the longest ATG ORF, whatever its length (hmmsearch; Pfam GA
#    cutoff if the HMM has one, else E <= HMM_EVALUE).
# ---------------------------------------------------------------------------
orf_rows = []
for r in sim.itertuples():
    (aa_atg, st_a, fr_a, pos_a, open_a), (aa_open, st_o, fr_o, pos_o) = longest_orfs(r.seq_or)
    orf_rows.append({"id": r.id, "family_label": r.family_label,
                     "seq_group": getattr(r, "seq_group", ""),
                     "length": r.length, "longest_ORF_aa": aa_atg, "longest_ORF_nt": aa_atg * 3,
                     "ORF_strand": st_a, "ORF_frame": fr_a, "ORF_start": pos_a,
                     "ORF_runs_to_seq_end": open_a,
                     "frac_seq_in_ORF": round(3 * aa_atg / r.length, 3) if r.length else np.nan,
                     "longest_open_frame_aa": aa_open, "open_frame_strand": st_o, "open_frame_start": pos_o})
sim = sim.merge(pd.DataFrame(orf_rows).drop(columns=["family_label", "seq_group", "length"]), on="id", how="left")

sim["ORF_protein"] = [orf_protein(x, st, p_, n_) for x, st, p_, n_ in
                      zip(sim.seq_or, sim.ORF_strand, sim.ORF_start, sim.longest_ORF_aa)]
prot_fa = os.path.join(tmp, "longest_ORF_proteins.faa")
write_fasta(prot_fa, [(i, pr) for i, pr in zip(sim.id, sim.ORF_protein) if pr])
dom_names = list(DOMAIN_HMMS)
for dn_ in dom_names:
    sim[dn_] = False
    sim[dn_ + " score"] = np.nan
    sim[dn_ + " evalue"] = np.nan
have_hmmer = subprocess.run(["which", "hmmsearch"], capture_output=True).returncode == 0
if not have_hmmer:
    print("  WARNING: hmmsearch (HMMER) not on PATH — domain search skipped")
elif not (sim.ORF_protein != "").any():
    print("  NOTE: no ATG ORF in any insertion — domain search skipped")
else:
    for dn_, hmm in DOMAIN_HMMS.items():
        if not os.path.exists(hmm):
            print(f"  WARNING: {hmm} not found — {dn_} not searched")
            continue
        with open(hmm) as fh:
            has_ga = any(line.startswith("GA ") for line in fh)
        safe_dn = re.sub(r"[^A-Za-z0-9]+", "_", dn_).strip("_")
        tbl = os.path.join(tmp, f"hmmsearch_{safe_dn}.tblout")
        cut = ["--cut_ga"] if (HMM_USE_GA_CUTOFF and has_ga) else ["-E", str(HMM_EVALUE), "--domE", str(HMM_EVALUE)]
        if HMM_USE_GA_CUTOFF and not has_ga:
            print(f"  NOTE: {os.path.basename(hmm)} has no GA cutoff — using E <= {HMM_EVALUE}")
        subprocess.run(["hmmsearch", "--tblout", tbl, "--noali", "-o", os.devnull, *cut, hmm, prot_fa], check=True)
        hits = {}
        with open(tbl) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                f_ = line.split()
                hits[f_[0]] = (float(f_[4]), float(f_[5]))     # full-sequence E-value, score
        sim[dn_] = sim.id.isin(hits)
        sim[dn_ + " evalue"] = sim.id.map(lambda i: hits.get(i, (np.nan, np.nan))[0])
        sim[dn_ + " score"] = sim.id.map(lambda i: hits.get(i, (np.nan, np.nan))[1])
    print(f"\n7. domains in the longest ATG ORF ({int((sim.ORF_protein != '').sum())} of {len(sim)} insertions "
          f"have an ATG ORF): " + ", ".join(f"{dn_} {int(sim[dn_].sum())}" for dn_ in dom_names))

orf_cols = ["longest_ORF_aa", "longest_ORF_nt", "ORF_strand", "ORF_frame", "ORF_start", "ORF_runs_to_seq_end",
            "frac_seq_in_ORF", "longest_open_frame_aa", "open_frame_strand", "open_frame_start"] + \
    [c for dn_ in dom_names for c in (dn_, dn_ + " score", dn_ + " evalue")]
orfs = sim[["id", "family_label"] + (["seq_group"] if "seq_group" in sim.columns else []) +
           ["length", "class"] + orf_cols].copy()
orfs.to_csv(os.path.join(OUT_DIR, "05.LINEs.1_longest_ORF_per_insertion.tsv"), sep="\t", index=False)

# ---------------------------------------------------------------------------
# 8. 3' end shared with fam_1058: the group representatives vs the fam_1058 representative (= the transposed,
#    active copy: longest pbsv-derived insertion of the fam_1058 group)
#    group sequence = the group CONSENSUS (5; longest pbsv-derived insertion only if no consensus), sense-oriented.
#    blastn (both strands, all HSPs). Per group: where along the group representative and along fam_1058 the shared stretches lie,
#    identity, and whether the shared stretch reaches the 3' end of both (within END_TOL_3P bp).
# ---------------------------------------------------------------------------
def pick_rep(d):
    d = d.assign(pb=d.seq_source.astype(str).str.startswith("pbsv_ALT").astype(int))
    return d.sort_values(["pb", "length"], ascending=False).iloc[0]


grp_col = sim.seq_group.astype(str) if "seq_group" in sim.columns else pd.Series("", index=sim.index)
# engine = every group containing an insertion annotated fam_1058 (fam_1058 is now clustered with the rest, so a
# 1058 copy annotated as another family ends up in the same group); ungrouped 1058 insertions count as well
is_eng_fam = sim.fam == ENGINE_FAMILY if "fam" in sim.columns else pd.Series(False, index=sim.index)
eng_groups = sorted(set(grp_col[is_eng_fam]) - {"singleton"} - {g_ for g_ in grp_col if g_.startswith("not grouped")})
eng = sim[grp_col.isin(eng_groups) | is_eng_fam]
if len(eng):
    print(f"\n8. engine: fam_{ENGINE_FAMILY} insertions: {int(is_eng_fam.sum())}; groups containing them: {eng_groups or 'none'}; "
          f"insertions in those groups annotated otherwise: "
          f"{eng[~is_eng_fam.loc[eng.index]][['id', 'family_label', 'length']].to_dict('records')}")
g_list = [g_ for g_ in sorted(set(grp_col[grp_col.str.match(r"G\d+$")]) - set(eng_groups), key=lambda x: int(x[1:]))
          ][:N_REP_GROUPS_3P]
if eng.empty or not g_list:
    print(f"\n8. skipped: no fam_{ENGINE_FAMILY} insertion or no sequence groups")
else:
    er = pick_rep(eng)
    print(f"  fam_{ENGINE_FAMILY} representative: {er.id} ({er.family_label}, {er.length} bp, {er.seq_source})")
    def group_seq(g_):
        """Group consensus (5) as a pseudo-insertion; falls back to the longest pbsv insertion if unavailable."""
        cs_ = globals().get("group_consensus", {}).get(g_)
        d_ = sim[grp_col == g_]
        if not cs_:
            return pick_rep(d_)
        return pd.Series({"id": f"{g_}_consensus", "family_label": d_.family_label.value_counts().index[0],
                          "length": len(cs_), "seq_or": cs_, "seq_source": "consensus"})

    reps7 = [(g_, group_seq(g_), int((grp_col == g_).sum())) for g_ in g_list]
    q7 = os.path.join(tmp, "3prime_representatives.fa")
    write_fasta(q7, [(f"{g_}|{r.id}|{r.family_label}|{r.length}bp", r.seq_or) for g_, r, _ in reps7])
    s7 = os.path.join(OUT_DIR, f"05.LINEs.1_3prime_fam{ENGINE_FAMILY}_representative.fa")
    write_fasta(s7, [(f"fam_{ENGINE_FAMILY}|{er.id}|{er.length}bp", er.seq_or)])
    out7 = os.path.join(tmp, "3p.tsv")
    subprocess.run(["blastn", "-task", "blastn", "-query", q7, "-subject", s7, "-evalue", "1e-5", "-dust", "no",
                    "-outfmt", "6 " + " ".join(BLAST_COLS), "-out", out7], check=True)
    h7 = pd.read_csv(out7, sep="\t", names=BLAST_COLS) if os.path.getsize(out7) else pd.DataFrame(columns=BLAST_COLS)
    h7["g"] = h7.qseqid.astype(str).str.split("|").str[0]
    rows7, hsps7 = [], []
    for g_, r, n_g in reps7:
        h = h7[h7.g == g_].sort_values("bitscore", ascending=False)
        Lq, Ls = int(r.length), int(er.length)
        for x in h.itertuples():
            s0, s1 = min(x.sstart, x.send), max(x.sstart, x.send)
            hsps7.append({"seq_group": g_, "rep_id": r.id, "rep_len": Lq, "q_start": x.qstart, "q_end": x.qend,
                          f"fam{ENGINE_FAMILY}_start": s0, f"fam{ENGINE_FAMILY}_end": s1, "identity": x.pident,
                          "aligned_bp": x.length, "strand": "+" if x.sstrand == "plus" else "-",
                          "bp_from_rep_3prime": Lq - x.qend, f"bp_from_fam{ENGINE_FAMILY}_3prime": Ls - s1})
        b = h.iloc[0] if len(h) else None
        reach = (b is not None and (Lq - b.qend) <= END_TOL_3P and (Ls - max(b.sstart, b.send)) <= END_TOL_3P
                 and b.sstrand == "plus")
        rows7.append({"seq_group": g_, "group_n": n_g, "rep_id": r.id, "rep_family": r.family_label, "rep_len": Lq,
                      f"fam{ENGINE_FAMILY}_rep": er.id, f"fam{ENGINE_FAMILY}_len": Ls,
                      "n_hsps": len(h), "best_identity": round(b.pident, 2) if b is not None else np.nan,
                      "best_aligned_bp": int(b.length) if b is not None else 0,
                      "rep_bp_covered": merged_len(zip(h.qstart, h.qend)) if len(h) else 0,
                      "shared_region_on_rep": f"{b.qstart}-{b.qend}" if b is not None else "",
                      f"shared_region_on_fam{ENGINE_FAMILY}": f"{min(b.sstart, b.send)}-{max(b.sstart, b.send)}"
                      if b is not None else "",
                      "reaches_both_3prime_ends": bool(reach)})
    t7 = pd.DataFrame(rows7)
    pd.DataFrame(hsps7).to_csv(os.path.join(OUT_DIR, f"05.LINEs.1_3prime_vs_fam{ENGINE_FAMILY}_hsps.tsv"),
                               sep="\t", index=False)
    print(f"\n8. group representatives vs the fam_{ENGINE_FAMILY} representative ({er.id}, {er.length} bp); "
          f"'reaches_both_3prime_ends' = best shared stretch ends within {END_TOL_3P} bp of both 3' ends:\n"
          f"{t7.drop(columns=[f'fam{ENGINE_FAMILY}_rep', f'fam{ENGINE_FAMILY}_len']).to_string(index=False)}")

    # -----------------------------------------------------------------------
    # 8b. control: is the shared 3' stretch specific to the four LINE families?
    #     query = the part of the fam_1058 representative shared with the groups (union of all HSPs) and, per group,
    #     the shared part of its representative; blastn against the whole parent assembly; every hit (>= CONTROL_MIN_BP)
    #     is assigned to the annotated TE it overlaps most (Earl Grey GFF, any family; else "no TE annotation").
    # -----------------------------------------------------------------------
    if hsps7 and os.path.exists(PARENT_FASTA):
        hs7 = pd.DataFrame(hsps7)
        e0, e1 = int(hs7[f"fam{ENGINE_FAMILY}_start"].min()), int(hs7[f"fam{ENGINE_FAMILY}_end"].max())
        ctrl = [(f"fam_{ENGINE_FAMILY}_shared_{e0}-{e1}", er.seq_or[e0 - 1:e1])]
        for g_, r, _ in reps7:
            hg = hs7[hs7.seq_group == g_]
            if len(hg):
                q0, q1 = int(hg.q_start.min()), int(hg.q_end.max())
                ctrl.append((f"{g_}_shared_{q0}-{q1}", r.seq_or[q0 - 1:q1]))
        cfa = os.path.join(tmp, "3prime_shared_stretches.fa")
        write_fasta(cfa, ctrl)
        gdb = os.path.join(tmp, "parent_ctrl.fa")
        if not os.path.exists(gdb):
            write_fasta(gdb, read_fasta(PARENT_FASTA))
            subprocess.run(["makeblastdb", "-in", gdb, "-dbtype", "nucl"], check=True, stdout=subprocess.DEVNULL)
        oc = os.path.join(tmp, "ctrl.tsv")
        subprocess.run(["blastn", "-task", "blastn", "-query", cfa, "-db", gdb, "-evalue", "1e-5", "-dust", "no",
                        "-max_target_seqs", "5000", "-max_hsps", "5000", "-outfmt", "6 " + " ".join(BLAST_COLS),
                        "-out", oc], check=True)
        ch = pd.read_csv(oc, sep="\t", names=BLAST_COLS, dtype={"sseqid": str}) if os.path.getsize(oc) \
            else pd.DataFrame(columns=BLAST_COLS)
        ch = ch[ch.length >= CONTROL_MIN_BP].copy()
        gff7 = []
        if os.path.exists(PARENT_GFF):
            with open(PARENT_GFF) as fh:
                for line in fh:
                    if line.startswith("#") or not line.strip():
                        continue
                    f_ = line.rstrip("\n").split("\t")
                    if len(f_) >= 9:
                        at = dict(kv.split("=", 1) for kv in f_[8].split(";") if "=" in kv)
                        gff7.append((f_[0], int(f_[3]) - 1, int(f_[4]), at.get("Name", f_[2]), f_[2]))
        gff7 = pd.DataFrame(gff7, columns=["chrom", "start", "end", "name", "te_class"])
        gff_by = {c: d for c, d in gff7.groupby("chrom")}

        def te_at(chrom, a, b):
            d = gff_by.get(chrom)
            if d is None:
                return "no TE annotation", ""
            d = d[(d.start < b) & (d.end > a)]
            if d.empty:
                return "no TE annotation", ""
            r_ = d.loc[(np.minimum(d.end, b) - np.maximum(d.start, a)).idxmax()]
            return r_["name"], r_.te_class
        ann = [te_at(c, min(a, b) - 1, max(a, b)) for c, a, b in zip(ch.sseqid, ch.sstart, ch.send)]
        ch["te_name"] = [a[0] for a in ann]
        ch["te_class"] = [a[1] for a in ann]
        ch["te_family"] = ch.te_name.map(lambda x: f"fam_{fam_of(x)}" if fam_of(x) else x)
        ch["expected_family"] = ch.te_name.map(lambda x: fam_of(x) in CONTROL_FAMILIES)
        if not gff_by or not (set(ch.sseqid) & set(gff_by)):
            print("  WARNING: GFF chromosome names do not match the parent FASTA — hits not annotated")
        ch.to_csv(os.path.join(OUT_DIR, "05.LINEs.1_3prime_control_genome_hits.tsv"), sep="\t", index=False)
        csum = ch.groupby(["qseqid", "te_family"]).agg(n_hits=("sseqid", "size"),
                                                      median_identity=("pident", "median"),
                                                      max_identity=("pident", "max"),
                                                      median_aligned_bp=("length", "median")).reset_index()
        csum["expected_family"] = csum.te_family.map(lambda x: fam_of(x) in CONTROL_FAMILIES)
        csum = csum.sort_values(["qseqid", "expected_family", "n_hits"], ascending=[True, False, False])
        print(f"\n8b. control: genome-wide hits (parent assembly, >= {CONTROL_MIN_BP} bp, E <= 1e-5) of the shared 3' "
              f"stretches, by annotated TE family (expected = fam {', '.join(CONTROL_FAMILIES)}):")
        print(csum.round(2).to_string(index=False))
        for q_, d in ch.groupby("qseqid"):
            n_out = int((~d.expected_family).sum())
            print(f"  {q_}: {len(d)} hits, {n_out} outside fam {','.join(CONTROL_FAMILIES)}"
                  + (f" (of which {int((d[~d.expected_family].te_family == 'no TE annotation').sum())} unannotated)"
                     if n_out else ""))

        # -------------------------------------------------------------------
        # 8c. genome-wide hits of the whole passenger consensuses (Supp Fig 4g)
        #     query = the consensus (5) of every group whose insertions are mostly a passenger family
        #     (PASSENGER_FAMILIES; singletons have no consensus and are not searched); blastn against the parent
        #     assembly as in 8b; every hit >= CONTROL_MIN_BP is assigned to the annotated TE it overlaps most and
        #     classed passenger / pilot (fam_1058) / other TE / no TE annotation. in_shared_3prime = the hit lies
        #     (>= 50 % of its query span) in the query's 3' stretch shared with fam_1058 (8 HSPs).
        # -------------------------------------------------------------------
        gcons = globals().get("group_consensus", {})
        maj = sim[grp_col.str.match(r"G\d+$")].groupby("seq_group").family_label.agg(lambda x: x.value_counts().index[0])
        pass_g = [g_ for g_ in maj.index if maj[g_].replace("fam_", "") in PASSENGER_FAMILIES and g_ in gcons]
        if pass_g:
            pfa = os.path.join(tmp, "passenger_consensus.fa")
            write_fasta(pfa, [(g_, gcons[g_]) for g_ in pass_g])
            op = os.path.join(tmp, "passenger_genome.tsv")
            subprocess.run(["blastn", "-task", "blastn", "-query", pfa, "-db", gdb, "-evalue", "1e-5", "-dust", "no",
                            "-max_target_seqs", "5000", "-max_hsps", "5000", "-outfmt", "6 " + " ".join(BLAST_COLS),
                            "-out", op], check=True)
            ph = pd.read_csv(op, sep="\t", names=BLAST_COLS, dtype={"qseqid": str, "sseqid": str}) \
                if os.path.getsize(op) else pd.DataFrame(columns=BLAST_COLS)
            ph = ph[ph.length >= CONTROL_MIN_BP].copy()
            ann = [te_at(c, min(a, b) - 1, max(a, b)) for c, a, b in zip(ph.sseqid, ph.sstart, ph.send)]
            ph["te_name"] = [a[0] for a in ann]
            ph["te_class"] = [a[1] for a in ann]
            ph["te_family"] = ph.te_name.map(lambda x: f"fam_{fam_of(x)}" if fam_of(x) else x)
            ph["category"] = [("passenger" if fam_of(x) in PASSENGER_FAMILIES else
                               "pilot" if fam_of(x) == ENGINE_FAMILY else
                               "no TE annotation" if x == "no TE annotation" else "other TE") for x in ph.te_name]
            sh = hs7.groupby("seq_group").agg(q0=("q_start", "min"), q1=("q_end", "max"))
            ph["query_family"] = ph.qseqid.map(maj)
            ph["in_shared_3prime"] = [bool(q_ in sh.index and
                                           (min(b_, sh.q1[q_]) - max(a_, sh.q0[q_]) + 1) >= 0.5 * (b_ - a_ + 1))
                                      for q_, a_, b_ in zip(ph.qseqid, ph.qstart, ph.qend)]
            ph.to_csv(os.path.join(OUT_DIR, "05.LINEs.1_passenger_genome_hits.tsv"), sep="\t", index=False)
            print(f"\n8c. whole passenger consensuses ({len(pass_g)} groups) vs the parent assembly (>= {CONTROL_MIN_BP} "
                  f"bp, E <= 1e-5): hits by class of the overlapping TE (in_shared_3prime = hit within the 3' stretch "
                  f"shared with fam_{ENGINE_FAMILY}):")
            print(pd.crosstab(ph.category, ph.in_shared_3prime, margins=True).to_string())

            # -------------------------------------------------------------------
            # 8d. do the passengers match any OTHER TE family? EVERY group consensus (the passengers and the
            #     fam_1058 group, as the contrast) is aligned to the curated TE library (all families, blastn
            #     E <= 1e-5, HSPs >= CONTROL_MIN_BP), keeping the best HSP per library family. The point is the ranking: if a
            #     family outside fam 148/164/1222 and the pilot matched better, it would appear here.
            #     (Supp Table 3)
            # -------------------------------------------------------------------
            afa = os.path.join(tmp, "all_group_consensus.fa")
            write_fasta(afa, [(g_, gcons[g_]) for g_ in sorted(gcons)])
            # E <= 1e-5 as in 8a-8c: this is a NEGATIVE result (no family outside the four matches), so the
            # permissive threshold is the conservative one. Checked: 1e-10 and 1e-5 give the same families.
            gl = blast(afa, TE_LIBRARY, os.path.join(tmp, "group_consensus_vs_library.tsv"), evalue=1e-5)
            gl = gl[gl.length >= CONTROL_MIN_BP].copy()
            if len(gl):
                gl["library_family"] = gl.sseqid.map(lambda x: f"fam_{fam_of(x)}" if fam_of(x) else x)
                gl["library_class"] = gl.sseqid.str.split("#").str[-1]
                gl["query_family"] = gl.qseqid.map(maj)
                gl = gl.sort_values("bitscore", ascending=False).groupby(
                    ["qseqid", "library_family"], as_index=False).first()
                gl["consensus_covered_pct"] = 100 * (gl.qend - gl.qstart + 1) / gl.qlen
                gl["rank_for_the_group"] = gl.groupby("qseqid").bitscore.rank(ascending=False, method="min")
                gl["is_passenger_or_pilot"] = gl.library_family.str.replace("fam_", "", regex=False).isin(
                    PASSENGER_FAMILIES + [ENGINE_FAMILY])
                gl = gl.sort_values(["qseqid", "bitscore"], ascending=[True, False])
                gl[["qseqid", "query_family", "qlen", "rank_for_the_group", "library_family", "library_class",
                    "is_passenger_or_pilot", "pident", "length", "qstart", "qend", "consensus_covered_pct",
                    "sstart", "send", "slen", "evalue", "bitscore"]].to_csv(
                    os.path.join(OUT_DIR, "05.LINEs.1_group_consensus_vs_library.tsv"), sep="\t", index=False)
                other = gl[~gl.is_passenger_or_pilot]
                print(f"\n8d. the {gl.qseqid.nunique()} group consensuses vs the curated TE library "
                      f"(>= {CONTROL_MIN_BP} bp, best HSP per family): "
                      f"{gl.library_family.nunique()} of the library's families matched, "
                      f"{other.library_family.nunique()} of them outside fam "
                      f"{','.join(PASSENGER_FAMILIES + [ENGINE_FAMILY])}")
                print(gl[gl.rank_for_the_group <= 4][["qseqid", "rank_for_the_group", "library_family", "pident",
                                                      "length", "consensus_covered_pct", "bitscore"]]
                      .round(1).to_string(index=False))

# ---------------------------------------------------------------------------
# 9. structure of the transposed fam_1058 copy (the section-8 fam_1058 representative, sense orientation):
#       ORFs   : all sense-strand ATG..stop ORFs >= ENGINE_MAP_MIN_ORF_AA aa
#       domains: RT / EN (DOMAIN_HMMS) + ENGINE_MAP_EXTRA_HMMS, hmmsearch --domtblout, envelope coordinates mapped
#                to nt; motifs (ENGINE_MAP_MOTIFS): CCHC zinc knuckle in non-RT ORFs, YxDD inside RT
#       3' tail: union of the stretches shared with the group representatives (section 8 HSPs) that reach the
#                3' end; internal shared stretches listed per group; 5' / 3' UTR; start / stop codon of every
#                ORF and the ORF1/ORF2 junction (ORF2 ATG vs ORF1 stop)
#     table: 05.LINEs.1_engine_structure.tsv (one row per feature; Fig 2)
# ---------------------------------------------------------------------------
if "er" in globals() and "hsps7" in globals():
    seq10, L10 = er.seq_or, len(er.seq_or)
    orfs10 = [o for o in all_atg_orfs(seq10, ENGINE_MAP_MIN_ORF_AA) if o["orf_strand"] == "+"]
    orfs10 = sorted(orfs10, key=lambda o: o["start_nt"])
    n_minus = sum(o["orf_strand"] == "-" for o in all_atg_orfs(seq10, ENGINE_MAP_MIN_ORF_AA))
    feat10 = []
    for k, o in enumerate(orfs10):
        o["name"] = f"ORF{k + 1}"
        o["end_nt"] = o["start_nt"] + 3 * o["aa"] - 1                      # last base before the stop codon
        feat10.append({"feature": o["name"], "type": "ORF", "start_nt": o["start_nt"],
                       "end_nt": o["end_nt"] + (0 if o["runs_to_end"] else 3), "aa_start": 1, "aa_end": o["aa"],
                       "detail": f"{o['aa']} aa, frame {o['frame']}" + (", no stop (runs to the end)" if o["runs_to_end"] else "")})
    # domains (envelope coordinates)
    dom10 = []
    hmms10 = {**DOMAIN_HMMS, **ENGINE_MAP_EXTRA_HMMS}
    if have_hmmer and orfs10:
        pf10 = os.path.join(tmp, "map10.faa")
        write_fasta(pf10, [(o["name"], o["protein"]) for o in orfs10])
        for dn_, hmm in hmms10.items():
            if not os.path.exists(hmm):
                print(f"  9. {dn_}: {hmm} not found — skipped")
                continue
            with open(hmm) as fh:
                has_ga = any(line.startswith("GA ") for line in fh)
            cut = ["--cut_ga"] if (HMM_USE_GA_CUTOFF and has_ga) else ["-E", str(HMM_EVALUE), "--domE", str(HMM_EVALUE)]
            dt = os.path.join(tmp, f"map10_{re.sub(r'[^A-Za-z0-9]+', '_', dn_)}.domtbl")
            subprocess.run(["hmmsearch", "--domtblout", dt, "--noali", "-o", os.devnull, *cut, hmm, pf10], check=True)
            with open(dt) as fh:
                for line in fh:
                    if line.startswith("#") or not line.strip():
                        continue
                    f_ = line.split()
                    dom10.append({"orf": f_[0], "domain": dn_, "aa_start": int(f_[19]), "aa_end": int(f_[20]),
                                  "i_evalue": float(f_[12]), "score": float(f_[13])})
    elif not have_hmmer:
        print("  9. hmmsearch not on PATH — domains not drawn")
    dom10 = pd.DataFrame(dom10, columns=["orf", "domain", "aa_start", "aa_end", "i_evalue", "score"])
    # overlapping hits of the same domain in one ORF: keep the best
    keep = []
    for (o_, d_), d in dom10.sort_values("score", ascending=False).groupby(["orf", "domain"], sort=False):
        for r in d.itertuples():
            if all(r.aa_end < k_.aa_start or r.aa_start > k_.aa_end for k_ in keep if k_.orf == o_ and k_.domain == d_):
                keep.append(r)
    dom10 = pd.DataFrame([r._asdict() for r in keep]).drop(columns="Index", errors="ignore") if keep else dom10.iloc[0:0]
    o_by = {o["name"]: o for o in orfs10}
    to_nt = lambda o, a_: o["start_nt"] + 3 * (a_ - 1)
    for r in dom10.itertuples():
        o = o_by[r.orf]
        feat10.append({"feature": r.domain, "type": "domain", "start_nt": to_nt(o, r.aa_start),
                       "end_nt": to_nt(o, r.aa_end) + 2, "aa_start": r.aa_start, "aa_end": r.aa_end,
                       "detail": f"{r.orf}; i-E = {r.i_evalue:.1e}; score {r.score:.1f}"})
    # motifs
    rt_name = dom_names[0]
    mot10 = []
    for o in orfs10:
        rt_spans = [(r.aa_start, r.aa_end) for r in dom10.itertuples() if r.orf == o["name"] and r.domain == rt_name]
        for mn, rx in ENGINE_MAP_MOTIFS.items():
            for m_ in re.finditer(rf"(?=({rx}))", o["protein"]):
                a_ = m_.start() + 1
                if mn == "YxDD" and not any(s0 <= a_ <= s1 for s0, s1 in rt_spans):
                    continue
                if mn != "YxDD" and rt_spans:
                    continue
                mot10.append({"orf": o["name"], "motif": mn, "aa": a_, "seq": m_.group(1), "nt": to_nt(o, a_)})
                feat10.append({"feature": mn, "type": "motif", "start_nt": to_nt(o, a_),
                               "end_nt": to_nt(o, a_) + 3 * len(m_.group(1)) - 1, "aa_start": a_,
                               "aa_end": a_ + len(m_.group(1)) - 1, "detail": f"{o['name']}: {m_.group(1)}"})
    # 3' tail: stretches shared with the group representatives (section 8)
    hs10 = pd.DataFrame(hsps7)
    if len(hs10):
        hs10 = hs10[hs10.strand == "+"]
    s0c, s1c = f"fam{ENGINE_FAMILY}_start", f"fam{ENGINE_FAMILY}_end"
    # shared 3' tail = union of the stretches that reach the 3' end (within END_TOL_3P bp); internal hits are
    # still drawn per group but not shaded
    tail10 = hs10[(L10 - hs10[s1c]) <= END_TOL_3P] if len(hs10) else hs10
    if len(tail10):
        u0, u1 = int(tail10[s0c].min()), int(tail10[s1c].max())
        feat10.append({"feature": "shared 3' tail", "type": "3' tail", "start_nt": u0, "end_nt": u1,
                       "aa_start": np.nan, "aa_end": np.nan,
                       "detail": f"{u1 - u0 + 1} bp; identity {tail10.identity.min():.0f}-{tail10.identity.max():.0f}% "
                                 f"to {tail10.seq_group.nunique()} groups; ends {L10 - u1} bp before the 3' end"})
    for x in (hs10[(L10 - hs10[s1c]) > END_TOL_3P].itertuples() if len(hs10) else []):
        feat10.append({"feature": f"internal stretch shared with {x.seq_group}", "type": "internal hit",
                       "start_nt": getattr(x, s0c), "end_nt": getattr(x, s1c), "aa_start": np.nan, "aa_end": np.nan,
                       "detail": f"{x.aligned_bp} bp, {x.identity:.0f}%"})
    if orfs10:
        last = max(orfs10, key=lambda o: o["end_nt"])
        if not last["runs_to_end"]:
            feat10.append({"feature": "3' UTR", "type": "UTR", "start_nt": last["end_nt"] + 4, "end_nt": L10,
                           "aa_start": np.nan, "aa_end": np.nan, "detail": f"{L10 - last['end_nt'] - 3} bp after the "
                                                                           f"{last['name']} stop"})
        feat10.append({"feature": "5' UTR", "type": "UTR", "start_nt": 1, "end_nt": orfs10[0]["start_nt"] - 1,
                       "aa_start": np.nan, "aa_end": np.nan, "detail": f"{orfs10[0]['start_nt'] - 1} bp before the "
                                                                      f"{orfs10[0]['name']} ATG"})
    # start / stop codons of every ORF and the junction between consecutive ORFs (Fig 2d)
    for o in orfs10:
        a_ = o["start_nt"]
        feat10.append({"feature": f"{o['name']} start", "type": "start codon", "start_nt": a_, "end_nt": a_ + 2,
                       "aa_start": np.nan, "aa_end": np.nan, "detail": seq10[a_ - 1:a_ + 2]})
        if not o["runs_to_end"]:
            b_ = o["end_nt"] + 1                                     # first base of the stop codon
            feat10.append({"feature": f"{o['name']} stop", "type": "stop codon", "start_nt": b_, "end_nt": b_ + 2,
                           "aa_start": np.nan, "aa_end": np.nan, "detail": seq10[b_ - 1:b_ + 2]})
    for o1, o2 in zip(orfs10, orfs10[1:]):
        stop0 = o1["end_nt"] + 1
        j0, j1 = min(o2["start_nt"], stop0), max(o2["start_nt"] + 2, stop0 + 2)
        ov = stop0 + 2 - o2["start_nt"] + 1
        feat10.append({"feature": f"{o1['name']}/{o2['name']} junction", "type": "junction", "start_nt": j0,
                       "end_nt": j1, "aa_start": np.nan, "aa_end": np.nan,
                       "detail": f"{seq10[j0 - 1:j1]}: {o2['name']} ATG {o2['start_nt']}-{o2['start_nt'] + 2}, "
                                 f"{o1['name']} stop {stop0}-{stop0 + 2}; "
                                 + (f"ORFs overlap by {ov} nt" if ov > 0 else f"{-ov} nt between the ORFs")})
    ft10 = pd.DataFrame(feat10)
    ft10.insert(0, "copy", er.id)
    ft10.to_csv(os.path.join(OUT_DIR, "05.LINEs.1_engine_structure.tsv"), sep="\t", index=False)
    print(f"\n9. structure of the transposed fam_{ENGINE_FAMILY} copy {er.id} ({L10} bp, sense):\n"
          f"{ft10.drop(columns='copy').to_string(index=False)}"
          + (f"\n  NOTE: {n_minus} ORF(s) >= {ENGINE_MAP_MIN_ORF_AA} aa on the antisense strand (not listed)" if n_minus else ""))

else:
    print(f"\n9. skipped: section 8 did not run (no fam_{ENGINE_FAMILY} insertion / no groups)")
