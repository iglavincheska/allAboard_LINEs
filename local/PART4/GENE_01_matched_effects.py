#!/usr/bin/env python3
"""Expression of genes next to the new TE insertions and new SNPs of the RNA-seq lines, against matched genes (Fig 4).

Lines   WT 18C R3 SC2 (new TE insertions; RNA vs WT parent) and +dim2 18C R2 SC1 (new SNPs; RNA vs +dim2 parent).
        All coordinates on the IPO323 WT parent assembly (RNA, PacBio SNPs and insertion sites).
RNA     RNA_06 DESeq2 (one model per pair, ashr-shrunk log2FC; genes with < 10 reads in the 6 samples have no value).
        Tested genes (targets, controls, permutations): cpm_expressed in the carrier comparison (MIN_CPM_FILTER).
        Parent TPM and "expressed" = PART2 RNA_03 definitions: TPM_<parent> = RNA_03 IPO323_TPM_features.tsv (TElocal
        counts / length, scaled over genes + TE copies; mean of the 3 replicates); expressed_<parent> = >= 1 CPM in
        >= 2 of 3 replicates of that parent (RNA_03 EXPR_MIN_CPM / EXPR_MIN_REPS, RNA_01 counts). Evolved TPM (Supp
        Fig 15) = the same normalisation on the RNA_06 counts.
Targets genes at a site, position classes as PART4 15 / 17 (strand-aware; one class per gene, priority
        inside > 5' end > 3' side > far upstream):
          5' end       up <= 3 kb + 5'UTR       inside   CDS + intron
          3' side      3'UTR + down <= 3 kb     far up   up 3-5 kb
        TE   new insertions of WT R3 SC2 = its pbsv / TrEMOLO calls (local/out/TE/05.T27_TE_unique_IPO323_WT.tsv, TE_01;
             samples containing R3_SC2); support in the SC2 assembly (lib_sc2_insertions: >= 300 bp SC2-only sequence within
             100 bp, local/out/CHIP/IPO323_WT_parent_to_SC2.paf) is reported and used only with REQUIRE_PAF
        SNP  new SNPs of +dim2 R2 SC1 (PART1 SNP_01 local/out/SNP_annotated.tsv; every SNP of that sample)
             (WT R3 SC2 has 3 SNPs: listed in the target table, not tested)
Novel SVs (PART1 TE_00 local/out/TE/03.T27_18C_novel_SVs_SC.tsv: novel SVs of the single colonies after the support
        rule; WT R3 SC2 and +dim2 R2 SC1): INS within TE_WIN of a TE call = that call; other INS = "non-TE INS" (<
        NONTE_MAX_LEN) or "TE-sized INS, no TE call" (no target set; both excluded from the controls); DUP / DEL: genes
        overlapping them are left out of the targets (DROP_SV_TARGETS, dosage) and, with EXCL_BP, of the controls
Controls genes without any new WT TE insertion (local/out/TE/05.T27_TE_unique_IPO323_WT.tsv, populations and single
        colonies), without any new IPO323 SNP (all samples, both genotypes) and without any novel SV of the two
        RNA-seq colonies within EXCL_BP of the gene body, with a log2FC in the carrier line.
Matching per target gene, among the controls of the same core / accessory compartment: distance =
        |percentile rank of log10(parent TPM + 0.01)| difference + |percentile rank of TE content| difference,
        the POOL_K nearest (ties broken at random, seed SEED) form its pool. Parent = parent of the carrier line
        (WT parent for TE, +dim2 parent for SNP). TE content = fraction of TE bp (Earl Grey, no simple repeats /
        low complexity) within TE_FLANK bp of both gene ends.
Tests per set (TE / SNP) and position class:
  resampling  N_DRAW draws of 1 gene from each target's pool -> null distribution of the median log2FC and of the
              % genes up (log2FC > 0); P = two-sided empirical, (1 + #|null - mean(null)| >= |obs - mean(null)|) /
              (N_DRAW + 1)
  fixed set   N_FIXED genes drawn once (seed SEED) from each target's pool without replacement; targets vs the pooled
              matched genes, Mann-Whitney (log2FC) and Fisher (% up)
  paired      the same target genes in the carrier vs the other genotype's line (no site there): Wilcoxon signed-rank;
              and D = log2FC carrier - log2FC other of the targets vs D of the fixed matched genes (Mann-Whitney);
              on raw log2FC and on robust z per comparison (log2FC - median of all genes) / (1.4826 x MAD), which
              removes genotype-wide differences in shift and spread of the two DESeq2 comparisons (tests "... [z]")
  site permutation  the sites themselves are placed at random N_PERM times (same core / accessory compartment and
              the same landing type: inside an Earl Grey TE or not, uniform over those bp), the genes around them
              classified as the targets (same priority, genes in a novel DUP / DEL dropped) -> null of the median
              log2FC and % up per class; keeps the number of genes per site, gene density and SV proximity.
              P = two-sided empirical. TE (WT R3 SC2) and SNP (+dim2 R2 SC1) sets.
  QC          per chromosome: log2FC of all genes vs the other chromosomes (copy-number changes of whole chromosomes)
  ChIP        per-gene ChIP change (CHIP_11 IPO323_genes_near_insertions.tsv, "all genes", genome z, evolved - parent)
              added to the gene / target tables (chip_delta_*)
  BH over the classes within each set x test.
  Consistency  per set and class: every test with its BH P, n significant / n tests, and a flag when the tests
              disagree (some BH < 0.05, others not) -> GENE_test_consistency.tsv
Panel a  every new WT insertion site (05.T27_TE_unique_IPO323_WT.tsv) -> genes inside / <= NEAR_BP 5' / 3' (one class per
         gene, inside > 5' > 3'), WT parent TPM; % expressed in the WT parent (>= 1 CPM in >= 2 of 3 replicates, as
         PART2) vs all genes (Fisher), TPM distribution (Mann-Whitney).
Outputs  local/out/GENE/
  GENE_SC2_insertion_sites.tsv  every WT R3 SC2 call: callers, PAF insertion length, in_SC2_assembly, used
  GENE_novel_SVs_RNA_lines.tsv  novel SVs of WT R3 SC2 / +dim2 R2 SC1 with sv_class
  GENE_all_genes.tsv          every gene: chrom, start, end, strand, compartment, te_near, TPM per parent, log2FC /
                              padj WT and +dim2, excluded_as_control
  GENE_targets.tsv            set, gene, class, pos, distance, site, covariates, log2FC carrier / other line
  GENE_matched_fixed.tsv      target, matched gene, covariates, log2FCs
  GENE_resampling_null.tsv.gz set, class, draw, null median, null % up
  GENE_tests.tsv              set, class, test, n, observed, null / matched value, P, P_BH
  GENE_test_consistency.tsv   set, class: BH P of every test, n significant, consistent (all agree) yes / no
  GENE_site_permutation_null.tsv.gz  set, class, permutation, n genes, null median, null % up
  GENE_chromosome_log2FC.tsv  genotype, chromosome: n genes, median / mean log2FC, % up, P vs other chromosomes (MWU, BH)
  GENE_balance.tsv            set, gene set (targets / fixed matched / pool), n, median TPM, median TE content, % accessory
  GENE_insertion_targets_all.tsv, GENE_insertion_targets_summary.tsv   panel a
Run (PART4, after RNA_06 and CHIP_11; PART1 SNP_01 / TE_00 / TE_01, PART2 RNA_01 / RNA_03, PART3 CHIP_00a PAF):
  python /Users/iglavinchesk/WP2/FINAL/local/GENE_01_matched_effects.py
"""
import os
import re
import sys
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_match                        # noqa: E402  core / accessory (one definition)
import RNA_03_TPM_IPO323 as R3          # noqa: E402  TPM / "expressed" definitions of PART2
from lib_stats import bh                # noqa: E402

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
OUT = os.path.join(LOCAL_OUT, "GENE")
MIN_CPM_FILTER = True    # genes enter the tests only if cpm_expressed in the carrier comparison (RNA_06: >= 1 CPM in
                         # >= 2 of 3 replicates in the parent or the evolved line); the other line (paired, iii) only
                         # needs a value. Command line "nocpm": no filter, outputs in local/out/GENE_nocpm (robustness)
ANN = f"{WP2}/data/01_annotations/new_parent_assemblies"
GFF = f"{ANN}/IPO323_WT_parent.renamed.clean.genesLifted.gff"
TE_GFF = f"{ANN}/IPO323_WT_parent.renamed.clean.filteredRepeats.gff"
GTF = f"{WP2}/data/05_RNAseq/FINAL/0_ref/IPO323_WT_parent/IPO323_WT_parent.genes.exons.gtf"
DESEQ = {"WT": os.path.join(LOCAL_OUT, "RNA", "deseq2_IPO323_postevol_WT.tsv"),
         "+dim2": os.path.join(LOCAL_OUT, "RNA", "deseq2_IPO323_postevol_dim2.tsv")}
PARENT = {"WT": "IPO323_WT_parent", "+dim2": "IPO323_dim2_parent"}
LINE = {"WT": "WT R3 SC2", "+dim2": "+dim2 R2 SC1"}
INS_ALL = os.path.join(LOCAL_OUT, "TE", "05.T27_TE_unique_IPO323_WT.tsv")
REQUIRE_PAF = False      # True: use only SC2 calls with an insertion in the SC2 assembly (sensitivity check)
SNPS = os.path.join(LOCAL_OUT, "SNP_annotated.tsv")                          # PART1 SNP_01
SNP_SAMPLE = {"+dim2": "2_IPO323_+dim2_18C_R2_SC1", "WT": "1_IPO323-WT_18C_R3_SC2"}
SV_TAB = os.path.join(LOCAL_OUT, "TE", "03.T27_18C_novel_SVs_SC.tsv")           # PART1 TE_00 (single colonies)
SV_SAMPLE = {"WT": r"IPO323.*WT.*18C_R3_SC2$", "+dim2": r"IPO323.*dim2.*18C_R2_SC1$"}   # sample name patterns
RNA01 = os.path.join(LOCAL_OUT, "RNA", "deseq2_IPO323_dim2_vs_WT_parent.tsv")     # PART2 RNA_01 (parent counts)
RNA03 = os.path.join(LOCAL_OUT, "RNA", "IPO323_TPM_features.tsv")                 # PART2 RNA_03 (parent TPM)
TE_WIN = 500             # a novel SV within this distance of a WT TE call (TE_01) = that TE call
NONTE_MAX_LEN = 500      # non-TE INS: novel INS of R3 SC2 without a TE call and shorter than this; longer ones
                         # (~780-830 bp = fam_148 size, probably TEs missed by the annotation) are left out of every set
DROP_SV_TARGETS = True   # target genes overlapping a novel DUP / DEL of the carrier line are left out (dosage)
SETS = {"TE": "WT", "SNP": "+dim2"}   # set -> carrier genotype (other genotype = paired)
OTHER = {"WT": "+dim2", "+dim2": "WT"}

NOT_TE = {"Simple_repeat", "Low_complexity", "ARTEFACT", "Satellite", "rRNA", "tRNA", "snRNA"}
ACCESSORY_FROM = lib_match.ACCESSORY_FROM
CLASSES = ["5' end", "inside", "3' side", "far upstream"]          # priority order for genes in several classes
POS2CLASS = {"up ≤1 kb": "5' end", "up 1–3 kb": "5' end", "5'UTR": "5' end", "CDS": "inside", "intron": "inside",
             "3'UTR": "3' side", "down ≤1 kb": "3' side", "down 1–3 kb": "3' side", "up 3–5 kb": "far upstream"}
NEAR_BP = 3000           # panel a: genes within this distance of a site
TE_FLANK = 3000          # TE content: TE bp within this distance of both gene ends
EXCL_BP = 5000           # controls: no new insertion / SNP within this distance of the gene body
POOL_K = 20              # nearest controls per target
N_DRAW = 1000            # resampling draws
N_FIXED = 5              # fixed matched genes per target
SEED = 1
N_PERM = 10000           # site-level permutations (random placement of the sites, same landing type)
PERM_SETS = ["TE", "SNP"]
FAI = f"{WP2}/data/00_genomes/post_evol_assemblies/ragtag/IPO323_WT_parent.clean.fasta.fai"   # chromosome lengths
EVOLVED = {"WT": "IPO323_WT_18C_R3_SC2", "+dim2": "IPO323_dim2_18C_R2_SC1"}
CHIP_GENES = os.path.join(LOCAL_OUT, "CHIP", "IPO323_genes_near_insertions.tsv")   # CHIP_11 (per-gene ChIP change)
MARKS = ["H3K4me2", "H3K9me3", "H3K27me3"]


# ---------------------------------------------------------------------------------------------------- inputs
def read_genes():
    g = pd.read_csv(GFF, sep="\t", comment="#", header=None, dtype={0: str})
    g["gene"] = g[8].str.extract(r"(ZtIPO323_\d+)")[0]
    genes = g[g[2] == "gene"].drop_duplicates("gene", keep=False).set_index("gene")[[0, 3, 4, 6]]
    genes.columns = ["chrom", "start", "end", "strand"]
    prod = g[g[2] == "mRNA"].assign(product=g[8].str.extract(r"product=([^;]+)")[0]).drop_duplicates("gene") \
        .set_index("gene")["product"]
    genes["product"] = prod.reindex(genes.index)
    fm = {"five_prime_UTR": "5'UTR", "CDS": "CDS", "three_prime_UTR": "3'UTR"}
    f = g[g[2].isin(fm)]
    feats = {k: list(zip(v[3], v[4], v[2].map(fm))) for k, v in f.groupby("gene")}
    genes["compartment"] = lib_match.compartment(genes.chrom.astype(str))
    return genes, feats


TE_MASKS = {}


def te_near(genes):
    t = pd.read_csv(TE_GFF, sep="\t", comment="#", header=None, dtype={0: str})
    t = t[~t[2].isin(NOT_TE)]
    masks = {}
    for c, d in t.groupby(0):
        m = np.zeros(int(max(d[4].max(), genes[genes.chrom == c].end.max() if (genes.chrom == c).any() else 0))
                     + TE_FLANK + 10, bool)
        for a, b in zip(d[3].to_numpy() - 1, d[4].to_numpy()):
            m[a:b] = True
        masks[c] = m
    TE_MASKS.update(masks)
    out = []
    for c, s, e in zip(genes.chrom, genes.start.to_numpy() - 1, genes.end.to_numpy()):
        m = masks.get(c)
        if m is None:
            out.append(0.0)
            continue
        parts = [m[max(s - TE_FLANK, 0):s], m[e:min(e + TE_FLANK, len(m))]]
        n = sum(len(p) for p in parts)
        out.append(sum(p.sum() for p in parts) / n if n else np.nan)
    return np.array(out)


def _tpm(d, cols):
    """RNA_03 definition: counts / length (kb), scaled per sample to 1e6 over all features (genes + TE copies);
    gene length = union of its exons, TE copy length = copy coordinates."""
    glen = R3.gene_lengths(R3.GTF)
    te = d["type"] == "TE"
    co = d["copy"].astype(str).str.extract(r"_(\d+)_(\d+)$")
    ln = pd.Series(np.where(te, co[1].astype(float) - co[0].astype(float) + 1, d.feature.map(glen)), index=d.index)
    ok = ln.notna()
    rpk = d.loc[ok, cols].div(ln[ok] / 1e3, axis=0)
    return (rpk / rpk.sum() * 1e6).set_axis(d.loc[ok, "feature"])


def rna(genes):
    """log2FC / padj per genotype (RNA_06); parent TPM (RNA_03) and expressed flag (RNA_03 rule on RNA_01 counts);
    evolved TPM (RNA_03 normalisation on the RNA_06 counts)."""
    t3 = pd.read_csv(RNA03, sep="\t")
    t3 = t3[t3["type"] == "gene"].set_index("feature")
    genes["TPM_IPO323_WT_parent"] = t3.TPM_WT_mean.reindex(genes.index)
    genes["TPM_IPO323_dim2_parent"] = t3.TPM_dim2_mean.reindex(genes.index)
    d1 = pd.read_csv(RNA01, sep="\t")
    for par, cols in (("IPO323_WT_parent", R3.W), ("IPO323_dim2_parent", R3.D)):
        cpm = d1[cols] / d1[cols].sum() * 1e6                              # CPM over all features, as RNA_03
        e = pd.Series(((cpm >= R3.EXPR_MIN_CPM).sum(axis=1) >= R3.EXPR_MIN_REPS).to_numpy(), index=d1.feature)
        genes[f"expressed_{par}"] = e[~e.index.duplicated()].reindex(genes.index).fillna(False).astype(bool)
    for gt, f in DESEQ.items():
        d = pd.read_csv(f, sep="\t", low_memory=False)
        g = d[d.type == "gene"].set_index("feature")
        genes[f"log2FC_{gt}"] = g.log2FC_shrunk.reindex(genes.index)
        genes[f"padj_{gt}"] = g.padj.reindex(genes.index)
        genes[f"cpm_expressed_{gt}"] = g.cpm_expressed.astype(str).str.upper().eq("TRUE").reindex(genes.index) \
            .fillna(False).astype(bool)
        cols = [c for c in d.columns if c.startswith(EVOLVED[gt] + "_R")]
        genes[f"TPM_{EVOLVED[gt]}"] = _tpm(d, cols).mean(axis=1).reindex(genes.index)
    return genes


def classify(genes, feats, chrom, p, max_up=5000, max_down=3000):
    """(gene, position, distance) for every gene within reach of position p (strand-aware)."""
    out = []
    G = genes[(genes.chrom == chrom) & (genes.start - max_up <= p) & (genes.end + max_up >= p)]
    for gid, g in G.iterrows():
        if g.start <= p <= g.end:
            hit = [t for (s_, e_, t) in feats.get(gid, []) if s_ <= p <= e_]
            out.append((gid, next((t for t in ("5'UTR", "CDS", "3'UTR") if t in hit), "intron"), 0))
            continue
        left = p < g.start
        dd = g.start - p if left else p - g.end
        up = left if g.strand == "+" else not left
        if up:
            out.append((gid, "up ≤1 kb" if dd <= 1000 else "up 1–3 kb" if dd <= 3000 else "up 3–5 kb", dd))
        elif dd <= max_down:
            out.append((gid, "down ≤1 kb" if dd <= 1000 else "down 1–3 kb", dd))
    return out


def sites():
    """SC2 insertion sites = the pbsv / TrEMOLO calls of WT R3 SC2 (lib_sc2_insertions; in_SC2_assembly reported, used as
    a filter only with REQUIRE_PAF)."""
    import lib_sc2_insertions
    u = pd.read_csv(INS_ALL, sep="\t", dtype={"chrom": str})
    S = lib_sc2_insertions.sc2_insertions()
    S["used"] = S.in_SC2_assembly if REQUIRE_PAF else True
    S["site"] = [f"TE {f} {c}:{p}" for f, c, p in zip(S.fam_label, S.chrom, S.pos)]
    S.to_csv(os.path.join(OUT, "GENE_SC2_insertion_sites.tsv"), sep="\t", index=False)
    print(f"WT R3 SC2 insertion calls (pbsv / TrEMOLO): {len(S)}; with an insertion in the SC2 assembly: "
          f"{int(S.in_SC2_assembly.sum())}; used: {int(S.used.sum())} (REQUIRE_PAF = {REQUIRE_PAF})")
    sc2 = S[S.used][["chrom", "pos", "site"]].reset_index(drop=True)
    s = pd.read_csv(SNPS, sep="\t", dtype={"chrom": str}, low_memory=False)
    s = s[s.strain == "IPO323"]
    return sc2, u, s


def novel_svs(te_calls):
    """novel SVs of the RNA-seq colonies, classified: TE call / non-TE INS / TE-sized INS, no TE call / DUP, DEL ..."""
    A = pd.read_csv(SV_TAB, sep="\t", dtype={"chrom": str})
    V = []
    for gt, pat in SV_SAMPLE.items():
        d = A[A["sample"].astype(str).str.contains(pat, regex=True)]
        if d.empty:
            print(f"  no novel SVs of {pat} in {SV_TAB}")
            continue
        size = pd.to_numeric(d["size"], errors="coerce").fillna(0)
        start = d.pos.astype(int) - 1
        end = np.where(d["type"] == "INS", start + 1, start + size.abs().astype(int))
        V.append(pd.DataFrame({"chrom": d.chrom.to_numpy(), "start": start.to_numpy(), "end": end,
                               "svtype": d["type"].to_numpy(), "svlen": size.to_numpy(), "id": d["id"].to_numpy(),
                               "genotype": gt, "sample": d["sample"].to_numpy()}))
    V = pd.concat(V, ignore_index=True)
    te = np.array([((te_calls.chrom == c) & ((te_calls.pos - p).abs() <= TE_WIN)).any() for c, p in zip(V.chrom, V.start)])
    ins = (V.svtype == "INS").to_numpy()
    V["sv_class"] = np.select([te, ~ins, V.svlen.abs().to_numpy() >= NONTE_MAX_LEN],
                              ["TE call", "structural (" + V.svtype + ")", "TE-sized INS, no TE call"], "non-TE INS")
    V.to_csv(os.path.join(OUT, "GENE_novel_SVs_RNA_lines.tsv"), sep="\t", index=False)
    print("novel SVs of the RNA-seq colonies:\n" + V.groupby(["sample", "sv_class"]).size().to_string())
    return V


def overlaps_iv(genes, ivs, d):
    """True for genes whose body +- d overlaps any interval (chrom, start, end)."""
    hit = np.zeros(len(genes), bool)
    for c, iv in ivs.groupby("chrom"):
        k = (genes.chrom == c).to_numpy()
        s, e = genes.start.to_numpy()[k] - d, genes.end.to_numpy()[k] + d
        h = np.zeros(k.sum(), bool)
        for a, b in zip(iv.start, iv.end):
            h |= (s <= b) & (e >= a)
        hit[k] = h
    return hit


def near_any(genes, pts, d):
    """True for genes with any point within d bp of the gene body."""
    hit = np.zeros(len(genes), bool)
    for c, idx in genes.groupby("chrom").indices.items():
        p = np.sort(pts.get(c, np.array([], int)))
        if not len(p):
            continue
        s = genes.start.to_numpy()[idx] - d
        e = genes.end.to_numpy()[idx] + d
        hit[idx] = np.searchsorted(p, e, side="right") > np.searchsorted(p, s, side="left")
    return hit


# ---------------------------------------------------------------------------------------------------- matching
def pct_rank(x):
    return pd.Series(x).rank(pct=True).to_numpy()


def pools(genes, targets, ctrl, gt, rng):
    """target gene -> array of POOL_K control genes (same compartment, nearest in TPM / TE-content ranks)."""
    tpm = np.log10(genes[f"TPM_{PARENT[gt]}"].fillna(0).to_numpy() + 0.01)
    r_t = pd.Series(pct_rank(tpm), index=genes.index)
    r_e = pd.Series(pct_rank(genes.te_near.fillna(0).to_numpy()), index=genes.index)
    out, dist = {}, {}
    cs = pd.Series(np.asarray(ctrl), index=np.asarray(ctrl))
    for comp, cg in cs.groupby(genes.loc[cs.index, "compartment"].to_numpy()):
        cg = cg.to_numpy()
        ct, ce = r_t[cg].to_numpy(), r_e[cg].to_numpy()
        for t in targets:
            if genes.at[t, "compartment"] != comp:
                continue
            dd = np.abs(ct - r_t[t]) + np.abs(ce - r_e[t]) + rng.uniform(0, 1e-9, len(cg))
            k = np.argsort(dd)[:POOL_K]
            out[t], dist[t] = cg[k], dd[k].max()
    return out, dist


def emp_p(obs, null):
    null = np.asarray(null, float)
    m = null.mean()
    return (1 + np.sum(np.abs(null - m) >= abs(obs - m) - 1e-12)) / (len(null) + 1)



# ---------------------------------------------------------------------------------------------------- site permutation
class FastGenes:
    """vectorised version of classify() for many positions: per chromosome sorted gene arrays."""
    def __init__(self, genes, feats):
        self.g = genes
        self.feats = feats
        self.by = {}
        self.prio = {c: i for i, c in enumerate(CLASSES)}
        for c, d in genes.reset_index().rename(columns={"index": "gene"}).groupby("chrom"):
            d = d.sort_values("start")
            self.by[c] = (d.start.to_numpy(), d.end.to_numpy(), (d.strand == "+").to_numpy(), d.gene.to_numpy(),
                          int((d.end - d.start).max()))

    def hits(self, chrom, p):
        """[(gene, class)] for position p, as classify() + POS2CLASS."""
        b = self.by.get(chrom)
        if b is None:
            return []
        st, en, plus, gid, mx = b
        lo, hi = np.searchsorted(st, p - mx - 5000), np.searchsorted(st, p + 5000, side="right")
        out = []
        for k in range(lo, hi):
            s0, e0 = st[k], en[k]
            if s0 - 5000 > p or e0 + 5000 < p:
                continue
            if s0 <= p <= e0:
                hit = [t for (a, b_, t) in self.feats.get(gid[k], []) if a <= p <= b_]
                pos = next((t for t in ("5'UTR", "CDS", "3'UTR") if t in hit), "intron")
                out.append((gid[k], POS2CLASS[pos]))
                continue
            left = p < s0
            dd = s0 - p if left else p - e0
            up = left if plus[k] else not left
            if up:
                out.append((gid[k], "5' end" if dd <= 3000 else "far upstream"))
            elif dd <= 3000:
                out.append((gid[k], "3' side"))
        return out

    def gene_classes(self, chroms, poss):
        """gene -> class (priority as the targets) for a set of positions."""
        best = {}
        for c, p in zip(chroms, poss):
            for g, cl in self.hits(c, int(p)):
                if g not in best or self.prio[cl] < self.prio[best[g]]:
                    best[g] = cl
        return best


def chrom_lengths(genes):
    if os.path.exists(FAI):
        f = pd.read_csv(FAI, sep="\t", header=None, dtype={0: str})
        return dict(zip(f[0], f[1]))
    print(f"  NOTE: {FAI} not found -> chromosome length = last TE / gene end")
    L = genes.groupby("chrom").end.max().to_dict()
    for c, m in TE_MASKS.items():
        L[c] = max(L.get(c, 0), int(np.flatnonzero(m).max()) + 1 if m.any() else 0)
    return L


def landing_runs(chrom_len):
    """(compartment, in_TE) -> (chrom array, run start array, run length array) of the genome."""
    runs = {}
    for c, n in chrom_len.items():
        if c == "mt" or not re.match(r"^\d+", c):
            continue
        comp = "accessory" if int(re.match(r"^(\d+)", c).group(1)) >= ACCESSORY_FROM else "core"
        m = np.zeros(n, bool)
        tm = TE_MASKS.get(c)
        if tm is not None:
            m[:min(n, len(tm))] = tm[:n]
        for inte in (True, False):
            x = m if inte else ~m
            d = np.diff(np.concatenate([[0], x.astype(np.int8), [0]]))
            a, b = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
            r = runs.setdefault((comp, inte), ([], [], []))
            r[0].extend([c] * len(a))
            r[1].extend(a)
            r[2].extend(b - a)
    return {k: (np.array(v[0]), np.array(v[1]), np.array(v[2], float)) for k, v in runs.items()}


def site_stats(classes, lfc, keep):
    """per class (+ all <= 3 kb): n, median log2FC, % up of the genes in classes (dict) that have a value / are kept."""
    out = {}
    g = pd.Series(classes)
    g = g[g.index.isin(keep)]
    v = lfc.reindex(g.index)
    for cl in CLASSES + ["all ≤3 kb"]:
        x = (v[g != "far upstream"] if cl == "all ≤3 kb" else v[g == cl]).dropna().to_numpy()
        out[cl] = (len(x), np.median(x) if len(x) else np.nan, 100 * (x > 0).mean() if len(x) else np.nan)
    return out


def site_permutation(genes, feats, site_tab, s, gt, rng):
    """random placement of the sites of set s (same compartment, same in-TE / not-in-TE landing), N_PERM times."""
    import time
    t0 = time.time()
    fg = FastGenes(genes, feats)
    runs = landing_runs(chrom_lengths(genes))
    lfc = genes[f"log2FC_{gt}"]
    keep = set(genes.index[lfc.notna() & ~(genes[f"in_novel_DUP_DEL_{gt}"] if DROP_SV_TARGETS else False)])
    comp = np.where(site_tab.chrom.str.extract(r"^(\d+)")[0].astype(float).to_numpy() >= ACCESSORY_FROM,
                    "accessory", "core")
    inte = np.array([bool(TE_MASKS.get(c, np.zeros(1, bool))[min(int(p), len(TE_MASKS.get(c, [0])) - 1)])
                     if c in TE_MASKS else False for c, p in zip(site_tab.chrom, site_tab.pos)])
    obs = site_stats(fg.gene_classes(site_tab.chrom, site_tab.pos), lfc, keep)
    groups = pd.Series(list(zip(comp, inte))).value_counts().to_dict()
    print(f"  {s}: {len(site_tab)} sites, landing types " +
          ", ".join(f"{k[0]}/{'TE' if k[1] else 'non-TE'} {n}" for k, n in groups.items()))
    rows = []
    for it in range(N_PERM):
        cs, ps = [], []
        for key, n in groups.items():
            ch, a, ln = runs[key]
            k = rng.choice(len(a), n, p=ln / ln.sum())
            cs.extend(ch[k])
            ps.extend(a[k] + (rng.random(n) * ln[k]).astype(int))
        st = site_stats(fg.gene_classes(cs, ps), lfc, keep)
        for cl, (n_, med, up) in st.items():
            rows.append((s, cl, it, n_, med, up))
    N = pd.DataFrame(rows, columns=["set", "class", "perm", "n_genes", "null_median", "null_pct_up"])
    print(f"  {s}: {N_PERM} permutations in {time.time() - t0:.0f} s")
    tests = []
    for cl, (n_, med, up) in obs.items():
        x = N[(N["class"] == cl) & N.null_median.notna()]
        if n_ < 3 or len(x) < 100:
            continue
        base = dict(set=s, carrier=LINE[gt], **{"class": cl}, n_targets=n_, n_perm=len(x))
        tests.append(dict(base, test="site permutation: median log2FC", observed=med, null_mean=x.null_median.mean(),
                          null_lo=x.null_median.quantile(0.025), null_hi=x.null_median.quantile(0.975),
                          P=emp_p(med, x.null_median.to_numpy())))
        tests.append(dict(base, test="site permutation: % up", observed=up, null_mean=x.null_pct_up.mean(),
                          null_lo=x.null_pct_up.quantile(0.025), null_hi=x.null_pct_up.quantile(0.975),
                          P=emp_p(up, x.null_pct_up.to_numpy())))
    return N, tests


def chromosome_qc(genes, T):
    """median log2FC per chromosome and genotype vs all other chromosomes (Mann-Whitney, BH per genotype)."""
    rows = []
    for gt in PARENT:
        v = genes[["chrom", "compartment", f"log2FC_{gt}"]].dropna()
        for c, x in v.groupby("chrom"):
            y = v[v.chrom != c][f"log2FC_{gt}"]
            rows.append(dict(genotype=gt, line=LINE[gt], chrom=c, compartment=x.compartment.iloc[0], n_genes=len(x),
                             median_log2FC=x[f"log2FC_{gt}"].median(), mean_log2FC=x[f"log2FC_{gt}"].mean(),
                             pct_up=100 * (x[f"log2FC_{gt}"] > 0).mean(),
                             n_TE_targets=int(((T.set == "TE") & (T.chrom == c)).sum()) if gt == "WT" else np.nan,
                             n_SNP_targets=int(((T.set == "SNP") & (T.chrom == c)).sum()) if gt == "+dim2" else np.nan,
                             P_MWU=stats.mannwhitneyu(x[f"log2FC_{gt}"], y).pvalue if len(x) >= 3 else np.nan))
    Q = pd.DataFrame(rows)
    for gt in PARENT:
        k = (Q.genotype == gt) & Q.P_MWU.notna()
        Q.loc[k, "P_BH"] = bh(Q.loc[k, "P_MWU"].to_numpy())
    Q["chrom_n"] = Q.chrom.str.extract(r"^(\d+)")[0].astype(float)
    Q = Q.sort_values(["genotype", "chrom_n"]).drop(columns="chrom_n")
    Q.to_csv(os.path.join(OUT, "GENE_chromosome_log2FC.tsv"), sep="\t", index=False, float_format="%.4g")
    print("\nper-chromosome log2FC (BH < 0.05 or |median| > 0.2):")
    print(Q[(Q.P_BH < 0.05) | (Q.median_log2FC.abs() > 0.2)].round(3).to_string(index=False))


def consistency(R, alpha=0.05):
    """per set and class: BH P of every test side by side; consistent = all tests agree (all < alpha or all >= alpha)."""
    x = R[R["class"] != "all ≤3 kb"].copy()
    W = x.pivot_table(index=["set", "class"], columns="test", values="P_BH", aggfunc="first")
    sig = (W < alpha)
    C = W.reset_index()
    C.insert(2, "n_targets", x.groupby(["set", "class"]).n_targets.max().reindex(W.index).to_numpy())
    C["n_tests"] = W.notna().sum(axis=1).to_numpy()
    C["n_significant"] = sig.sum(axis=1).to_numpy()
    C["consistent"] = (C.n_significant == 0) | (C.n_significant == C.n_tests)
    C["significant_tests"] = [", ".join(t for t in W.columns if r[t]) for _, r in sig.iterrows()]
    C.to_csv(os.path.join(OUT, "GENE_test_consistency.tsv"), sep="\t", index=False, float_format="%.4g")
    bad = C[~C.consistent]
    print("\ntest consistency (BH < 0.05): " + ("all classes consistent" if bad.empty else
          "INCONSISTENT in " + "; ".join(f"{r.set} {r['class']}: {r.n_significant}/{r.n_tests} significant "
                                          f"({r.significant_tests})" for _, r in bad.iterrows())))


# ---------------------------------------------------------------------------------------------------- main
def main():
    import sys
    global MIN_CPM_FILTER, OUT
    if len(sys.argv) > 1 and sys.argv[1] == "nocpm":
        MIN_CPM_FILTER = False
        OUT = os.path.join(LOCAL_OUT, "GENE_nocpm")
    print(f"CPM filter: {MIN_CPM_FILTER}  -> {OUT}")
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(SEED)
    genes, feats = read_genes()
    genes["te_near"] = te_near(genes)
    genes = rna(genes)
    for gt in PARENT:
        genes[f"log2FC_{gt}_all"] = genes[f"log2FC_{gt}"]                  # every gene with a value (other line, iii)
        if MIN_CPM_FILTER:                                                 # tested genes: expressed in this comparison
            genes.loc[~genes[f"cpm_expressed_{gt}"], [f"log2FC_{gt}", f"padj_{gt}"]] = np.nan
        print(f"  {gt}: {int(genes[f'log2FC_{gt}'].notna().sum())} genes tested "
              f"({int(genes[f'log2FC_{gt}_all'].notna().sum())} with a DESeq2 value)")
        # robust z per comparison (iii): (log2FC - median) / (1.4826 MAD), median / MAD of the tested genes,
        # defined for every gene with a value
        ref = genes[f"log2FC_{gt}"].dropna()
        v = genes[f"log2FC_{gt}_all"]
        genes[f"z_{gt}"] = (v - ref.median()) / (1.4826 * (ref - ref.median()).abs().median())
    sc2, ins_all, snps = sites()
    if os.path.exists(CHIP_GENES):                   # per-gene ChIP change (CHIP_11, genome z, evolved - parent)
        cg = pd.read_csv(CHIP_GENES, sep="\t", low_memory=False)
        cg = cg[cg.set == "all genes"].drop_duplicates("gene").set_index("gene")
        for c in [c for c in cg.columns if c.startswith("delta_")]:
            genes[f"chip_{c}"] = cg[c].reindex(genes.index)
    else:
        print(f"  NOTE: {CHIP_GENES} not found (CHIP_11) -> no ChIP columns")
    V = novel_svs(ins_all)
    struct = V[V.svtype != "INS"]

    # controls: no new insertion / SNP near the gene
    pts = {}
    for c, p in pd.concat([ins_all[["chrom", "pos"]], snps[["chrom", "pos"]],
                           V[V.svtype == "INS"][["chrom", "start"]].rename(columns={"start": "pos"})]) \
            .groupby("chrom").pos:
        pts[c] = p.astype(int).to_numpy()
    genes["excluded_as_control"] = near_any(genes, pts, EXCL_BP) | overlaps_iv(genes, struct, EXCL_BP)
    for gt in SV_SAMPLE:
        genes[f"in_novel_DUP_DEL_{gt}"] = overlaps_iv(genes, struct[struct.genotype == gt], 0)
    genes.reset_index().rename(columns={"index": "gene"}).to_csv(os.path.join(OUT, "GENE_all_genes.tsv"), sep="\t",
                                                                  index=False, float_format="%.5g")

    # targets
    rows = []
    for r in sc2.itertuples():
        for gid, pos, dd in classify(genes, feats, r.chrom, r.pos):
            rows.append(dict(set="TE", gene=gid, pos=pos, distance=dd, site=r.site))
    for gt, smp in SNP_SAMPLE.items():
        for r in snps[snps["sample"] == smp].itertuples():
            for gid, pos, dd in classify(genes, feats, r.chrom, r.pos):
                rows.append(dict(set="SNP" if gt == "+dim2" else "SNP (WT R3 SC2, not tested)", gene=gid, pos=pos,
                                 distance=dd, site=f"SNP {r.ref}>{r.alt} {r.chrom}:{r.pos} {r.sharing}"))
    T = pd.DataFrame(rows)
    T["class"] = T.pos.map(POS2CLASS)
    T["prio"] = T["class"].map({c: i for i, c in enumerate(CLASSES)})
    T = T.sort_values(["set", "gene", "prio", "distance"]).drop_duplicates(["set", "gene"]).drop(columns="prio")
    for c in ["chrom", "compartment", "te_near", "product"] + [f"TPM_{p}" for p in PARENT.values()]:
        T[c] = T.gene.map(genes[c])
    for s, gt in list(SETS.items()) + [("SNP (WT R3 SC2, not tested)", "WT")]:
        k = T.set == s
        T.loc[k, "carrier"] = LINE[gt]
        T.loc[k, "log2FC_carrier"] = T.loc[k, "gene"].map(genes[f"log2FC_{gt}"])
        T.loc[k, "padj_carrier"] = T.loc[k, "gene"].map(genes[f"padj_{gt}"])
        T.loc[k, "log2FC_other"] = T.loc[k, "gene"].map(genes[f"log2FC_{OTHER[gt]}_all"])
        T.loc[k, "z_carrier"] = T.loc[k, "gene"].map(genes[f"z_{gt}"])
        T.loc[k, "z_other"] = T.loc[k, "gene"].map(genes[f"z_{OTHER[gt]}"])
        T.loc[k, "in_novel_DUP_DEL"] = T.loc[k, "gene"].map(genes[f"in_novel_DUP_DEL_{gt}"])
    for s_, gt_ in list(SETS.items()) + [("SNP (WT R3 SC2, not tested)", "WT")]:
        k = T.set == s_
        T.loc[k, "TPM_parent"] = T.loc[k, "gene"].map(genes[f"TPM_{PARENT[gt_]}"])
        T.loc[k, "TPM_evolved"] = T.loc[k, "gene"].map(genes[f"TPM_{EVOLVED[gt_]}"])
        for m in MARKS:
            c = f"chip_delta_{gt_}_{m}"
            if c in genes:
                T.loc[k, f"chip_delta_{m}"] = T.loc[k, "gene"].map(genes[c])
    T.to_csv(os.path.join(OUT, "GENE_targets.tsv"), sep="\t", index=False, float_format="%.5g")
    chromosome_qc(genes, T)
    print("target genes per set / class (with a carrier log2FC):")
    print(T[T.log2FC_carrier.notna()].groupby(["set", "class"]).size().unstack(0).to_string())

    tests, fixed_rows, null_rows, bal = [], [], [], []
    for s, gt in SETS.items():
        ot = OTHER[gt]
        t = T[(T.set == s) & T.log2FC_carrier.notna()]
        if DROP_SV_TARGETS:
            print(f"{s}: target genes in a novel DUP / DEL of {LINE[gt]} left out: "
                  + (", ".join(t[t.in_novel_DUP_DEL.astype(bool)].gene) or "none"))
            t = t[~t.in_novel_DUP_DEL.astype(bool)]
        ctrl = genes.index[~genes.excluded_as_control & genes[f"log2FC_{gt}"].notna()]
        ctrl = ctrl.difference(t.gene)
        pool, dist = pools(genes, t.gene.tolist(), ctrl, gt, rng)
        t = t[t.gene.isin(pool)]
        # fixed matched set
        fx = {g: rng.choice(pool[g], N_FIXED, replace=False) for g in t.gene}
        for g, m in fx.items():
            for j, mg in enumerate(m):
                fixed_rows.append(dict(set=s, target=g, **{"class": t.set_index("gene").at[g, "class"]}, k=j + 1,
                                       matched=mg, compartment=genes.at[mg, "compartment"],
                                       te_near=genes.at[mg, "te_near"], **{f"TPM_{PARENT[gt]}": genes.at[mg, f"TPM_{PARENT[gt]}"]},
                                       log2FC_carrier=genes.at[mg, f"log2FC_{gt}"], log2FC_other=genes.at[mg, f"log2FC_{ot}_all"],
                                       z_carrier=genes.at[mg, f"z_{gt}"], z_other=genes.at[mg, f"z_{ot}"],
                                       pool_max_distance=dist[g]))
        # balance
        allpool = np.unique(np.concatenate([pool[g] for g in t.gene]))
        fxg = np.concatenate([fx[g] for g in t.gene])
        for lab, gg in (("targets", t.gene.to_numpy()), ("fixed matched", fxg), ("pools (unique genes)", allpool),
                        ("all controls", ctrl.to_numpy())):
            bal.append(dict(set=s, gene_set=lab, n=len(gg), median_TPM_parent=np.median(genes.loc[gg, f"TPM_{PARENT[gt]}"]),
                            pct_expressed_parent=100 * genes.loc[gg, f"expressed_{PARENT[gt]}"].mean(),
                            median_te_near=np.median(genes.loc[gg, "te_near"]),
                            pct_accessory=100 * (genes.loc[gg, "compartment"] == "accessory").mean()))
        # per class (+ all classes within 3 kb = every class except far upstream)
        lfc = genes[f"log2FC_{gt}"]
        for cl in CLASSES + ["all ≤3 kb"]:
            tc = t[t["class"] != "far upstream"] if cl == "all ≤3 kb" else t[t["class"] == cl]
            if len(tc) < 3:
                continue
            obs = tc.log2FC_carrier.to_numpy()
            # resampling
            P = np.stack([pool[g] for g in tc.gene])                       # n x POOL_K
            idx = rng.integers(0, POOL_K, (N_DRAW, len(tc)))
            draws = lfc.reindex(P[np.arange(len(tc)), idx].ravel()).to_numpy().reshape(N_DRAW, len(tc))
            nm, nu = np.median(draws, axis=1), 100 * (draws > 0).mean(axis=1)
            null_rows.append(pd.DataFrame({"set": s, "class": cl, "draw": np.arange(N_DRAW), "null_median": nm,
                                           "null_pct_up": nu}))
            base = dict(set=s, carrier=LINE[gt], **{"class": cl}, n_targets=len(tc))
            tests.append(dict(base, test="resampling: median log2FC", observed=np.median(obs),
                              null_mean=nm.mean(), null_lo=np.percentile(nm, 2.5), null_hi=np.percentile(nm, 97.5),
                              P=emp_p(np.median(obs), nm)))
            ou = 100 * (obs > 0).mean()
            tests.append(dict(base, test="resampling: % up", observed=ou, null_mean=nu.mean(),
                              null_lo=np.percentile(nu, 2.5), null_hi=np.percentile(nu, 97.5), P=emp_p(ou, nu)))
            # fixed
            m = np.concatenate([fx[g] for g in tc.gene])
            mv = lfc.reindex(m).to_numpy()
            tests.append(dict(base, test="fixed: log2FC Mann-Whitney", n_matched=len(mv), observed=np.median(obs),
                              null_mean=np.median(mv), P=stats.mannwhitneyu(obs, mv).pvalue))
            a, b = int((obs > 0).sum()), int((mv > 0).sum())
            tests.append(dict(base, test="fixed: % up Fisher", n_matched=len(mv), observed=100 * a / len(obs),
                              null_mean=100 * b / len(mv),
                              P=stats.fisher_exact([[a, len(obs) - a], [b, len(mv) - b]])[1]))
            # paired: carrier vs other line on the same genes; D of targets vs D of matched; raw log2FC and robust z
            for met, lab in (("log2FC", ""), ("z", " [z]")):
                pr = tc[[f"{met}_carrier", f"{met}_other"]].dropna()
                if len(pr) < 3:
                    continue
                cv, ov_ = genes[f"{met}_{gt}"], genes[f"{met}_{ot}_all" if met == "log2FC" else f"z_{ot}"]
                tests.append(dict(base, test=f"paired: {LINE[gt]} vs {LINE[ot]} Wilcoxon{lab}", n_targets=len(pr),
                                  observed=np.median(pr.iloc[:, 0]), null_mean=np.median(pr.iloc[:, 1]),
                                  P=stats.wilcoxon(pr.iloc[:, 0], pr.iloc[:, 1]).pvalue))
                dt = (pr.iloc[:, 0] - pr.iloc[:, 1]).to_numpy()
                dm = (cv.reindex(m) - ov_.reindex(m)).dropna().to_numpy()
                tests.append(dict(base, test=f"paired: D (carrier - other) targets vs fixed matched, Mann-Whitney{lab}",
                                  n_targets=len(dt), n_matched=len(dm), observed=np.median(dt), null_mean=np.median(dm),
                                  P=stats.mannwhitneyu(dt, dm).pvalue))
    perm_null = []
    site_tabs = {"TE": sc2[["chrom", "pos"]],
                 "SNP": snps[snps["sample"] == SNP_SAMPLE["+dim2"]][["chrom", "pos"]].drop_duplicates()}
    for s in PERM_SETS:
        Nn, tt = site_permutation(genes, feats, site_tabs[s].reset_index(drop=True), s, SETS[s], rng)
        perm_null.append(Nn)
        tests += tt
    pd.concat(perm_null).to_csv(os.path.join(OUT, "GENE_site_permutation_null.tsv.gz"), sep="\t", index=False,
                                float_format="%.5g")
    R = pd.DataFrame(tests)
    R["P_BH"] = np.nan
    for (s, te), k in R.groupby(["set", "test"]).groups.items():
        sub = R.loc[k]
        kk = sub.index[sub["class"] != "all ≤3 kb"]
        R.loc[kk, "P_BH"] = bh(R.loc[kk, "P"].to_numpy())
    R.to_csv(os.path.join(OUT, "GENE_tests.tsv"), sep="\t", index=False, float_format="%.5g")
    consistency(R)
    pd.DataFrame(fixed_rows).to_csv(os.path.join(OUT, "GENE_matched_fixed.tsv"), sep="\t", index=False,
                                    float_format="%.5g")
    pd.concat(null_rows).to_csv(os.path.join(OUT, "GENE_resampling_null.tsv.gz"), sep="\t", index=False,
                                float_format="%.5g")
    B = pd.DataFrame(bal)
    B.to_csv(os.path.join(OUT, "GENE_balance.tsv"), sep="\t", index=False, float_format="%.4g")
    print("\nbalance:\n" + B.round(3).to_string(index=False))
    print("\n" + R.drop(columns=["carrier"]).round(4).to_string(index=False))

    # ---------------- panel a: genes at / near every new WT insertion
    hits = []
    for r in ins_all.itertuples():
        G = genes[(genes.chrom == r.chrom) & (genes.start - NEAR_BP <= r.pos) & (genes.end + NEAR_BP >= r.pos)]
        for gid, g in G.iterrows():
            if g.start <= r.pos <= g.end:
                cat, d = "inside", 0
            else:
                left = r.pos < g.start
                d = g.start - r.pos if left else r.pos - g.end
                cat = "≤3 kb 5′" if (left if g.strand == "+" else not left) else "≤3 kb 3′"
            hits.append(dict(cluster=r.cluster, chrom=r.chrom, pos=r.pos, found_in=r.found_in,
                             in_R3_SC2="R3_SC2" in r.samples, gene=gid, category=cat,
                             distance=int(d), TPM_WT_parent=genes.at[gid, "TPM_IPO323_WT_parent"],
                             expressed_WT_parent=bool(genes.at[gid, "expressed_IPO323_WT_parent"]),
                             product=g["product"]))
    H = pd.DataFrame(hits)
    keys = ["inside", "≤3 kb 5′", "≤3 kb 3′"]
    H["prio"] = H.category.map({k: i for i, k in enumerate(keys)})
    H = H.sort_values(["prio", "distance"]).drop(columns="prio")
    H.to_csv(os.path.join(OUT, "GENE_insertion_targets_all.tsv"), sep="\t", index=False, float_format="%.5g")
    hg = H.drop_duplicates("gene")
    allg = genes.TPM_IPO323_WT_parent.dropna()
    a_e, a_n = int(genes.loc[allg.index, "expressed_IPO323_WT_parent"].sum()), len(allg)   # PART2 rule (CPM)
    S = [dict(category="all genes", n_sites=np.nan, n_genes=a_n, n_expressed=a_e, median_TPM=allg.median())]
    for k in keys:
        h = hg[(hg.category == k) & hg.TPM_WT_parent.notna()]
        x = h.TPM_WT_parent
        e = int(h.expressed_WT_parent.sum())
        S.append(dict(category=k, n_sites=H[H.category == k].cluster.nunique(), n_genes=len(x), n_expressed=e,
                      median_TPM=x.median(),
                      P_Fisher=stats.fisher_exact([[e, len(x) - e], [a_e - e, a_n - a_e - (len(x) - e)]])[1],
                      P_MWU_TPM=stats.mannwhitneyu(x, allg).pvalue))
    S = pd.DataFrame(S)
    S["pct_expressed"] = 100 * S.n_expressed / S.n_genes
    S.loc[0, "n_sites"] = len(ins_all)
    S["n_sites_with_gene_within_3kb"] = [H.cluster.nunique(), np.nan, np.nan, np.nan]
    S.to_csv(os.path.join(OUT, "GENE_insertion_targets_summary.tsv"), sep="\t", index=False, float_format="%.5g")
    print("\npanel a:\n" + S.round(4).to_string(index=False))


if __name__ == "__main__":
    main()