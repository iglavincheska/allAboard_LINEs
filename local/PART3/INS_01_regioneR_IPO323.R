#!/usr/bin/env Rscript
# Where do the new TE insertions of IPO323 WT land? Permutation tests with regioneR (Supplementary Fig 9).
#
# Insertions  unique new TE insertions of IPO323 WT (T27 populations + single colonies; TE_01_SV_TE.py):
#             local/out/TE/05.T27_TE_unique_IPO323_WT.tsv, one 1-bp region per insertion (chrom, pos), on the
#             IPO323 WT parent assembly (all annotations / ChIP peaks are on the same assembly).
# Genome      chromosomes of IPO323_WT_parent.clean.fasta (.fai). Accessory = chromosome number >= ACCESSORY_FROM.
# Features    TE    Earl Grey copies (filteredRepeats.gff) without NOT_TE (simple repeats, low complexity, ...)
#             gene  gene features of the lifted annotation (gene body: exons + introns + UTRs)
#             intergenic  genome minus TE minus gene
#             H3K4me2 / H3K9me3 / H3K27me3  WT-parent MACS2 peaks (H3K4me2 narrowPeak, H3K9me3 / H3K27me3
#                   broadPeak), consensus = bp covered by peaks in >= MIN_REPS_PEAK of the 3 replicates
# Universes   (regioneR::randomizeRegions, allow.overlaps = TRUE, not per chromosome)
#             genome  insertions placed uniformly over the genome
#             TE      insertions placed uniformly over TE bp (mask = genome minus TE)
# Tests       regioneR::permTest, NTIMES randomisations per universe, all evaluate functions on the same random
#             sets: numOverlaps (count.once) with each feature (genome: TE, gene, intergenic, marks; TE: marks),
#             insertions on accessory chromosomes, per chromosome (both universes), TE class of the TE at the site
#             (TE universe), mean Kimura distance of the TE at the site (TE universe). alternative = "auto".
#             TE at a site = the innermost (shortest) TE copy covering the position.
# Families    TE family at the site vs its share of TE bp: binomial test per family, BH-adjusted.
# Kimura      Kimura-2P (kimura80) of the TE at the site vs N_RANDOM_TE random TE bp positions; Wilcoxon rank sum.
# Outputs     local/out/INS/
#             INS_sites.tsv            per insertion: chrom, pos, inserted family, TE / gene / intergenic, TE class,
#                                      family and Kimura at the site, in H3K4me2 / H3K9me3 / H3K27me3 peaks
#             INS_permtests.tsv        universe, test, observed, permuted mean / sd / 2.5 % / 97.5 %, z, P,
#                                      alternative, n_perm, test_type, P_BH (BH within universe x test type:
#                                      feature / mark / chromosome / TE class / Kimura)
#             INS_permuted.tsv.gz      every permuted value (universe, test, iteration, value) for the histograms
#             INS_chromosomes.tsv      per chromosome: observed, expected genome / TE (mean, 2.5-97.5 %), P
#             INS_TE_classes.tsv       per TE class: observed, expected (TE universe), P
#             INS_TE_families.tsv      per TE family: insertions, share of TE bp, expected, binomial P, BH
#             INS_kimura.tsv           Kimura of the TE at the sites and at the random TE positions
#             INS_features.tsv         bp per feature (genome, TE, gene, intergenic, peaks)
# Needs       R with regioneR, GenomicRanges (Bioconductor)
# Run         Rscript INS_01_regioneR_IPO323.R     (NTIMES = 1000 for testing, 10000 for the final results)
suppressPackageStartupMessages({
  library(regioneR)
  library(GenomicRanges)
})

NTIMES <- 10000           # permutations per universe (final results; 1000 for testing)
SEED <- 1
ACCESSORY_FROM <- 14      # chromosomes >= 14 are accessory
MIN_REPS_PEAK <- 2        # consensus peaks: bp in peaks of >= 2 of the 3 replicates
N_RANDOM_TE <- 10000      # random TE positions for the Kimura comparison
NOT_TE <- c("Simple_repeat", "Low_complexity", "ARTEFACT", "Satellite", "rRNA", "tRNA", "snRNA")
MARKS <- c(H3K4me2 = "narrowPeak", H3K9me3 = "broadPeak", H3K27me3 = "broadPeak")

wp2 <- Sys.getenv("WP2_ROOT", "/Users/iglavinchesk/WP2")
local_out <- Sys.getenv("LOCAL_OUT", file.path(wp2, "FINAL/local/out"))
ins_tab <- file.path(local_out, "TE/05.T27_TE_unique_IPO323_WT.tsv")
fasta <- file.path(wp2, "data/00_genomes/post_evol_assemblies/ragtag/IPO323_WT_parent.clean.fasta")
ann <- file.path(wp2, "data/01_annotations/new_parent_assemblies")
te_gff <- file.path(ann, "IPO323_WT_parent.renamed.clean.filteredRepeats.gff")
gene_gff <- file.path(ann, "IPO323_WT_parent.renamed.clean.genesLifted.gff")
peak_dir <- file.path(wp2, "data/08_ChIPseq/FINAL/2wtParent/5_macs2")
out_dir <- file.path(local_out, "INS")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(SEED)

# ------------------------------------------------------------------ genome
fai <- paste0(fasta, ".fai")
if (file.exists(fai)) {
  sz <- read.delim(fai, header = FALSE)[, 1:2]
} else {                                                     # no .fai: lengths from the FASTA
  l <- readLines(fasta)
  h <- grep("^>", l)
  sz <- data.frame(V1 = sub("^>(\\S+).*", "\\1", l[h]),
                   V2 = vapply(seq_along(h), function(i) {
                     e <- if (i < length(h)) h[i + 1] - 1 else length(l)
                     sum(nchar(l[(h[i] + 1):e]))
                   }, numeric(1)))
}
chr_num <- function(x) suppressWarnings(as.integer(sub("_.*", "", x)))
sz <- sz[order(chr_num(sz$V1)), ]
genome <- GRanges(sz$V1, IRanges(1, sz$V2))
seqlengths(genome) <- setNames(sz$V2, sz$V1)
chroms <- as.character(seqnames(genome))
accessory <- chroms[chr_num(chroms) >= ACCESSORY_FROM]

# ------------------------------------------------------------------ annotations
read_gff <- function(path, keep) {
  g <- read.delim(path, header = FALSE, comment.char = "#", quote = "", stringsAsFactors = FALSE)
  g <- g[keep(g$V3) & g$V1 %in% chroms, ]
  GRanges(g$V1, IRanges(g$V4, g$V5), feature = g$V3,
          name = sub(".*Name=([^;]+).*", "\\1", g$V9),
          kimura = suppressWarnings(as.numeric(ifelse(grepl("kimura80=", g$V9),
                                                     sub(".*kimura80=([0-9.eE+-]+).*", "\\1", g$V9), NA))),
          seqinfo = seqinfo(genome))
}
te <- read_gff(te_gff, function(f) !f %in% NOT_TE)
te$class <- sub("/.*", "", te$feature)                       # LINE, LTR, DNA, RC, SINE, Unknown
te$class[te$class == "RC"] <- "RC/Helitron"
genes <- read_gff(gene_gff, function(f) f == "gene")
te_r <- reduce(te)
gene_r <- reduce(genes)
interg <- setdiff(genome, union(te_r, gene_r))
non_te <- setdiff(genome, te_r)

read_peaks <- function(mark, ext) {
  fs <- file.path(peak_dir, mark, "IPO323_WT_parent", sprintf("IPO323_WT_parent_%s_R%d_peaks.%s", mark, 1:3, ext))
  fs <- fs[file.exists(fs)]
  if (!length(fs)) stop("no peak files for ", mark, " in ", peak_dir)
  pk <- lapply(fs, function(f) {
    p <- read.delim(f, header = FALSE)
    p <- p[p$V1 %in% chroms, ]
    reduce(GRanges(p$V1, IRanges(p$V2 + 1, p$V3), seqinfo = seqinfo(genome)))
  })
  cv <- coverage(do.call(c, pk))
  r <- reduce(GRanges(slice(cv, lower = min(MIN_REPS_PEAK, length(pk)), rangesOnly = TRUE)))
  seqinfo(r) <- seqinfo(genome)
  r
}
peaks <- lapply(setNames(names(MARKS), names(MARKS)), function(m) read_peaks(m, MARKS[[m]]))
feats <- c(list(TE = te_r, gene = gene_r, intergenic = interg), peaks)
write.table(data.frame(feature = c("genome", names(feats)),
                       bp = c(sum(width(genome)), vapply(feats, function(x) sum(as.numeric(width(x))), 0)),
                       n_regions = c(length(genome), lengths(feats))),
            file.path(out_dir, "INS_features.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ------------------------------------------------------------------ insertions
ins <- read.delim(ins_tab, stringsAsFactors = FALSE)
ins <- ins[ins$chrom %in% chroms, ]
A <- GRanges(ins$chrom, IRanges(ins$pos, width = 1), seqinfo = seqinfo(genome))
cat(sprintf("%d insertions; genome %.1f Mb, TE %.1f Mb\n", length(A), sum(width(genome)) / 1e6,
            sum(width(te_r)) / 1e6))

# innermost TE at each position (shortest covering copy)
innermost <- function(gr) {
  h <- findOverlaps(gr, te)
  d <- data.frame(q = queryHits(h), s = subjectHits(h), w = width(te)[subjectHits(h)])
  d <- d[order(d$q, d$w), ]
  d <- d[!duplicated(d$q), ]
  out <- rep(NA_integer_, length(gr))
  out[d$q] <- d$s
  out
}
site_te <- innermost(A)
sites <- data.frame(ins[, intersect(c("cluster", "chrom", "pos", "fam_label", "found_in"), names(ins))],
                    category = ifelse(overlapsAny(A, te_r), "TE", ifelse(overlapsAny(A, gene_r), "gene",
                                                                         "intergenic")),
                    in_gene = overlapsAny(A, gene_r),
                    TE_class_at_site = te$class[site_te], TE_family_at_site = te$name[site_te],
                    TE_kimura_at_site = te$kimura[site_te],
                    accessory = as.character(seqnames(A)) %in% accessory)
for (m in names(peaks)) sites[[paste0("in_", m, "_peak")]] <- overlapsAny(A, peaks[[m]])
write.table(sites, file.path(out_dir, "INS_sites.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ------------------------------------------------------------------ evaluate functions
ov <- function(B) { force(B); function(A, ...) numOverlaps(A, B, count.once = TRUE) }
n_acc <- function(A, ...) sum(as.character(seqnames(A)) %in% accessory)
per_chrom <- lapply(setNames(chroms, paste0("chrom_", chroms)), function(cc) {
  force(cc); function(A, ...) sum(as.character(seqnames(A)) == cc)
})
classes <- sort(unique(te$class))
per_class <- lapply(setNames(classes, paste0("class_", classes)), function(cl) {
  force(cl); function(A, ...) { i <- innermost(A); sum(te$class[i] == cl, na.rm = TRUE) }
})
mean_kimura <- function(A, ...) mean(te$kimura[innermost(A)], na.rm = TRUE)

ev_genome <- c(lapply(feats, ov), list(accessory = n_acc), per_chrom)
ev_te <- c(lapply(peaks, ov), list(accessory = n_acc), per_chrom, per_class, list(mean_kimura = mean_kimura))

run <- function(universe, ev, mask) {
  cat(sprintf("permTest [%s]: %d evaluate functions x %d permutations\n", universe, length(ev), NTIMES))
  pt <- permTest(A = A, ntimes = NTIMES, genome = genome, mask = mask, randomize.function = randomizeRegions,
                 allow.overlaps = TRUE, per.chromosome = FALSE, evaluate.function = ev, alternative = "auto",
                 verbose = FALSE)
  res <- do.call(rbind, lapply(names(pt), function(k) {
    p <- pt[[k]]
    data.frame(universe = universe, test = k, observed = p$observed, perm_mean = mean(p$permuted),
               perm_sd = sd(p$permuted), perm_q025 = quantile(p$permuted, 0.025, names = FALSE),
               perm_q975 = quantile(p$permuted, 0.975, names = FALSE), z = p$zscore, P = p$pval,
               alternative = p$alternative, n_perm = p$ntimes)
  }))
  perm <- do.call(rbind, lapply(names(pt), function(k)
    data.frame(universe = universe, test = k, iteration = seq_along(pt[[k]]$permuted), value = pt[[k]]$permuted)))
  list(res = res, perm = perm)
}
r_g <- run("genome", ev_genome, NULL)
r_t <- run("TE", ev_te, non_te)
res <- rbind(r_g$res, r_t$res)
# BH within each universe x test type. One family per question, so that the correction matches the panel the tests
# are shown in and adding a test to one panel cannot move the P values of another:
#   feature     TE / gene / intergenic / accessory  (Fig 3a, Supp Fig 9b-f; where the insertions land)
#   mark        H3K4me2 / H3K9me3 / H3K27me3        (Fig 3b, Supp Fig 9g-i)
#   chromosome  per chromosome                      (Supp Fig 9a)
#   TE class    TE class at the site                (Supp Fig 9j)
#   Kimura      mean Kimura distance at the site    (Supp Fig 9l)
# accessory stays with the features: alone it would be a one-test family, where BH leaves the raw P unchanged.
MARK_TESTS <- c("H3K4me2", "H3K9me3", "H3K27me3")
res$test_type <- ifelse(grepl("^chrom_", res$test), "chromosome",
                 ifelse(grepl("^class_", res$test), "TE class",
                 ifelse(res$test %in% MARK_TESTS, "mark",
                 ifelse(grepl("kimura", res$test, ignore.case = TRUE), "Kimura", "feature"))))
res$P_BH <- ave(res$P, res$universe, res$test_type, FUN = function(p) p.adjust(p, "BH"))
write.table(res, file.path(out_dir, "INS_permtests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
gz <- gzfile(file.path(out_dir, "INS_permuted.tsv.gz"), "w")
write.table(rbind(r_g$perm, r_t$perm), gz, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz)
print(res[!grepl("^chrom_", res$test), c("universe", "test", "observed", "perm_mean", "z", "P")], row.names = FALSE)

# per chromosome (a)
pc <- res[grepl("^chrom_", res$test), ]
pc$chrom <- sub("^chrom_", "", pc$test)
chrom_tab <- do.call(rbind, lapply(chroms, function(cc) {
  g <- pc[pc$chrom == cc & pc$universe == "genome", ]
  t <- pc[pc$chrom == cc & pc$universe == "TE", ]
  data.frame(chrom = cc, accessory = cc %in% accessory, length = width(genome)[chroms == cc],
             TE_bp = sum(width(te_r[seqnames(te_r) == cc])), observed = g$observed,
             expected_genome = g$perm_mean, genome_q025 = g$perm_q025, genome_q975 = g$perm_q975, P_genome = g$P,
             expected_TE = t$perm_mean, TE_q025 = t$perm_q025, TE_q975 = t$perm_q975, P_TE = t$P)
}))
chrom_tab$P_genome_BH <- p.adjust(chrom_tab$P_genome, "BH")
chrom_tab$P_TE_BH <- p.adjust(chrom_tab$P_TE, "BH")
write.table(chrom_tab, file.path(out_dir, "INS_chromosomes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# TE classes (k)
cl <- res[res$universe == "TE" & grepl("^class_", res$test), ]
cl$class <- sub("^class_", "", cl$test)
write.table(cl[, c("class", "observed", "perm_mean", "perm_q025", "perm_q975", "z", "P", "P_BH", "alternative",
                   "n_perm")],
            file.path(out_dir, "INS_TE_classes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# TE families (l): binomial vs share of TE bp
fam_bp <- vapply(split(te, te$name), function(x) sum(as.numeric(width(reduce(x)))), numeric(1))
fam_share <- fam_bp / sum(fam_bp)
n_te <- sum(!is.na(sites$TE_family_at_site))
obs <- table(factor(sites$TE_family_at_site, levels = names(fam_share)))
fam <- data.frame(family = names(fam_share), insertions = as.integer(obs[names(fam_share)]),
                  TE_bp = as.numeric(fam_bp), share_TE_bp = as.numeric(fam_share),
                  expected = n_te * as.numeric(fam_share))
fam$fold <- fam$insertions / fam$expected
fam$P_binom <- mapply(function(k, p) binom.test(k, n_te, p)$p.value, fam$insertions, fam$share_TE_bp)
fam$P_BH <- p.adjust(fam$P_binom, "BH")
fam$class <- te$class[match(fam$family, te$name)]
fam <- fam[order(fam$P_binom), ]
write.table(fam, file.path(out_dir, "INS_TE_families.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Kimura (m): sites vs random TE positions
rnd <- randomizeRegions(GRanges(rep(chroms[1], N_RANDOM_TE), IRanges(1, width = 1), seqinfo = seqinfo(genome)),
                        genome = genome, mask = non_te, allow.overlaps = TRUE, per.chromosome = FALSE)
k_rnd <- te$kimura[innermost(rnd)]
k_site <- sites$TE_kimura_at_site
kim <- rbind(data.frame(source = "insertion site", kimura = k_site[!is.na(k_site)]),
             data.frame(source = "random TE bp", kimura = k_rnd[!is.na(k_rnd)]))
write.table(kim, file.path(out_dir, "INS_kimura.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
w <- wilcox.test(k_site, k_rnd)
cat(sprintf("Kimura: sites median %.4f (n = %d), random TE bp median %.4f (n = %d); Wilcoxon P = %.3g\n",
            median(k_site, na.rm = TRUE), sum(!is.na(k_site)), median(k_rnd, na.rm = TRUE), sum(!is.na(k_rnd)),
            w$p.value))
cat("Wrote", out_dir, "\n")
