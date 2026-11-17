#!/usr/bin/env Rscript
# RNA-seq QC for the IPO323 samples (Supplementary Fig 5): PCA of TE copies and of genes, TE fraction of the counts.
#
# Samples  the 12 IPO323 libraries mapped to the IPO323 WT parent reference: WT and +dim2 parents and the evolved
#          single colonies WT 18C R3 SC2 and +dim2 18C R2 SC1, 3 replicates each
# Input    data/05_RNAseq/FINAL/3_TElocal/IPO323_WT_parent/<sample>.cntTable
#          (TElocal --mode multi; TE copies = "<copy>:<copy>:<family>:TE", genes = quoted gene ids)
# PCA      raw counts, rounded; size factors (DESeq2 median of ratios) estimated on all features (genes + TE copies),
#          so each set is normalised to the whole library; features with >= MIN_READS reads over the 12 samples;
#          (a) all these TE copies, (b) all these genes, each variance-stabilised separately (DESeq2
#          varianceStabilizingTransformation, blind = TRUE; vst() needs >= 1000 rows with mean > 5); prcomp, centred,
#          not scaled
# TE frac  TElocal counts assigned to TE copies / all TElocal counts (genes + TEs), per sample
# Output   FINAL/local/out/RNA/IPO323_QC_PCA.tsv         set (all TEs / all genes), sample, line, genotype, stage, replicate, PC1-PC3,
#                                                         % variance PC1-PC3, n_features
#          FINAL/local/out/RNA/IPO323_QC_TE_fraction.tsv  sample, line, genotype, stage, replicate, counts_gene,
#                                                         counts_TE, TE_fraction, size_factor
# Needs    R with DESeq2
# Run      Rscript RNA_04_QC_PCA_IPO323.R
suppressPackageStartupMessages(library(DESeq2))

MIN_READS <- 10     # TE copies / genes with >= MIN_READS reads summed over the 12 samples enter the PCA

wp2 <- Sys.getenv("WP2_ROOT", "/Users/iglavinchesk/WP2")
local_out <- Sys.getenv("LOCAL_OUT", file.path(wp2, "FINAL/local/out"))
cnt_dir <- file.path(wp2, "data/05_RNAseq/FINAL/3_TElocal/IPO323_WT_parent")
out_dir <- file.path(local_out, "RNA")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

lines <- data.frame(
  line = c("IPO323_WT_parent", "IPO323_dim2_parent", "IPO323_WT_18C_R3_SC2", "IPO323_dim2_18C_R2_SC1"),
  genotype = c("WT", "+dim2", "WT", "+dim2"),
  stage = c("parent", "parent", "evolved", "evolved"))
samples <- do.call(rbind, lapply(seq_len(nrow(lines)), function(i)
  data.frame(sample = paste0(lines$line[i], "_R", 1:3), line = lines$line[i], genotype = lines$genotype[i],
             stage = lines$stage[i], replicate = paste0("R", 1:3))))
samples$line <- factor(samples$line, levels = lines$line)

read_cnt <- function(s) {
  f <- file.path(cnt_dir, paste0(s, ".cntTable"))
  if (!file.exists(f)) stop("missing ", f)
  x <- read.delim(f, check.names = FALSE, quote = "")
  setNames(x[[2]], gsub('"', "", x[[1]]))
}
cl <- lapply(samples$sample, read_cnt)
feats <- Reduce(union, lapply(cl, names))
cnt <- round(sapply(cl, function(v) { r <- v[feats]; r[is.na(r)] <- 0; r }))
rownames(cnt) <- feats
colnames(cnt) <- samples$sample
is_te <- grepl(":TE$", feats)

# TE fraction of the counts
sf <- estimateSizeFactorsForMatrix(cnt)
frac <- data.frame(samples, counts_gene = colSums(cnt[!is_te, ]), counts_TE = colSums(cnt[is_te, ]),
                   check.names = FALSE)
frac$TE_fraction <- frac$counts_TE / (frac$counts_TE + frac$counts_gene)
frac$size_factor <- sf
write.table(frac, file.path(out_dir, "IPO323_QC_TE_fraction.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(aggregate(TE_fraction ~ line, frac, function(x) round(mean(x), 4)))

# PCA: TE copies and genes, each set variance-stabilised separately with the size factors of the whole library
pca_set <- function(mat, set) {
  dds <- DESeqDataSetFromMatrix(mat, samples, design = ~ line)
  sizeFactors(dds) <- sf
  m <- assay(varianceStabilizingTransformation(dds, blind = TRUE))   # vst() needs >= 1000 rows with mean > 5
  p <- prcomp(t(m), center = TRUE, scale. = FALSE)
  ve <- 100 * p$sdev^2 / sum(p$sdev^2)
  data.frame(set = set, samples, PC1 = p$x[, 1], PC2 = p$x[, 2], PC3 = p$x[, 3],
             var_PC1 = ve[1], var_PC2 = ve[2], var_PC3 = ve[3], n_features = nrow(m), check.names = FALSE)
}
keep <- rowSums(cnt) >= MIN_READS
cat(sprintf("TE copies: %d, %d with >= %d reads; genes: %d, %d with >= %d reads (over the 12 samples)\n",
            sum(is_te), sum(is_te & keep), MIN_READS, sum(!is_te), sum(!is_te & keep), MIN_READS))
out <- rbind(pca_set(cnt[is_te & keep, ], "all TEs"), pca_set(cnt[!is_te & keep, ], "all genes"))
write.table(out, file.path(out_dir, "IPO323_QC_PCA.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
for (s in unique(out$set)) {
  o <- out[out$set == s, ]
  cat(sprintf("%s (n = %d): PC1 %.1f %%, PC2 %.1f %%\n", s, o$n_features[1], o$var_PC1[1], o$var_PC2[1]))
}
cat("Wrote", file.path(out_dir, "IPO323_QC_PCA.tsv"), "and IPO323_QC_TE_fraction.tsv\n")
