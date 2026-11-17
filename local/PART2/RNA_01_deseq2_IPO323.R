#!/usr/bin/env Rscript
# IPO323 parents, +dim2 vs WT: DESeq2 on TElocal counts (genes + TE copies), as in the RNA-seq methods.
#
# Input   data/05_RNAseq/FINAL/3_TElocal/IPO323_WT_parent/IPO323_{WT,dim2}_parent_R{1,2,3}.cntTable
#         (TElocal --mode multi; TE copies = "<copy>:<copy>:<family>:TE", genes = quoted gene ids)
# Model   rounded counts, features with < 10 reads in total removed, design ~ condition (WT = reference),
#         Wald test; log2 fold changes shrunk with ashr (lfcShrink type = "ashr")
# Flag    cpm_expressed = >= 1 CPM in >= 2 of 3 replicates in at least one genotype (CPM within these 6 samples);
#         the TE-copy DE results in the methods are restricted to these copies
# Output  FINAL/local/out/RNA/deseq2_IPO323_dim2_vs_WT_parent.tsv
#         feature, type (gene / TE), copy, family, baseMean, log2FC (MLE), lfcSE, log2FC_shrunk, pvalue, padj,
#         cpm_expressed, raw counts per sample
# Needs   R with DESeq2 and ashr
# Run     Rscript RNA_01_deseq2_IPO323.R
suppressPackageStartupMessages({
  library(DESeq2)
  library(ashr)
})

wp2 <- Sys.getenv("WP2_ROOT", "/Users/iglavinchesk/WP2")
local_out <- Sys.getenv("LOCAL_OUT", file.path(wp2, "FINAL/local/out"))
cnt_dir <- file.path(wp2, "data/05_RNAseq/FINAL/3_TElocal/IPO323_WT_parent")
out_dir <- file.path(local_out, "RNA")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

samples <- data.frame(
  sample = c(paste0("IPO323_WT_parent_R", 1:3), paste0("IPO323_dim2_parent_R", 1:3)),
  condition = factor(rep(c("WT", "dim2"), each = 3), levels = c("WT", "dim2")))

read_cnt <- function(s) {
  f <- file.path(cnt_dir, paste0(s, ".cntTable"))
  x <- read.delim(f, check.names = FALSE, quote = "")
  setNames(x[[2]], gsub('"', "", x[[1]]))
}
cl <- lapply(samples$sample, read_cnt)
feats <- Reduce(union, lapply(cl, names))
cnt <- sapply(cl, function(v) { r <- v[feats]; r[is.na(r)] <- 0; r })
rownames(cnt) <- feats
colnames(cnt) <- samples$sample
cnt <- round(cnt)

# copies absent from the +dim2 genome (copy id ends with _<chrom>_<start+1>_<end>)
exclude_absent <- FALSE   # TRUE: drop copies absent from the +dim2 genome before DESeq2; FALSE: keep them
absent_bed <- file.path(wp2, "dim2_absent.bed")
absent <- character(0)
if (exclude_absent && file.exists(absent_bed)) {
  bed <- read.delim(absent_bed, header = FALSE, colClasses = c("character", "numeric", "numeric"))[, 1:3]
  te_ids <- sub(":.*$", "", feats)
  for (i in seq_len(nrow(bed))) {
    m <- regmatches(te_ids, regexec(paste0("_", bed[i, 1], "_(\\d+)_(\\d+)$"), te_ids))
    hit <- vapply(m, function(x) length(x) == 3 && as.numeric(x[2]) <= bed[i, 3] && as.numeric(x[3]) > bed[i, 2],
                  logical(1))
    absent <- c(absent, feats[hit & grepl(":TE$", feats)])
  }
}
cat("removed (absent from the +dim2 genome):", if (length(absent)) absent else "none (exclude_absent = FALSE)", "\n")
cnt <- cnt[!rownames(cnt) %in% absent, , drop = FALSE]
feats <- rownames(cnt)

keep <- rowSums(cnt) >= 10
cat(sprintf("%d features, %d with >= 10 reads in total\n", nrow(cnt), sum(keep)))
dds <- DESeqDataSetFromMatrix(cnt[keep, ], samples, design = ~ condition)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("condition", "dim2", "WT"))
shr <- lfcShrink(dds, coef = "condition_dim2_vs_WT", type = "ashr", quiet = TRUE)

cpm <- t(t(cnt) / colSums(cnt) * 1e6)
expr <- (rowSums(cpm[, samples$condition == "WT"] >= 1) >= 2) |
        (rowSums(cpm[, samples$condition == "dim2"] >= 1) >= 2)

is_te <- grepl(":TE$", feats)
copy <- ifelse(is_te, sub(":.*$", "", feats), NA)
family <- ifelse(is_te, sub("^[^:]*:[^:]*:([^:]*):TE$", "\\1", feats), NA)
out <- data.frame(feature = feats, type = ifelse(is_te, "TE", "gene"), copy = copy, family = family,
                  baseMean = NA, log2FC = NA, lfcSE = NA, log2FC_shrunk = NA, pvalue = NA, padj = NA,
                  cpm_expressed = expr, cnt, check.names = FALSE)
idx <- match(rownames(res), feats)
out$baseMean[idx] <- res$baseMean
out$log2FC[idx] <- res$log2FoldChange
out$lfcSE[idx] <- res$lfcSE
out$log2FC_shrunk[idx] <- shr$log2FoldChange
out$pvalue[idx] <- res$pvalue
out$padj[idx] <- res$padj
f_out <- file.path(out_dir, "deseq2_IPO323_dim2_vs_WT_parent.tsv")
write.table(out, f_out, sep = "\t", quote = FALSE, row.names = FALSE)
cat("Wrote", f_out, "\n")