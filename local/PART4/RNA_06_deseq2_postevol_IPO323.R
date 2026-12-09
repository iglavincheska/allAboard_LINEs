#!/usr/bin/env Rscript
# IPO323 evolved single colonies vs their own parent: DESeq2 on TElocal counts (genes + TE copies), as RNA_01.
#
# Input   data/05_RNAseq/FINAL/3_TElocal/IPO323_WT_parent/<sample>_R{1,2,3}.cntTable (all lines on the WT parent assembly)
# Pairs   WT     IPO323_WT_18C_R3_SC2   vs IPO323_WT_parent
#         +dim2  IPO323_dim2_18C_R2_SC1 vs IPO323_dim2_parent
#         one DESeq2 model per pair (6 samples), so each pair has its own dispersions and size factors
# Model   rounded counts, features with < 10 reads in total (6 samples) removed, design ~ condition (parent = reference),
#         Wald test; log2 fold changes shrunk with ashr (lfcShrink type = "ashr")
# Flag    cpm_expressed = >= 1 CPM in >= 2 of 3 replicates in the parent or the evolved line
# Output  FINAL/local/out/RNA/deseq2_IPO323_postevol_{WT,dim2}.tsv
#         feature, type (gene / TE), copy, family, baseMean, log2FC (MLE), lfcSE, log2FC_shrunk, pvalue, padj,
#         cpm_expressed, raw counts per sample
# Needs   R with DESeq2 and ashr
# Run     Rscript /Users/iglavinchesk/WP2/FINAL/local/RNA_06_deseq2_postevol_IPO323.R
suppressPackageStartupMessages({
  library(DESeq2)
  library(ashr)
})

wp2 <- Sys.getenv("WP2_ROOT", "/Users/iglavinchesk/WP2")
local_out <- Sys.getenv("LOCAL_OUT", file.path(wp2, "FINAL/local/out"))
cnt_dir <- file.path(wp2, "data/05_RNAseq/FINAL/3_TElocal/IPO323_WT_parent")
out_dir <- file.path(local_out, "RNA")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

pairs <- list(WT = c(parent = "IPO323_WT_parent", evolved = "IPO323_WT_18C_R3_SC2"),
              dim2 = c(parent = "IPO323_dim2_parent", evolved = "IPO323_dim2_18C_R2_SC1"))

read_cnt <- function(s) {
  f <- file.path(cnt_dir, paste0(s, ".cntTable"))
  x <- read.delim(f, check.names = FALSE, quote = "")
  setNames(x[[2]], gsub('"', "", x[[1]]))
}

for (g in names(pairs)) {
  p <- pairs[[g]]
  samples <- data.frame(sample = c(paste0(p["parent"], "_R", 1:3), paste0(p["evolved"], "_R", 1:3)),
                        condition = factor(rep(c("parent", "evolved"), each = 3), levels = c("parent", "evolved")))
  cl <- lapply(samples$sample, read_cnt)
  feats <- Reduce(union, lapply(cl, names))
  cnt <- sapply(cl, function(v) { r <- v[feats]; r[is.na(r)] <- 0; r })
  rownames(cnt) <- feats
  colnames(cnt) <- samples$sample
  cnt <- round(cnt)

  keep <- rowSums(cnt) >= 10
  cat(sprintf("%s: %d features, %d with >= 10 reads in total\n", g, nrow(cnt), sum(keep)))
  dds <- DESeqDataSetFromMatrix(cnt[keep, ], samples, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("condition", "evolved", "parent"))
  shr <- lfcShrink(dds, coef = "condition_evolved_vs_parent", type = "ashr", quiet = TRUE)

  cpm <- t(t(cnt) / colSums(cnt) * 1e6)
  expr <- (rowSums(cpm[, samples$condition == "parent"] >= 1) >= 2) |
          (rowSums(cpm[, samples$condition == "evolved"] >= 1) >= 2)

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
  f_out <- file.path(out_dir, sprintf("deseq2_IPO323_postevol_%s.tsv", g))
  write.table(out, f_out, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("Wrote", f_out, "\n")
}
