#!/usr/bin/env Rscript
# IPO323 parents, +dim2 vs WT: DESeq2 on TEcount family-level counts (genes + TE families) — Supp Table S5.
#
# Input   data/05_RNAseq/FINAL/4_TEcount/IPO323_WT_parent/IPO323_{WT,dim2}_parent_R{1,2,3}.cntTable
#         (TEcount --mode multi; TE families = "<family>:<family>:TE", genes = quoted gene ids)
# Runs    1 "family"  : every TE family is its own feature
#         2 "grouped" : the passenger families (fam_148, fam_164, fam_1222) summed into one feature "passenger" and all
#                       other TE families (not fam_1058, not passenger) summed into "other_TEs"; fam_1058 = "pilot";
#                       genes unchanged (so the size factors are the same as in run 1 up to the TE rows)
# Model   rounded counts, features with < 10 reads in total removed, design ~ condition (WT = reference),
#         Wald test; log2 fold changes shrunk with ashr (lfcShrink type = "ashr"); same settings as RNA_01
# Output  FINAL/local/out/RNA/deseq2_IPO323_dim2_vs_WT_parent_TEcount.tsv
#         run, feature, type (gene / TE), baseMean, log2FC (MLE), lfcSE, log2FC_shrunk, pvalue, padj, raw counts
# Needs   R with DESeq2 and ashr
# Run     Rscript /Users/iglavinchesk/WP2/FINAL/local/RNA_07_deseq2_TEcount_family_IPO323.R
suppressPackageStartupMessages({
  library(DESeq2)
  library(ashr)
})

wp2 <- Sys.getenv("WP2_ROOT", "/Users/iglavinchesk/WP2")
local_out <- Sys.getenv("LOCAL_OUT", file.path(wp2, "FINAL/local/out"))
cnt_dir <- file.path(wp2, "data/05_RNAseq/FINAL/4_TEcount/IPO323_WT_parent")
out_dir <- file.path(local_out, "RNA")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

pilot <- "ZYMTRI_2023_FAMILY_1058"
passenger <- paste0("ZYMTRI_2023_FAMILY_", c("148", "164", "1222"))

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
rownames(cnt) <- sub(":.*:TE$", "", feats)               # "<family>:<family>:TE" -> "<family>"
colnames(cnt) <- samples$sample
cnt <- round(cnt)
is_te <- grepl(":TE$", feats)
names(is_te) <- rownames(cnt)
cat(sprintf("%d genes, %d TE families\n", sum(!is_te), sum(is_te)))
stopifnot(pilot %in% rownames(cnt), all(passenger %in% rownames(cnt)))

run_deseq <- function(m, te, run) {
  keep <- rowSums(m) >= 10
  dds <- DESeqDataSetFromMatrix(m[keep, ], samples, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("condition", "dim2", "WT"))
  shr <- lfcShrink(dds, coef = "condition_dim2_vs_WT", type = "ashr", quiet = TRUE)
  out <- data.frame(run = run, feature = rownames(m), type = ifelse(te, "TE", "gene"), baseMean = NA, log2FC = NA,
                    lfcSE = NA, log2FC_shrunk = NA, pvalue = NA, padj = NA, m, check.names = FALSE)
  i <- match(rownames(res), rownames(m))
  out$baseMean[i] <- res$baseMean
  out$log2FC[i] <- res$log2FoldChange
  out$lfcSE[i] <- res$lfcSE
  out$log2FC_shrunk[i] <- shr$log2FoldChange
  out$pvalue[i] <- res$pvalue
  out$padj[i] <- res$padj
  cat(sprintf("run %s: %d features, %d with >= 10 reads\n", run, nrow(m), sum(keep)))
  out
}

r1 <- run_deseq(cnt, is_te, "family")

other <- setdiff(rownames(cnt)[is_te], c(pilot, passenger))
cnt2 <- rbind(cnt[!is_te, , drop = FALSE],
              pilot = cnt[pilot, ],
              passenger = colSums(cnt[passenger, , drop = FALSE]),
              other_TEs = colSums(cnt[other, , drop = FALSE]))
r2 <- run_deseq(cnt2, c(rep(FALSE, sum(!is_te)), TRUE, TRUE, TRUE), "grouped")

out <- rbind(r1, r2)
f_out <- file.path(out_dir, "deseq2_IPO323_dim2_vs_WT_parent_TEcount.tsv")
write.table(out, f_out, sep = "\t", quote = FALSE, row.names = FALSE)
print(out[out$feature %in% c(pilot, passenger, "pilot", "passenger", "other_TEs"),
          c("run", "feature", "baseMean", "log2FC", "log2FC_shrunk", "padj")])
cat("Wrote", f_out, "\n")
