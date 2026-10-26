#!/usr/bin/env Rscript
# DiffBind differential enrichment, evolved vs parent, one mark per call.
# Reconstructs the validated Sept-2026 approach:
#   - feature set = gap-merged union of all replicate MACS2 peaks of both lines
#   - dba.count(bSubControl = FALSE): raw ChIP counts, no input subtraction
#   - per-region offsets from the INPUT of each line (input CPM x ChIP library
#     scale, row-centred to geometric mean 1), applied with DBA_NORM_OFFSETS,
#     so local copy-number differences cancel multiplicatively
# Changes vs. the original: input counts are taken from the SAME GRanges that
# DiffBind counted (no separate multicov file -> no coordinate mismatch);
# a 0.5 pseudocount on input counts avoids zero offsets; regions where either
# input is depleted (deletion/rearrangement in the evolved line) are flagged.
# Usage: Rscript --no-environ 10_diffbind.R <OUT> <contrast WT|dim2> <mark> <threads> <fdr> <log2fold>
suppressMessages({ library(DiffBind); library(GenomicAlignments); library(Rsamtools) })

a <- commandArgs(trailingOnly = TRUE)
OUT <- a[1]; contrast <- a[2]; mark <- a[3]; threads <- as.integer(a[4])
fdr_th <- as.numeric(a[5]); lfc_th <- as.numeric(a[6])
lines <- switch(contrast,
  WT   = c(parent = "IPO323_WT_parent",   evolved = "IPO323_WT_18C_R3_SC2"),
  dim2 = c(parent = "IPO323_dim2_parent", evolved = "IPO323_dim2_18C_R2_SC1"),
  stop("unknown contrast"))
gap <- if (mark == "H3K4me2") 500 else 1000
BAM <- file.path(OUT, "2wtParent", "3_dedup")
peakfile <- file.path(OUT, "2wtParent", "6_peaksets", sprintf("%s_%s_union_d%d.bed", mark, contrast, gap))
outdir <- file.path(OUT, "2wtParent", "7_diffbind"); dir.create(outdir, FALSE, TRUE)
pre <- file.path(outdir, sprintf("%s_%s", mark, contrast))
bam <- function(l, x) file.path(BAM, sprintf("%s_%s.unique.bam", l, x))   # pipeline v2: unique (both mates MAPQ>=30) BAMs

ss <- data.frame(
  SampleID   = c(sprintf("%s_parent_R%d", mark, 1:3), sprintf("%s_evolved_R%d", mark, 1:3)),
  Condition  = rep(c("parent", "evolved"), each = 3),
  Replicate  = rep(1:3, 2),
  bamReads   = c(bam(lines[["parent"]], paste0(mark, "_R", 1:3)), bam(lines[["evolved"]], paste0(mark, "_R", 1:3))),
  ControlID  = rep(c("input_parent", "input_evolved"), each = 3),
  bamControl = rep(c(bam(lines[["parent"]], "input"), bam(lines[["evolved"]], "input")), each = 3),
  Peaks = peakfile, PeakCaller = "bed", stringsAsFactors = FALSE)
miss <- c(ss$bamReads, unique(ss$bamControl), peakfile); miss <- miss[!file.exists(miss)]
if (length(miss)) stop("missing files:\n", paste(miss, collapse = "\n"))
write.csv(ss, paste0(pre, "_samplesheet.csv"), row.names = FALSE)

db <- dba(sampleSheet = ss)
db$config$cores <- threads
db$config$singleEnd <- FALSE                      # paired-end: count fragments
db <- dba.count(db, bUseSummarizeOverlaps = TRUE, summits = FALSE, bSubControl = FALSE, filter = 0)

gr <- dba.peakset(db, bRetrieve = TRUE, score = DBA_SCORE_READS); counts_chip <- as.matrix(mcols(gr)); mcols(gr) <- NULL
cat(mark, contrast, ": regions counted =", length(gr), "\n")

# --- input counts on exactly these regions, same counting mode -------------------
in_files <- c(parent = bam(lines[["parent"]], "input"), evolved = bam(lines[["evolved"]], "input"))
se_in <- summarizeOverlaps(gr, BamFileList(in_files), mode = "IntersectionNotEmpty",
                           singleEnd = FALSE, fragments = FALSE, ignore.strand = TRUE)
in_counts <- assay(se_in)
pairs_mapped <- function(f) sum(idxstatsBam(f)$mapped) / 2
lib_in   <- sapply(in_files, pairs_mapped)
lib_chip <- sapply(ss$bamReads, pairs_mapped)

in_cpm <- sweep(in_counts + 0.5, 2, lib_in, "/") * 1e6
chip_scale <- lib_chip / exp(mean(log(lib_chip)))
off <- cbind(in_cpm[, rep("parent", 3)], in_cpm[, rep("evolved", 3)])
off <- sweep(off, 2, chip_scale, "*")
off <- off / exp(rowMeans(log(off)))
colnames(off) <- ss$SampleID
stopifnot(identical(colnames(off), db$samples$SampleID), nrow(off) == length(gr))

# --- flag input dropout (likely deletion / rearrangement relative to the parent) --
gsize <- sum(as.numeric(seqlengths(seqinfo(BamFile(in_files[1])))))
expected <- outer(width(gr) / gsize, lib_in)            # expected input fragments if uniform
in_ratio <- in_counts / expected
input_dropout <- in_ratio[, "evolved"] < 0.2 | in_ratio[, "parent"] < 0.2

db <- dba.normalize(db, method = DBA_DESEQ2, offsets = off, normalize = DBA_NORM_OFFSETS)
db <- dba.contrast(db, contrast = c("Condition", "evolved", "parent"))   # Fold = log2(evolved/parent)
db <- dba.analyze(db, method = DBA_DESEQ2, bBlacklist = FALSE, bGreylist = FALSE)
print(dba.show(db, bContrasts = TRUE))

res <- as.data.frame(dba.report(db, method = DBA_DESEQ2, th = 1, bCounts = FALSE))
key <- function(x) paste(x$seqnames, x$start, x$end)
g <- as.data.frame(gr); idx <- match(key(res), key(g))
stopifnot(!anyNA(idx))
res$input_parent_count  <- in_counts[idx, "parent"]
res$input_evolved_count <- in_counts[idx, "evolved"]
res$input_parent_ratio  <- round(in_ratio[idx, "parent"], 3)
res$input_evolved_ratio <- round(in_ratio[idx, "evolved"], 3)
res$input_dropout <- input_dropout[idx]
res$significant <- res$FDR < fdr_th & abs(res$Fold) > lfc_th
write.csv(res, paste0(pre, "_diffbind_OFFSETS.csv"), row.names = FALSE)
sig <- res[res$significant & !res$input_dropout, c("seqnames", "start", "end", "Fold", "FDR")]
sig$start <- sig$start - 1                               # back to 0-based BED
write.table(sig, sprintf("%s_sig_FDR%s_log2fold%s_OFFSETS.bed", pre, fdr_th, lfc_th),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.csv(cbind(g[, 1:3], counts_chip, input = in_counts, off), paste0(pre, "_counts_and_offsets.csv"), row.names = FALSE)

pdf(paste0(pre, "_QC.pdf"))
try(dba.plotPCA(db, DBA_CONDITION, label = DBA_REPLICATE))
try(dba.plotMA(db, method = DBA_DESEQ2))
dev.off()
saveRDS(db, paste0(pre, "_dbObj_OFFSETS.rds"))
cat(sprintf("%s %s: %d regions | FDR<%s & |log2FC|>%s: %d (%d after removing %d input-dropout regions)\n",
    mark, contrast, nrow(res), fdr_th, lfc_th, sum(res$significant), nrow(sig), sum(res$input_dropout)))
cat("\nsessionInfo:\n"); print(sessionInfo())
file.create(file.path(outdir, sprintf("%s_%s.done", mark, contrast)))
