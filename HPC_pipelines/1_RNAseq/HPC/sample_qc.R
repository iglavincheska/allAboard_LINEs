#!/usr/bin/env Rscript
# Sample-level RNA-seq QC per reference, two panels:
#   genes        TElocal gene counts (TE rows excluded); DESeq2 vst (blind), top 500 variable genes
#   TE copies    TElocal copy counts (gene rows excluded); DESeq2 vst (blind), top 500 variable copies
#                (exploratory: copy counts include EM-assigned multimapper fractions, truncated to integers)
# For each: PCA, sample-distance heatmap, replicate correlation (flag if a replicate is closer to another line).
# Colours: functional dim2 status (Signac: -dim2 #1f6e9c, +dim2 #fe9b00); shape: ancestor vs evolved single colony.
# Rscript --no-environ sample_qc.R <samples.tsv> <OUT> <outdir>
suppressMessages({library(DESeq2); library(ggplot2); library(pheatmap); library(ggrepel)})
a <- commandArgs(TRUE); st <- read.delim(a[1]); OUT <- a[2]; od <- a[3]; dir.create(od, FALSE, TRUE)
COL <- c("-dim2" = "#1f6e9c", "+dim2" = "#fe9b00")
st$line  <- sub("_R[0-9]+$", "", st$sample)
st$strain <- sub("_.*", "", st$sample)
st$construct <- grepl("_dim2_", st$sample)
st$dim2_status <- ifelse(st$strain == "IPO323", ifelse(st$construct, "+dim2", "-dim2"),
                                                ifelse(st$construct, "-dim2", "+dim2"))
st$stage <- ifelse(grepl("_parent_", st$sample), "ancestor", "evolved SC")

read_cnt <- function(s, ref, dir, te) {          # te = TRUE: keep TE rows (ids with ':'), else gene rows
  f <- file.path(OUT, dir, ref, paste0(s, ".cntTable"))
  if (!file.exists(f)) return(NULL)
  d <- read.delim(f, check.names = FALSE, quote = ""); ids <- gsub('"', "", d[[1]])
  v <- setNames(d[[2]], ids); if (te) v[grepl(":", ids)] else v[!grepl(":", ids)]
}
pcs_all <- list(); cors <- list()
run_panel <- function(ref, s, dir, te, panel, ntop) {
  l <- lapply(s$sample, read_cnt, ref = ref, dir = dir, te = te)
  if (any(vapply(l, is.null, TRUE))) { cat(panel, ref, ": count tables missing in", dir, "- panel skipped\n"); return(invisible()) }
  ids <- Reduce(union, lapply(l, names))
  m <- sapply(l, function(v) { x <- v[ids]; x[is.na(x)] <- 0; x }); rownames(m) <- ids; colnames(m) <- s$sample
  m <- round(m); m <- m[rowSums(m) >= 10, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(m, s, ~ line)
  vsd <- tryCatch(vst(dds, blind = TRUE), error = function(e) varianceStabilizingTransformation(dds, blind = TRUE))
  nt <- min(ntop, nrow(m))
  p <- plotPCA(vsd, intgroup = c("line", "dim2_status", "stage"), ntop = nt, returnData = TRUE)
  pv <- round(100 * attr(p, "percentVar"), 1); p$ref <- ref; p$panel <- panel; p$sample <- rownames(p); p$n_features <- nt
  pcs_all[[paste(ref, panel)]] <<- p
  tag <- paste0(gsub(" ", "_", panel), "_", ref)
  lab_prefix <- paste0(sub("_.*", "", ref), "_")
  g <- ggplot(p, aes(PC1, PC2, colour = dim2_status, shape = stage)) + geom_point(size = 3) +
    geom_text_repel(aes(label = sub(lab_prefix, "", sample)), size = 2.5, show.legend = FALSE) +
    scale_colour_manual(values = COL) +
    labs(title = paste0(ref, " - ", panel, " (", nt, if (te) " most variable copies)" else " most variable genes)"),
         x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)"), colour = "functional dim2", shape = NULL) +
    theme_bw(base_size = 10)
  ggsave(file.path(od, paste0("pca_", tag, ".pdf")), g, width = 6, height = 4.5)
  ggsave(file.path(od, paste0("pca_", tag, ".png")), g, width = 6, height = 4.5, dpi = 300)
  dm <- as.matrix(dist(t(assay(vsd)))); ann <- s[, c("dim2_status", "stage")]
  pheatmap(dm, annotation_col = ann, annotation_row = ann, annotation_colors = list(dim2_status = COL),
           main = paste(ref, "-", panel, "- sample distances"), fontsize = 7,
           filename = file.path(od, paste0("distances_", tag, ".pdf")), width = 7.5, height = 6.5)
  cm <- cor(assay(vsd))
  for (ln in unique(s$line)) { ss <- s$sample[s$line == ln]; x <- cm[ss, ss][upper.tri(cm[ss, ss])]
    cors[[length(cors) + 1]] <<- data.frame(ref = ref, panel = panel, line = ln, n = length(ss), min_within_r = min(x),
      mean_within_r = mean(x), max_to_other_lines_r = max(cm[ss, setdiff(s$sample, ss)])) }
}
for (ref in unique(st$ref)) {
  s <- st[st$ref == ref, ]; rownames(s) <- s$sample
  run_panel(ref, s, "3_TElocal", te = FALSE, panel = "genes", ntop = 500)
  run_panel(ref, s, "3_TElocal", te = TRUE,  panel = "TE copies", ntop = 500)
}
pc <- do.call(rbind, lapply(pcs_all, function(x) x[, c("ref", "panel", "sample", "line", "dim2_status", "stage", "PC1", "PC2", "n_features")]))
write.table(pc, file.path(od, "pca_coordinates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cr <- do.call(rbind, cors); cr$flag <- ifelse(cr$min_within_r < cr$max_to_other_lines_r, "CHECK: a replicate is closer to another line", "")
write.table(cr, file.path(od, "replicate_correlation.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(cr, row.names = FALSE)
