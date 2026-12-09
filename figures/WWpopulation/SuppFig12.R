## ═══════════════════════════════════════════════════════════════════════════
## Supplementary Figure 12 — cluster structure and gene proximity of the active LINE families
##   a  mean chi-square residual per genetic cluster and family
##   b  mean distance of active-LINE loci to the closest gene vs random placement
##   c  fraction of loci within WIN of a gene vs three nulls
##
## The permutations below are the slowest step of the analysis
## (N_PERM = 1000 placements, N_RESAMPLE = 5000 resamplings).
## ═══════════════════════════════════════════════════════════════════════════

source("WWpop_common.R")        # same folder as this script

## Own source-data directory.  WWpop_common.R points src_dir at
## SourceData_FigureSX, which Figure5_WWpopulation.R also writes into,
## so sharing it puts two figures' tables in one folder and makes the
## release bundle mislabel them.
src_dir <- file.path(out_dir, "SourceData_SuppFig12")
dir.create(src_dir, recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## Permutation tests (panels b and c)
## ---------------------------------------------------------------------------
## (d) mean distance to the closest gene vs random genomic placement
d2g <- function(A, ...) mean(mcols(distanceToNearest(A, genes_gr, ignore.strand = TRUE))$distance)

set.seed(SEED)
pt_random <- permTest(A = active_gr, ntimes = N_PERM,
                      randomize.function = randomizeRegions, genome = genome_gr,
                      allow.overlaps = TRUE, evaluate.function = d2g, verbose = FALSE)

## (e) fraction of loci within WIN of a gene vs three nulls
prox_frac <- function(gr) mean(overlapsAny(gr, genes_gr + WIN, ignore.strand = TRUE))
obs <- prox_frac(active_gr)

# size-matched null; with replacement when the comparison set is not larger than n
resample_to <- function(gr, n = length(active_gr), nt = N_RESAMPLE)
  replicate(nt, prox_frac(gr[sample.int(length(gr), n, replace = length(gr) <= n)]))

set.seed(SEED)
rand_null <- replicate(N_PERM, prox_frac(
  randomizeRegions(active_gr, genome = genome_gr, allow.overlaps = TRUE)))

null_df <- bind_rows(
  tibble(comparison = "vs random",      value = rand_null),
  tibble(comparison = "vs other TEs",   value = resample_to(otherTE_gr)),
  tibble(comparison = "vs other LINEs", value = resample_to(otherLINE_gr))
) %>% mutate(comparison = fct_inorder(comparison))

pvals <- null_df %>% group_by(comparison) %>%
  summarise(n_null = n(), null_mean = mean(value),
            p = (sum(value <= obs) + 1) / (n() + 1), .groups = "drop") %>%   # one-sided, lower tail
  mutate(plab = ifelse(p <= 1 / (n_null + 1), sprintf("p < %s", signif(1 / n_null, 1)),
                       paste0("p = ", signif(p, 2))))

## ---------------------------------------------------------------------------
## 6. Panels
## ---------------------------------------------------------------------------
## c
ht_c <- Heatmap(cm, name = "mean χ²\nresidual",
  col = colorRamp2(c(-2, 0, 2), c("#92c051", "white", "#e6a2a6")),
  cluster_columns = FALSE, cluster_rows = TRUE,
  row_dend_width = unit(6, "mm"), row_dend_gp = gpar(lwd = .4),
  row_names_gp = gpar(fontsize = 7, fontfamily = fig_font),
  column_names_gp = gpar(fontsize = 7, fontfamily = fig_font,
                         col = fam_pal[colnames(cm)], fontface = "bold"),
  rect_gp = gpar(col = "white", lwd = .5),
  cell_fun = function(j, i, x, y, w, h, fill)
    grid.text(sprintf("%.1f", cm[i, j]), x, y, gp = gpar(fontsize = 7, fontfamily = fig_font)),
  heatmap_legend_param = list(at = -2:2,
    title_gp  = gpar(fontsize = 7, fontface = "bold", fontfamily = fig_font),
    labels_gp = gpar(fontsize = fs_min, fontfamily = fig_font),
    legend_height = unit(22, "mm"), grid_width = unit(2.5, "mm")))
p_c <- wrap_elements(full = grid.grabExpr(draw(ht_c, merge_legend = TRUE)))

## d (regioneR colour code)
ev  <- pt_random$d2g
alt <- ev$alternative
mu  <- mean(ev$permuted); sdv <- sd(ev$permuted)
a05 <- if (alt == "greater") quantile(ev$permuted, .95) else quantile(ev$permuted, .05)
rej <- tibble(x = if (alt == "greater") seq(a05, max(ev$permuted, a05 + 3 * sdv), length.out = 100)
                  else seq(min(ev$permuted, a05 - 3 * sdv), a05, length.out = 100)) %>%
  mutate(y = dnorm(x, mu, sdv))
y_top <- max(dnorm(mu, mu, sdv), hist(ev$permuted, 40, plot = FALSE)$density)

p_d <- ggplot(tibble(x = ev$permuted), aes(x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 40, fill = "grey80", colour = NA) +
  geom_area(data = rej, aes(x, y), fill = "red", alpha = .25) +
  stat_function(fun = dnorm, args = list(mean = mu, sd = sdv), colour = "black", linewidth = .4) +
  geom_vline(xintercept = mu, colour = "black", linewidth = .5) +
  geom_vline(xintercept = a05, colour = "red", linewidth = .5) +
  geom_vline(xintercept = ev$observed, colour = "darkgreen", linewidth = .6) +
  annotate("segment", x = mu, xend = ev$observed, y = y_top * .93, yend = y_top * .93,
           linewidth = .25, arrow = arrow(ends = "both", length = unit(1.2, "mm"))) +
  annotate("text", x = mu, y = y_top * 1.05, label = "Ev[perm]", parse = TRUE,
           size = pt_mm(fs_min), family = fig_font) +
  annotate("text", x = a05, y = y_top * 1.05, label = "α = 0.05", hjust = -.1,
           size = pt_mm(fs_min), family = fig_font) +
  annotate("text", x = ev$observed, y = y_top * 1.05, label = "Ev[obs]", parse = TRUE,
           hjust = if (ev$observed > mu) .8 else .2, size = pt_mm(fs_min), family = fig_font) +
  scale_y_continuous(expand = expansion(mult = c(0, .02)), limits = c(0, y_top * 1.12)) +
  labs(x = "Mean distance to the closest gene (bp)", y = "Density",
       title = sprintf("p-value: %s\nZ-score: %.3f", signif(ev$pval, 2), ev$zscore)) +
  theme_fig() +
  theme(panel.border = element_rect(fill = NA, colour = "black", linewidth = .3))

## e
p_e <- ggplot(null_df, aes(value)) +
  geom_histogram(aes(y = after_stat(density)), bins = 40, fill = "grey80", colour = NA) +
  geom_density(colour = "grey30", linewidth = .3) +
  geom_vline(xintercept = obs, colour = "darkgreen", linewidth = .6) +
  geom_text(data = pvals, aes(x = obs, y = Inf, label = plab), inherit.aes = FALSE,
            hjust = -.1, vjust = 1.5, size = pt_mm(7), colour = "darkgreen", family = fig_font) +
  facet_wrap(~ comparison, scales = "free_x", nrow = 1) +
  scale_x_continuous(n.breaks = 3) +
  labs(x = sprintf("Fraction of active-LINE loci within %s of a gene", win_lab), y = "Density") +
  theme_fig() +
  theme(strip.background = element_rect(fill = "grey92", colour = "black", linewidth = .3))


## ---------------------------------------------------------------------------
## Assembly and export — old c, d, e  ->  a, b, c
## Panel a runs the full height of the left column; b and c are stacked in the
## right column. Sized for A4 (210 x 297 mm) with ~15 mm margins.
## ---------------------------------------------------------------------------
FIG_W <- 180    # mm; A4 width less ~15 mm margins each side
FIG_H <- 240    # mm; A4 height less ~28 mm top and bottom
COL_W <- c(1, 1)        # left (a) : right (b over c)
ROW_H <- c(1, 1)        # b : c within the right column

## An explicit area() design, not `p_c | (p_d / p_e)`: the operators flatten a
## nested patchwork into one grid, so `a` ends up as a plain cell instead of a
## column spanning both rows. Here `a` is stated as occupying rows 1-2 of
## column 1, which patchwork cannot reinterpret.
design <- c(
  area(t = 1, l = 1, b = 2, r = 1),   # a: left column, both rows
  area(t = 1, l = 2, b = 1, r = 2),   # b: right column, top
  area(t = 2, l = 2, b = 2, r = 2)    # c: right column, bottom
)

figS12 <- p_c + p_d + p_e +
  plot_layout(design = design, widths = COL_W, heights = ROW_H) +
  plot_annotation(tag_levels = list(letters[1:3]),
                  theme = theme(plot.margin = margin(8, 8, 4, 8, "mm"))) &
  theme(plot.tag = element_text(size = 8, face = "bold", family = fig_font))

out <- file.path(out_dir, "SuppFig12_WWpopulation_clusters")
ggsave(paste0(out, ".pdf"), figS12, width = FIG_W, height = FIG_H,
       units = "mm", device = cairo_pdf)
ggsave(paste0(out, ".png"), figS12, width = FIG_W, height = FIG_H,
       units = "mm", dpi = 300, bg = "white")
message("wrote ", out, ".pdf / .png  (", FIG_W, " x ", FIG_H, " mm)")

## ---------------------------------------------------------------------------
## Source data
## ---------------------------------------------------------------------------
src <- list(
  SuppFig12a = cluster_res %>% transmute(cluster, family, mean_chisq_residual = mean_resid,
                                     n_strains = n_iso),
  SuppFig12b = tibble(statistic = "mean distance to closest gene (bp)",
                  observed = ev$observed, permuted_mean = mu, permuted_sd = sdv,
                  n_permutations = length(ev$permuted), alternative = alt,
                  p_value = ev$pval, z_score = ev$zscore,
                  n_active_LINE_loci = length(active_gr)),
  SuppFig12b_permuted = tibble(permutation = seq_along(ev$permuted), mean_distance_bp = ev$permuted),
  SuppFig12c = pvals %>% transmute(comparison = as.character(comparison),
                               observed_fraction = obs, null_mean, n_null, p_value = p,
                               window_bp = WIN, n_active_LINE_loci = length(active_gr),
                               n_other_TE_loci = length(otherTE_gr),
                               n_other_LINE_loci = length(otherLINE_gr)),
  SuppFig12c_null = null_df %>% transmute(comparison = as.character(comparison), null_fraction = value)
)

iwalk(src, ~ write_tsv(.x, file.path(src_dir, paste0(.y, ".tsv"))))
if (requireNamespace("writexl", quietly = TRUE))
  writexl::write_xlsx(src, file.path(src_dir, "SourceData_SuppFig12.xlsx"))
writeLines(capture.output(sessionInfo()), file.path(src_dir, "sessionInfo_SuppFig12.txt"))