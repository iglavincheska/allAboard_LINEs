## ═══════════════════════════════════════════════════════════════════════════
## Figure 5, panels a-d — active LINE families in the worldwide Z. tritici panel
##   a  singleton fraction vs insertion loci per family
##   b  median copies per strain, per genetic cluster
##   c  candidate genes near non-reference active-LINE insertions
##      (needs the functional gene annotation; dropped when it is absent)
##   d  insertion maps at the four candidate loci
## Cluster structure and the gene-proximity nulls: SuppFig12.R
## ═══════════════════════════════════════════════════════════════════════════

source("WWpop_common.R")        # same folder as this script

## Own source-data directory.  WWpop_common.R points src_dir at
## SourceData_FigureSX, which SuppFig12.R also wrote into, so the two
## figures' tables landed in one folder and the release bundle could not
## tell them apart.
src_dir <- file.path(out_dir, "SourceData_Fig5")
dir.create(src_dir, recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## 6. Panels
## ---------------------------------------------------------------------------
## a
stopifnot(all(unique(fam_plot$te_group) %in% names(grp_pal)))
a_df  <- fam_plot %>% filter(singleton_frac > 0) %>%
  mutate(te_group = fct_relevel(te_group, "LINE", after = Inf)) %>% arrange(te_group)
a_foc <- a_df %>% filter(is_active) %>% mutate(fam = shorten(family))

p_a <- ggplot(a_df, aes(n_loci, singleton_frac)) +
  geom_point(aes(colour = te_group), alpha = .6, size = 1.6, stroke = 0) +
  geom_point(data = a_foc, shape = 21, size = 3.2, stroke = .7, fill = NA, colour = "black") +
  geom_text_repel(data = a_foc, aes(label = fam), size = pt_mm(fs_min), fontface = "bold",
                  family = fig_font, min.segment.length = 0, segment.size = .3,
                  box.padding = .6, seed = SEED) +
  scale_colour_manual(values = grp_pal, breaks = names(grp_pal), name = "TE group") +
  scale_x_log10() +
  labs(x = sprintf("Insertion loci per family (%d strains)", n_iso), y = "Singleton fraction") +
  guides(colour = guide_legend(override.aes = list(size = 2.2, alpha = 1))) +
  theme_fig()

## b
p_b <- ggplot(fam_cluster, aes(median_cn, reorder(cluster, median_cn), fill = family)) +
  geom_col(width = .75) +
  scale_fill_manual(values = fam_pal, name = "LINE family", drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0, .05))) +
  labs(x = "Median copies per strain", y = NULL) +
  theme_fig()

## f  (needs the functional annotation)
if (HAVE_CAT) {
lab_f <- cand %>% filter(max_freq >= .05)                  # label genes on/above the 5 % line

p_f <- ggplot(cand, aes(n_indep_j, max_freq)) +
  geom_hline(yintercept = .05, linetype = 3, colour = "grey60", linewidth = .3) +
  geom_vline(xintercept = 4,   linetype = 3, colour = "grey60", linewidth = .3) +
  geom_point(aes(colour = category, size = n_families), alpha = .85, stroke = 0) +
  geom_text_repel(data = lab_f, aes(label = str_remove(nearest_gene, "ZtIPO323_"), colour = category),
                  size = pt_mm(fs_min), fontface = "bold", family = fig_font, box.padding = .4,
                  min.segment.length = 0, segment.size = .25, max.overlaps = Inf, seed = SEED,
                  show.legend = FALSE) +
  scale_colour_manual(values = cat_pal, name = NULL, drop = TRUE) +
  scale_size_continuous(range = c(1, 3.5), breaks = 1:4, limits = c(1, 4), name = "Families") +
  scale_y_log10(labels = scales::percent, breaks = c(.005, .01, .02, .05, .1, .25)) +
  labs(x = "Independent insertion sites (recurrence)",
       y = sprintf("Max. insertion frequency (%d strains)", n_iso),
       title = sprintf("Genes within %s of active-LINE insertions", win_lab)) +
  ## Explicit guide order: with none given ggplot decides for itself and
  ## the two keys can swap, so the plot-only script and the analysis
  ## script would stack the legend differently from each other.
  guides(colour = guide_legend(override.aes = list(size = 2.2), ncol = 1,
                               order = 1),
         size = guide_legend(order = 2)) +
  theme_fig()
}

## g
strip_lab <- setNames(paste0(gene_track$molecule, " (", goi_lab[gene_track$molecule], ")"),
                      gene_track$molecule)

p_g <- ggplot() +
  geom_gene_arrow(data = gene_track, aes(xmin = start, xmax = end, y = 0, forward = forward),
                  fill = "grey85", colour = "grey30", linewidth = .25,
                  arrowhead_height = unit(2.5, "mm"), arrowhead_width = unit(1.5, "mm"),
                  arrow_body_height = unit(1.5, "mm")) +
  geom_segment(data = ins_stacked, aes(x = ins_pos, xend = ins_pos, y = 0.08, yend = y),
               colour = "grey60", linewidth = .2) +
  geom_point(data = ins_stacked, aes(ins_pos, y, fill = family),
             shape = 25, colour = "grey20", stroke = .2, size = 1.8) +
  scale_fill_manual(values = fam_pal, name = "LINE family", drop = FALSE) +
  scale_y_continuous(limits = c(-0.3, max(ins_stacked$y) + 0.3), breaks = NULL) +
  facet_wrap(~ molecule, scales = "free_x", ncol = 1, labeller = as_labeller(strip_lab)) +
  ggh4x::facetted_pos_scales(x = x_scales) +
  labs(x = "Position (bp)", y = NULL) +
  theme_fig() +
  guides(fill = guide_legend(nrow = 1, title.position = "left")) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        strip.background = element_blank(), strip.text = element_text(size = 7, hjust = .5),
        panel.spacing = unit(2, "mm"),
        ## legend under the panel, not beside it: a right-hand key takes width
        ## the four locus tracks need, and the row is shorter now
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.box.margin = margin(-2, 0, 0, 0, "mm"),
        legend.margin = margin(0, 0, 0, 0, "mm"))


## ---------------------------------------------------------------------------
## Assembly and export — old a, b, f, g  ->  a, b, c, d
## ---------------------------------------------------------------------------
ROW_H_AB_CD <- c(0.52, 0.48)   # a+b row : c+d row

row1 <- p_a + p_b + plot_layout(widths = c(1.25, 1))
row2 <- if (HAVE_CAT) p_f + p_g + plot_layout(widths = c(1.4, 1)) else p_g

fig5 <- (row1 / row2) +
  plot_layout(heights = ROW_H_AB_CD) +
  plot_annotation(tag_levels = list(letters[1:(if (HAVE_CAT) 4 else 3)]),
                  theme = theme(plot.margin = margin(8, 8, 4, 8, "mm"))) &
  theme(plot.tag = element_text(size = 8, face = "bold", family = fig_font))

## Full A4 width and two thirds of A4 height, so this PDF stacks directly
## above the MFS1 row (210 x 98 mm, one third) when the two are merged.
## Override with WWPOP_SIZE=WxH in mm and WWPOP_NAME for the file stem.
FIG_W <- 210
FIG_H <- 198
sz <- Sys.getenv("WWPOP_SIZE", "")
if (nzchar(sz)) {
  v <- suppressWarnings(as.numeric(strsplit(tolower(sz), "x")[[1]]))
  if (length(v) == 2 && !any(is.na(v))) { FIG_W <- v[1]; FIG_H <- v[2] }
  else warning("ignoring WWPOP_SIZE='", sz, "'; wanted WxH in mm")
}

out <- file.path(out_dir, Sys.getenv("WWPOP_NAME", "Figure5_top_abcd"))
ggsave(paste0(out, ".pdf"), fig5, width = FIG_W, height = FIG_H,
       units = "mm", device = cairo_pdf)
ggsave(paste0(out, ".png"), fig5, width = FIG_W, height = FIG_H,
       units = "mm", dpi = 300, bg = "white")
message("wrote ", out, ".pdf / .png  (", FIG_W, " x ", FIG_H, " mm)")

## ---------------------------------------------------------------------------
## Individual panel SVGs, for composition with the Python panels
##   WWPOP_SVG=<dir> Rscript Figure5_WWpopulation.R
## Sizes are in mm and are what the assembler reads back, so a panel keeps its
## own font sizes instead of being scaled after the fact. Override any of them
## with WWPOP_SVG_<panel>=WxH, e.g. WWPOP_SVG_a=95x58.
## ---------------------------------------------------------------------------
svg_dir <- Sys.getenv("WWPOP_SVG", "")
if (nzchar(svg_dir)) {
  dir.create(svg_dir, recursive = TRUE, showWarnings = FALSE)

  panel_size <- list(a = c(100, 58), b = c(77, 58), c = c(104, 68), d = c(73, 68))
  for (k in names(panel_size)) {
    ov <- Sys.getenv(paste0("WWPOP_SVG_", k), "")
    if (nzchar(ov)) {
      v <- suppressWarnings(as.numeric(strsplit(tolower(ov), "x")[[1]]))
      if (length(v) == 2 && !any(is.na(v))) panel_size[[k]] <- v
      else warning("ignoring WWPOP_SVG_", k, "='", ov, "'; wanted WxH in mm")
    }
  }

  ## old a, b, f, g  ->  a, b, c, d; c exists only with gene categories
  panels <- list(a = p_a, b = p_b, d = p_g)
  if (HAVE_CAT) panels$c <- p_f

  has_svglite <- requireNamespace("svglite", quietly = TRUE)
  if (!has_svglite)
    message("note: {svglite} not installed; falling back to grDevices::svg(). ",
            "install.packages('svglite') gives text metrics that match the ",
            "font actually used, which is what stops labels colliding.")
  message("panel font: ", fig_font,
          if (fig_font == "sans") "  (Arial not found by {systemfonts}; ",
          if (fig_font == "sans") "install.packages('systemfonts'))" else "")

  for (k in names(panel_size)) {
    if (is.null(panels[[k]])) {
      message("panel ", k, " not available -> no SVG written")
      next
    }
    f <- file.path(svg_dir, paste0("Figure5_panel_", k, ".svg"))
    ## NB: the panel already carries theme_fig(); adding it again here would
    ## undo each panel's own theme tweaks (p_g blanks its y axis line and
    ## ticks, for one), so the plot is saved exactly as it was built.
    if (has_svglite) {
      ggsave(f, panels[[k]], width = panel_size[[k]][1],
             height = panel_size[[k]][2], units = "mm",
             device = svglite::svglite, bg = "white")
    } else {
      ggsave(f, panels[[k]], width = panel_size[[k]][1],
             height = panel_size[[k]][2], units = "mm", device = svg)
    }
    message("wrote ", f, "  (", panel_size[[k]][1], " x ",
            panel_size[[k]][2], " mm)")
  }
  if (!HAVE_CAT)
    message("NOTE: with no gene categories the figure has panels a, b, d only; ",
            "the assembler will letter what it finds, so pass ",
            "--rows 'a,b|d' to keep the lettering contiguous.")
}

## ---------------------------------------------------------------------------
## Source data
## ---------------------------------------------------------------------------
src <- list(
  Fig5a = fam_plot %>% transmute(family = shorten(family), te_group, n_loci,
                                  singleton_frac, active_LINE = is_active),
  Fig5b = fam_cluster %>% transmute(cluster, family = as.character(family),
                                     median_copies_per_strain = median_cn, n_strains = n_strain),
  Fig5b_per_strain = cn_focal %>% transmute(iso_id, cluster, family = shorten(te_id),
                                             copies_ref_plus_nonref = copies),
  Fig5d_genes = gene_track %>% transmute(gene = molecule, label = goi_lab[molecule],
                                          start, end, strand = ifelse(forward, "+", "-")),
  Fig5d_insertions = ins_stacked %>% transmute(gene = molecule, locus, ctg,
                                                family = as.character(family), position = ins_pos,
                                                distance_to_gene_bp = dist_gene, freq)
)
if (HAVE_CAT)
  src$Fig5c <- cand %>% transmute(gene = nearest_gene, category = as.character(category),
                                   Seq.Description, n_sites, n_independent_sites = n_indep,
                                   x_jittered = n_indep_j, n_families, n_tail_sites,
                                   max_freq, tier, labelled = max_freq >= .05)

iwalk(src, ~ write_tsv(.x, file.path(src_dir, paste0(.y, ".tsv"))))
if (requireNamespace("writexl", quietly = TRUE))
  writexl::write_xlsx(src, file.path(src_dir, "SourceData_Fig5.xlsx"))
writeLines(capture.output(sessionInfo()), file.path(src_dir, "sessionInfo_Fig5.txt"))