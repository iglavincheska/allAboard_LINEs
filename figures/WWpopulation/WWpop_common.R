## ═══════════════════════════════════════════════════════════════════════════
## WWpop_common.R — shared input, derived tables and panel inputs
##
## Sourced by FigureSX_WWpopulation.R and FigureSY_WWpopulation_clusters.R.
## Everything here is cheap; the permutation tests live in the SY script,
## the only figure that needs them.
##
## Original author: Cécile Lorrain
## ═══════════════════════════════════════════════════════════════════════════

suppressPackageStartupMessages({
  library(tidyverse)
  library(GenomicRanges)
  library(regioneR)
  library(rtracklayer)
  library(ComplexHeatmap)
  library(circlize)
  library(patchwork)
  library(ggrepel)
  library(gggenes)
  library(ggh4x)
})

## ---------------------------------------------------------------------------
## 0. Paths and parameters
## ---------------------------------------------------------------------------
## Local paths (override with the WWPOP_DATA / WWPOP_OUT environment variables)
data_dir <- Sys.getenv("WWPOP_DATA", path.expand("~/WP2/data/07_population/FINAL"))
out_dir  <- Sys.getenv("WWPOP_OUT",  path.expand("~/WP2/FINAL/figures/output_renumbered"))
src_dir  <- file.path(out_dir, "SourceData_FigureSX")
dir.create(src_dir, recursive = TRUE, showWarnings = FALSE)

annot_dir <- Sys.getenv("WWPOP_ANNOT", path.expand("~/WP2/data/01_annotations"))

## The archive carries the derived subset (nine columns, the metadata
## isolates, gzipped: 56 MB rather than 1.25 GB; input_data/WWpopulation/
## README.txt records the derivation).  read.table() decompresses .gz through
## its file() connection, so nothing downstream changes.  The full table is
## preferred when the subset is absent, which keeps the working repository
## running unchanged.
f_calls    <- local({
  subset_ <- file.path(data_dir, "allIsolatesAssigned.subset.tsv.gz")
  if (file.exists(subset_)) subset_ else file.path(data_dir, "allIsolatesAssigned.tsv")
})
f_meta     <- file.path(data_dir, "Metadata_WWpopulation.txt")
f_contigs  <- file.path(data_dir, "contigs_IPO323_baril.txt")
f_gff      <- file.path(annot_dir, "z.tritici.IP0323.reannot.gff3")

## Functional gene table (gene, start, end, Seq.Description, GOs, EffectorP, SP).
## Only panel f needs the functional columns; d, e and g need coordinates only,
## which the GFF supplies. Set WWPOP_GENES to point at it explicitly.
f_genes <- Sys.getenv("WWPOP_GENES", "")
if (!nzchar(f_genes)) {
  cand_g  <- file.path(c(annot_dir, data_dir), "z.tritici.IPO323.annotations.txt")
  f_genes <- if (any(file.exists(cand_g))) cand_g[file.exists(cand_g)][1] else NA_character_
}
## A GFF handed to WWPOP_GENES is a description source, not the functional
## table: route it to f_desc instead of letting read.delim() mangle it. The
## name is not evidence -- z.tritici.IPO323.annotations.txt is itself a GFF --
## so sniff the first data line for the nine GFF columns.
looks_like_gff <- function(path) {
  ln <- tryCatch(readLines(path, n = 50, warn = FALSE),
                 error = function(e) character())
  ln <- ln[nzchar(ln) & !grepl("^#", ln)]
  if (!length(ln)) return(FALSE)
  f <- strsplit(ln[1], "\t", fixed = TRUE)[[1]]
  length(f) == 9 && grepl("^[0-9]+$", f[4]) && grepl("^[0-9]+$", f[5])
}
if (!is.na(f_genes) && file.exists(f_genes) &&
    (grepl("\\.gff3?$", f_genes, ignore.case = TRUE) || looks_like_gff(f_genes))) {
  message("NOTE: ", basename(f_genes), " is a GFF, not the functional table ",
          "-> reading it for gene descriptions instead.")
  Sys.setenv(WWPOP_DESC = f_genes)
  f_genes <- NA_character_
}
HAVE_FUNC <- !is.na(f_genes) && file.exists(f_genes)

## Fallback description source: an annotation GFF carrying Note= per gene.
## It supplies Seq.Description only -- no GOs, no EffectorP, no SP -- so the
## "Effector/Secreted protein" category of classify() is unreachable from it.
f_desc <- Sys.getenv("WWPOP_DESC", "")
if (!nzchar(f_desc)) {
  cand_d <- file.path(c(annot_dir, data_dir), "z.tritici.IPO323.annotations.gff")
  f_desc <- if (any(file.exists(cand_d))) cand_d[file.exists(cand_d)][1] else NA_character_
}
HAVE_DESC <- !HAVE_FUNC && !is.na(f_desc) && file.exists(f_desc)
## the candidate-gene panel needs categories, which either source can provide
HAVE_CAT  <- HAVE_FUNC || HAVE_DESC

need <- c(calls = f_calls, meta = f_meta, contigs = f_contigs, gff = f_gff)
miss <- need[!file.exists(need)]
if (length(miss))
  stop("missing input file(s):\n  ", paste(names(miss), miss, sep = ": ", collapse = "\n  "),
       "\nSet WWPOP_DATA / WWPOP_ANNOT to the folders holding them.")
if (!HAVE_FUNC && HAVE_DESC)
  message("NOTE: full functional table not found -> gene descriptions taken from\n  ", f_desc,
          "\n  Categories are assigned from the description text alone; EffectorP/SP calls are\n",
          "  unavailable, so the 'Effector/Secreted protein' category cannot be populated.")
if (!HAVE_FUNC && !HAVE_DESC)
  message("NOTE: functional gene annotation not found -> gene coordinates taken from the GFF; ",
          "the candidate-gene panel is skipped.")

WIN        <- 3000L      # gene-proximity window (bp), coherent with the RNA-seq analysis
N_PERM     <- 1000L      # regioneR permutations (panel d) and random placements (panel e)
N_RESAMPLE <- 5000L      # resamplings for the "other TEs" / "other LINEs" nulls (panel e)
SEED       <- 1L
win_lab    <- paste0(WIN / 1000, " kb")

focal   <- c("ZymTri_2023_family_1058", "ZymTri_2023_family_148",
             "ZymTri_2023_family_164",  "ZymTri_2023_family_1222")
shorten <- function(x) sub("ZymTri_2023_family_", "fam_", x)
## gene IDs appear as ZtIPO323_000010, gene:ZtIPO323_000010 and ...000010.1
bare <- function(x) sub("\\.\\d+$", "", sub("^(gene:|ID=)", "", x))

genes_of_interest <- c("ZtIPO323_071890", "ZtIPO323_084100", "ZtIPO323_088450", "ZtIPO323_096460")
goi_lab <- c(ZtIPO323_071890 = "Effector", ZtIPO323_084100 = "CYP51",
             ZtIPO323_088450 = "Permease", ZtIPO323_096460 = "SP")

accessory_chr <- paste0("chr_", 14:21)

## ---------------------------------------------------------------------------
## 0b. Colours and typography (matched to Fig. 2)
## ---------------------------------------------------------------------------
fam_pal <- c(fam_1058 = "#9f5691", fam_148 = "#2b9b81",
             fam_164  = "#92c051", fam_1222 = "#5a7d2a")
fam_lev <- names(fam_pal)

grp_pal <- c(DIRS = "#f4c40f", DNA = "#fe9b00", LINE = "#9f5691", LTR = "#d8443c",
             MITE = "#e87b89", `Rolling Circle` = "#1f6e9c", SINE = "#9b3441",
             TRIM = "#fbe183", Unclassified = "grey75")

signac_nofam <- c("#d8443c", "#fe9b00", "#9b3441", "#e87b89", "#1f6e9c",
                  "#633372", "#aa7aa1", "#de597c", "#f4c40f", "#fbe183", "#e6a2a6")

fig_font <- tryCatch(if ("Arial" %in% systemfonts::system_fonts()$family) "Arial" else "sans",
                     error = function(e) "sans")
fs_min <- 6                                   # no text below 6 pt
pt_mm  <- function(pt) pt / ggplot2::.pt

theme_fig <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = fig_font) +
    theme(axis.line        = element_line(linewidth = .3, colour = "black"),
          axis.ticks       = element_line(linewidth = .3, colour = "black"),
          axis.text        = element_text(size = 6, colour = "black"),
          axis.title       = element_text(size = 7),
          plot.title       = element_text(size = 7, hjust = .5),
          legend.title     = element_text(size = 7),
          legend.text      = element_text(size = 6),
          legend.key.size  = unit(3, "mm"),
          strip.background = element_rect(fill = "grey95", colour = NA),
          strip.text       = element_text(size = 7),
          plot.tag         = element_text(size = 8, face = "bold", family = fig_font))
}

## ---------------------------------------------------------------------------
## 1. Input data
## ---------------------------------------------------------------------------
allinfo  <- read.table(f_calls, header = TRUE, sep = "\t")
metadata <- read.table(f_meta, header = TRUE, sep = "\t") %>% dplyr::rename(iso_id = isolate_id)
contigs  <- read.table(f_contigs, header = TRUE, sep = "\t")

allinfo <- allinfo %>%
  semi_join(metadata, by = "iso_id") %>%
  right_join(contigs)                                   # adds chromosome names

if (HAVE_FUNC) {
  ft <- read.delim(f_genes, header = TRUE, sep = "\t")
  req <- c("gene", "start", "end")
  if (!all(req %in% names(ft)))
    stop("the functional table ", basename(f_genes), " lacks column(s): ",
         paste(setdiff(req, names(ft)), collapse = ", "),
         "\n  columns found: ", paste(head(names(ft), 8), collapse = ", "),
         "\n  It must be the gene table with gene/start/end plus ",
         "Seq.Description, GOs, EffectorP, SP.\n  For a GFF of descriptions ",
         "use WWPOP_DESC, not WWPOP_GENES.")
  key <- intersect(c("ctg", "chromosome"), intersect(names(ft), names(contigs)))
  if (!length(key))
    stop("the functional table shares no contig column with ",
         basename(f_contigs), ":\n  table: ",
         paste(head(names(ft), 8), collapse = ", "), "\n  contigs: ",
         paste(names(contigs), collapse = ", "))
  for (cc in setdiff(c("Seq.Description", "GOs", "EffectorP", "SP"), names(ft)))
    ft[[cc]] <- NA_character_
  IPO323annotations <- ft %>%
    right_join(contigs, by = key[1]) %>%
    filter(!is.na(start), !is.na(end))
} else {                       # coordinates only, from the GFF
  g0 <- as.data.frame(import(f_gff)) %>%
    filter(type == "gene") %>%
    transmute(seqid = as.character(seqnames), start, end,
              gene = gsub("gene:|ID=", "", ID))
  ## the GFF may name sequences as contigs (ctg_*) or as chromosomes (chr_*)
  if (any(g0$seqid %in% contigs$ctg)) {
    g0 <- g0 %>% dplyr::rename(ctg = seqid) %>% inner_join(contigs, by = "ctg")
  } else if (any(g0$seqid %in% contigs$chromosome)) {
    g0 <- g0 %>% dplyr::rename(chromosome = seqid) %>% inner_join(contigs, by = "chromosome")
  } else {
    stop("GFF sequence names match neither ctg nor chromosome in ", basename(f_contigs), ":\n  GFF: ",
         paste(head(unique(g0$seqid), 4), collapse = ", "), "\n  contigs: ",
         paste(head(contigs$ctg, 2), collapse = ", "), " / ",
         paste(head(contigs$chromosome, 2), collapse = ", "))
  }
  IPO323annotations <- g0 %>%
    mutate(Seq.Description = NA_character_, GOs = NA_character_,
           EffectorP = NA_character_, SP = NA_character_) %>%
    filter(!is.na(start), !is.na(end))
}
message(nrow(IPO323annotations), " genes loaded")

# right_join() adds rows with iso_id = NA for contigs without calls: do not count them
n_iso <- n_distinct(na.omit(allinfo$iso_id))

## ---------------------------------------------------------------------------
## 2. Panels a–c: population-level footprint of the active LINEs
## ---------------------------------------------------------------------------
# copies per isolate = distinct loci of each family (reference + non-reference)
cn_all <- allinfo %>%
  filter(!is.na(iso_id)) %>%
  distinct(iso_id, te_id, locus = same_insertion) %>%
  count(iso_id, te_id, name = "copies")

# isolate -> genetic cluster (one row per isolate, unassigned isolates dropped)
iso_meta <- allinfo %>%
  filter(!is.na(iso_id)) %>%
  group_by(iso_id) %>%
  summarise(cluster = na.omit(Assigned_Cluster_String)[1], .groups = "drop") %>%
  filter(!is.na(cluster), cluster != "unassigned")

## (a) singleton fraction vs number of insertion loci, all TE families (>= 20 loci)
fam_plot <- allinfo %>%
  distinct(family = te_id, te_group, locus = same_insertion, iso_id) %>%
  count(family, te_group, locus, name = "n_present") %>%
  group_by(family, te_group) %>%
  summarise(n_loci = n(), singleton_frac = mean(n_present == 1), .groups = "drop") %>%
  mutate(is_active = family %in% focal) %>%
  filter(n_loci >= 20)

## (b) median copies per strain and per cluster (zero-filled)
cn_focal <- cn_all %>%
  filter(te_id %in% focal) %>%
  complete(iso_id, te_id = focal, fill = list(copies = 0)) %>%
  inner_join(iso_meta, by = "iso_id")

fam_cluster <- cn_focal %>%
  group_by(cluster, te_id) %>%
  summarise(median_cn = median(copies), n_strain = n_distinct(iso_id), .groups = "drop") %>%
  mutate(family = factor(shorten(te_id), levels = fam_lev))

## (c) chi-square residuals (isolate x family), averaged per cluster
keep_fam <- cn_all %>% group_by(te_id) %>% summarise(mx = max(copies), .groups = "drop") %>%
  filter(mx >= 20 | te_id %in% focal) %>% pull(te_id)

Mfull <- cn_all %>%
  filter(te_id %in% keep_fam) %>%
  complete(iso_id, te_id, fill = list(copies = 0)) %>%
  pivot_wider(names_from = te_id, values_from = copies, values_fill = 0) %>%
  column_to_rownames("iso_id") %>% as.matrix()

res      <- suppressWarnings(chisq.test(Mfull)$residuals)   # descriptive residuals
res_line <- res[, focal, drop = FALSE]
colnames(res_line) <- shorten(colnames(res_line))

cluster_res <- as.data.frame(res_line) %>%
  rownames_to_column("iso_id") %>%
  inner_join(iso_meta, by = "iso_id") %>%
  pivot_longer(all_of(fam_lev), names_to = "family", values_to = "resid") %>%
  group_by(cluster, family) %>%
  summarise(mean_resid = mean(resid), n_iso = n(), .groups = "drop")

cm <- cluster_res %>%
  select(cluster, family, mean_resid) %>%
  pivot_wider(names_from = family, values_from = mean_resid) %>%
  column_to_rownames("cluster") %>% as.matrix()
cm <- cm[, fam_lev, drop = FALSE]

## ---------------------------------------------------------------------------
## 3. Panels d–e: position of active-LINE loci relative to genes
## ---------------------------------------------------------------------------
allinfo <- allinfo %>% filter(!is.na(start), !is.na(end))

genes    <- IPO323annotations
genes_gr <- GRanges(genes$ctg, IRanges(genes$start, genes$end))

ctg_len   <- allinfo %>% group_by(ctg) %>% summarise(len = max(end), .groups = "drop") %>% na.omit()
genome_gr <- GRanges(ctg_len$ctg, IRanges(1, ctg_len$len))

## the permutation tests silently return NA for every iteration when the gene
## set and the genome share no sequence names -- stop here instead
shared <- intersect(seqlevels(genes_gr), seqlevels(genome_gr))
if (!length(shared))
  stop("genes and genome use different sequence names:\n  genes: ",
       paste(head(seqlevels(genes_gr), 3), collapse = ", "), "\n  genome: ",
       paste(head(seqlevels(genome_gr), 3), collapse = ", "))
message(length(genes_gr), " gene ranges on ", length(shared), " shared sequences")

# one interval per insertion locus (median breakpoints across carrier isolates)
locus_gr <- function(df) {
  df <- df %>% group_by(ctg, locus = same_insertion) %>%
    summarise(start = median(start), end = median(end), .groups = "drop")
  GRanges(df$ctg, IRanges(df$start, df$end))
}
active_gr    <- allinfo %>% filter(te_id %in% focal) %>% locus_gr()
otherTE_gr   <- allinfo %>% filter(!te_id %in% focal) %>% locus_gr()
otherLINE_gr <- allinfo %>% filter(te_group == "LINE", !te_id %in% focal) %>% locus_gr()

## ---------------------------------------------------------------------------
## 4. Panel f: candidate genes within WIN of non-reference active-LINE insertions
## ---------------------------------------------------------------------------
nr_loci <- allinfo %>%
  filter(te_id %in% focal, ref == "non-reference") %>%
  group_by(family = te_id, locus = same_insertion, ctg, chromosome) %>%
  summarise(start = median(start), end = median(end),
            n_present = n_distinct(iso_id), .groups = "drop") %>%
  mutate(freq = n_present / n_iso)

dd <- distanceToNearest(GRanges(nr_loci$ctg, IRanges(nr_loci$start, nr_loci$end)),
                        genes_gr, ignore.strand = TRUE)
nr_loci$dist_gene <- NA_integer_; nr_loci$gene_row <- NA_integer_
nr_loci$dist_gene[queryHits(dd)] <- mcols(dd)$distance
nr_loci$gene_row[queryHits(dd)]  <- subjectHits(dd)
nr_loci$nearest_gene <- bare(genes$gene[nr_loci$gene_row])
message(sum(!is.na(nr_loci$dist_gene)), " / ", nrow(nr_loci),
        " non-redundant loci have a nearest gene; ",
        sum(!is.na(nr_loci$dist_gene) & nr_loci$dist_gene <= WIN), " within ", WIN, " bp")
if (!any(!is.na(nr_loci$dist_gene)))
  stop("no locus has a nearest gene -- genes_gr and the TE loci use different sequence names:\n  loci: ",
       paste(head(unique(nr_loci$ctg), 3), collapse = ", "), "\n  genes: ",
       paste(head(seqlevels(genes_gr), 3), collapse = ", "))

prox <- nr_loci %>% filter(dist_gene <= WIN) %>%
  group_by(family) %>%
  mutate(tail_flag = percent_rank(freq) >= 0.90) %>%    # top 10 % frequency within family
  ungroup()

recurrence <- prox %>%
  group_by(nearest_gene) %>%
  summarise(n_sites      = n_distinct(locus),
            n_families   = n_distinct(family),
            n_tail_sites = n_distinct(locus[tail_flag]),
            n_tail_fam   = n_distinct(family[tail_flag]),
            max_freq     = max(freq), .groups = "drop") %>%
  filter(n_sites >= 2, n_tail_sites >= 1) %>%
  mutate(tier = case_when(n_tail_sites >= 2 & n_tail_fam >= 2 ~ "A",
                          n_tail_sites >= 2 ~ "B", TRUE ~ "C"))

# independent insertion events: site pairs sharing > 50 % of carriers (Jaccard) count once
indep_summary <- function(g) {
  sites <- prox$locus[prox$nearest_gene == g]
  if (length(sites) < 2) return(tibble(nearest_gene = g, n_indep = length(sites), max_offJ = 0))
  car  <- allinfo %>% filter(same_insertion %in% sites) %>% distinct(locus = same_insertion, iso_id)
  sets <- split(car$iso_id, car$locus)
  k <- length(sets); J <- matrix(0, k, k)
  for (i in seq_len(k)) for (j in seq_len(k))
    J[i, j] <- length(intersect(sets[[i]], sets[[j]])) / length(union(sets[[i]], sets[[j]]))
  diag(J) <- 0
  tibble(nearest_gene = g, n_indep = k - sum(J[upper.tri(J)] > 0.5), max_offJ = max(J))
}
## without this the empty case yields a 0-column tibble and the joins below fail
EMPTY_INDEP <- tibble(nearest_gene = character(), n_indep = integer(), max_offJ = numeric())
indep <- if (nrow(recurrence)) map_dfr(unique(recurrence$nearest_gene), indep_summary) else EMPTY_INDEP

gene_meta <- IPO323annotations %>%
  transmute(nearest_gene = bare(gene), Seq.Description, GOs,
            is_effector = EffectorP %in% "Effector", is_SP = SP %in% "Y")

## descriptions joined by gene ID, not by coordinates: the description GFF may
## name its sequences differently (1, 2, ...) from the coordinate GFF
if (HAVE_DESC) {
  desc_fmt <- if (grepl("\\.gff3?$", f_desc, ignore.case = TRUE)) NULL else "gff3"
  desc_tbl <- as.data.frame(
      if (is.null(desc_fmt)) import(f_desc) else import(f_desc, format = desc_fmt)) %>%
    filter(type == "gene") %>%
    transmute(nearest_gene = bare(as.character(if ("Name" %in% names(.)) Name else ID)),
              desc_gff = as.character(Note)) %>%
    filter(!is.na(nearest_gene), nzchar(nearest_gene)) %>%
    distinct(nearest_gene, .keep_all = TRUE)
  gene_meta <- gene_meta %>%
    left_join(desc_tbl, by = "nearest_gene") %>%
    mutate(Seq.Description = coalesce(Seq.Description, desc_gff)) %>%
    select(-desc_gff)
  n_desc <- sum(!is.na(gene_meta$Seq.Description))
  message(nrow(desc_tbl), " descriptions read; ", n_desc, " of ", nrow(gene_meta),
          " annotated genes matched by ID")
  if (!n_desc)
    stop("no gene IDs matched between the coordinate GFF and ", basename(f_desc),
         ":\n  coordinates: ", paste(head(gene_meta$nearest_gene, 3), collapse = ", "),
         "\n  descriptions: ", paste(head(desc_tbl$nearest_gene, 3), collapse = ", "))
}

# functional category: ordered rules, first match wins
classify <- function(desc, go, is_eff, is_sp) {
  d <- tolower(paste(desc, go))
  case_when(
    is_eff ~ "Effector/Secreted protein",
    str_detect(d, "cyp51|lanosterol 14|sterol 14|erg11") ~ "Azole target (CYP51)",
    str_detect(d, "abc transport|efflux|ssu1|p-type atpase|mfs|substrate transporter|permease|drug") ~ "Transport/efflux",
    str_detect(d, "p450|monooxygenase|cytochrome|epoxide hydrolase|dehydrogenase|oxidase|reductase|glutathione|nmra|dioxygenase|hydroxylase") ~ "Detoxification/redox",
    str_detect(d, "polyketide|nonribosomal|terpene|methyltransferase") ~ "Secondary metabolism",
    str_detect(d, "protease|peptidase|hydrolase|lipase|glycoside|cazyme|chitin|glycosyltransferase") ~ "CAZyme/protease",
    is_sp ~ "Effector/Secreted protein",
    str_detect(d, "kinase|g-protein|guanine nucleotide|pheromone|signal|histidine kinase") ~ "Signalling",
    str_detect(d, "transcription|zinc finger|transcriptional|srebp|ecm22|hap") ~ "Transcription/regulation",
    str_detect(d, "repair|rad9|mlh1|ubiquitin|atpase|ligase|aconitate|aldolase|ribosom") ~ "Core cellular",
    TRUE ~ "Unknown/uncharacterized")
}

cat_lev <- c("Azole target (CYP51)", "CAZyme/protease", "Core cellular", "Detoxification/redox",
             "Effector/Secreted protein", "Secondary metabolism", "Signalling",
             "Transcription/regulation", "Transport/efflux")
cat_pal <- setNames(signac_nofam[seq_along(cat_lev)], cat_lev)

set.seed(SEED)
cand <- recurrence %>%
  left_join(indep, by = "nearest_gene") %>%
  left_join(gene_meta, by = "nearest_gene") %>%
  arrange(tier, desc(n_indep), desc(max_freq)) %>%
  mutate(category = classify(Seq.Description, GOs, is_effector, is_SP)) %>%
  filter(category != "Unknown/uncharacterized") %>%
  mutate(category  = factor(category, levels = cat_lev),
         n_indep_j = n_indep + runif(n(), -0.28, 0.28))          # horizontal jitter (display only)

## ---------------------------------------------------------------------------
## 5. Panel g: insertion maps at the four candidate loci
## ---------------------------------------------------------------------------
gff <- as.data.frame(import(f_gff)) %>%
  filter(type == "gene") %>%
  transmute(molecule = bare(as.character(ID)), start, end,
            forward = as.character(strand) == "+")

gene_track <- gff %>% filter(molecule %in% genes_of_interest) %>% arrange(molecule)
stopifnot(nrow(gene_track) == length(genes_of_interest))

ins_stacked <- prox %>%
  filter(nearest_gene %in% genes_of_interest) %>%
  transmute(molecule = nearest_gene, locus, ctg,
            family = factor(shorten(family), levels = fam_lev),
            ins_pos = (start + end) / 2, freq, dist_gene) %>%
  arrange(molecule, ins_pos) %>%
  group_by(molecule) %>%
  mutate(stack = cumsum(c(TRUE, diff(ins_pos) > 150))) %>%      # pile insertions < 150 bp apart
  group_by(molecule, stack) %>%
  mutate(y = 0.35 + (row_number() - 1) * 0.18) %>%
  ungroup()

flank   <- WIN + 500L
x_scales <- pmap(list(pmin(gene_track$start, gene_track$end) - flank,
                      pmax(gene_track$start, gene_track$end) + flank),
                 ~ scale_x_continuous(limits = c(..1, ..2)))     # panel order = alphabetical