### Figure S25 panels ###
#
# The CF453 chronic Western diet sci-RNA-seq dataset itself: how the nuclei were
# filtered, how the clusters were annotated, what cell types they resolve to and
# how those labels compare with the collaborator's published scANVI labels.
#
# Sections in this file:
#   S25A  UMAP of all nuclei, coloured by cell type
#   S25B  Marker detection per cluster (the evidence behind the labels)
#   S25C  Cell-type composition per animal, by sex and diet
#   S25D  Reprocessed labels against the published scANVI labels
#   S25E  The cluster filter: what was removed and under which rule
#
# Scope note. Figure 6 and Figure S24 use this cohort for diet and sex results.
# This figure is deliberately descriptive only - annotation, composition and
# quality control - and makes no claim about how cell-type abundance responds to
# diet or sex.
#
# Everything here is read from tracked repository files written by
# scripts/reports/cf453_reprocessing.R (the "rebuilt" set adopted on
# 2026-12-16; see results/current/06_western_diet_and_gene_lipid_circuitry/
# cf453_reprocessing/README.md and docs/workflow_plans/
# 00d_wdsd_zonation_preprocessing.md, "Independent reprocessing"):
#   data/cohorts/cf453/reprocessed/cluster_filter.csv      59 res-1 clusters, the
#       lineage-marker shares and median genes the filter used, and the rule that
#       removed each of the 8 clusters that were removed.
#   data/cohorts/cf453/reprocessed/cluster_annotation.csv  the 9 surviving
#       res-0.03 clusters, their size and the detection share of 15 lineage
#       markers.
#   data/cohorts/cf453/reprocessed/nuclei.csv.gz           345,861 nuclei with
#       sample, sex, diet, cell type and per-nucleus counts and genes.
#   data/cohorts/cf453/reprocessed/umap_coordinates.csv.gz UMAP of the same
#       nuclei (umap.unintegrated, 20 PCs), exported from the reprocessing run.
#   data/cohorts/cf453/cell_metadata.csv                   the collaborator's
#       published per-nucleus scANVI labels, for S25D only.
#
# S25A is skipped with a message, and the assembler draws a placeholder, if the
# UMAP coordinate export is absent; no other panel depends on it. S25A also
# writes results/current/06_western_diet_and_gene_lipid_circuitry/
# cf453_reprocessing/tables/umap_embedding_structure.csv, the numbers behind its
# subtitle: what the two hepatocyte lobes correspond to, and how strongly each
# animal's own streak follows the number of genes detected per nucleus.

## ---- locate this script's own directory ------------------------------------
FCGL_FIGDIR <- Sys.getenv("FCGL_FIGDIR", "")
if (!nzchar(FCGL_FIGDIR)) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  FCGL_FIGDIR <- if (length(.f)) dirname(normalizePath(.f[1])) else getwd()
}
source(file.path(FCGL_FIGDIR, "fcgl_paths.R"))
## ---------------------------------------------------------------------------

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

s25_repo <- FCGL_REPO
s25_dir  <- file.path(s25_repo, "data/cohorts/cf453/reprocessed")
s25_minus <- function(v) gsub("-", "\u2212", format(v, trim = TRUE))
s25_comma <- function(v) format(v, big.mark = ",", trim = TRUE)

## Group colours and labels, identical to Figure S24A so the two read together.
s25_cols <- c(female_sd = "#ff6969", female_wd = "#bf2e2e",
              male_sd = "#7ba7ff", male_wd = "#205cbc")
## Two lines rather than one: five facets of four groups across half a page put
## "F SD" and "F WD" close enough to run together on a single line.
s25_labs <- c(female_sd = "F\nSD", female_wd = "F\nWD",
              male_sd = "M\nSD", male_wd = "M\nWD")

## The five cell types, in a fixed order used by every panel below.
s25_types <- c("Hepatocytes", "Endothelial cells", "Immune cells",
               "Stellate cells", "Cholangiocytes")
s25_type_cols <- c("Hepatocytes" = "#4d4d4d", "Endothelial cells" = "#1f78b4",
                   "Immune cells" = "#33a02c", "Stellate cells" = "#e6872e",
                   "Cholangiocytes" = "#6a3d9a")

s25_nuclei <- read.csv(file.path(s25_dir, "nuclei.csv.gz"), stringsAsFactors = FALSE)
stopifnot(nrow(s25_nuclei) == 345861, length(unique(s25_nuclei$sample)) == 28)
s25_nuclei$cell_type <- factor(s25_nuclei$cell_type, levels = s25_types)
s25_nuclei$group <- factor(s25_nuclei$group, levels = names(s25_cols))
stopifnot(!anyNA(s25_nuclei$cell_type), !anyNA(s25_nuclei$group))


### Fig. S25 - UMAP of all nuclei, coloured by cell type (S25A) ###
#
# The embedding computed by cf453_reprocessing.R (2,000 variable genes, 20 PCs,
# no integration, RunUMAP on umap.unintegrated) over the nuclei that survive the
# cluster filter. One point per nucleus, drawn in a random order so no cell type
# is systematically painted over another, and rasterised at 600 dpi because a
# vector layer of 345,861 points cannot be opened in Illustrator.

s25a_path <- file.path(s25_dir, "umap_coordinates.csv.gz")
if (!file.exists(s25a_path)) {
  message("S25A skipped: ", s25a_path, " is absent. ",
          "Re-run scripts/reports/cf453_reprocessing.R and export the embedding.")
} else {
  s25a <- read.csv(s25a_path, stringsAsFactors = FALSE)
  stopifnot(all(c("X", "sample", "umap_1", "umap_2") %in% names(s25a)))
  s25a <- dplyr::inner_join(s25a, s25_nuclei[, c("X", "sample", "cell_type")],
                            by = c("X", "sample"))
  stopifnot(nrow(s25a) == nrow(s25_nuclei))
  set.seed(1)
  s25a <- s25a[sample.int(nrow(s25a)), ]

  ## Cell-type labels are placed at each type's median position rather than in a
  ## legend: at this panel width a legend costs more space than the labels do.
  s25a_lab <- s25a %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(umap_1 = median(umap_1), umap_2 = median(umap_2),
                     n = dplyr::n(), .groups = "drop")

  ## What the hepatocyte cloud's shape is, computed rather than asserted, so the
  ## subtitle below and the legend rest on a tracked file. The hepatocytes fall
  ## into two lobes and splay into one streak per animal; k-means on the two
  ## UMAP axes recovers the lobes without a hard-coded cut-off, and the streaks
  ## are scored by the correlation of each animal's own long axis with the
  ## number of genes detected. Written to
  ## results/current/06_western_diet_and_gene_lipid_circuitry/
  ## cf453_reprocessing/tables/umap_embedding_structure.csv.
  s25a_hep <- s25a %>%
    dplyr::inner_join(s25_nuclei[, c("X", "sample", "sex", "diet",
                                     "sequencing_run", "nFeature_RNA")],
                      by = c("X", "sample")) %>%
    dplyr::filter(cell_type == "Hepatocytes")
  set.seed(1)
  s25a_km <- stats::kmeans(as.matrix(s25a_hep[, c("umap_1", "umap_2")]),
                           centers = 2L, nstart = 25L)
  s25a_lobe <- s25a_km$cluster
  s25a_share <- function(fac) {
    tab <- table(fac, s25a_lobe)
    max(sum(diag(tab)), sum(diag(tab[, 2:1, drop = FALSE]))) / sum(tab)
  }
  s25a_sex_share <- s25a_share(s25a_hep$sex)
  s25a_run_share <- s25a_share(factor(s25a_hep$sequencing_run))
  s25a_diet_share <- s25a_share(s25a_hep$diet)
  ## Per animal: |r| between the leading axis of that animal's own cloud and the
  ## genes detected per nucleus.
  s25a_depth_r <- vapply(split(s25a_hep, s25a_hep$sample), function(g) {
    xy <- scale(as.matrix(g[, c("umap_1", "umap_2")]), scale = FALSE)
    abs(stats::cor(xy %*% svd(xy)$v[, 1], g$nFeature_RNA))
  }, numeric(1))
  s25a_structure <- data.frame(
    quantity = c("hepatocyte nuclei", "animals",
                 "two-lobe agreement with sex",
                 "two-lobe agreement with sequencing run",
                 "two-lobe agreement with diet",
                 "median |r|, per-animal leading UMAP axis vs genes detected",
                 "minimum of that |r| across animals",
                 "maximum of that |r| across animals"),
    value = c(nrow(s25a_hep), length(s25a_depth_r),
              round(s25a_sex_share, 4), round(s25a_run_share, 4),
              round(s25a_diet_share, 4), round(stats::median(s25a_depth_r), 4),
              round(min(s25a_depth_r), 4), round(max(s25a_depth_r), 4)))
  s25a_out <- file.path(s25_repo, "results/current",
                        "06_western_diet_and_gene_lipid_circuitry",
                        "cf453_reprocessing/tables/umap_embedding_structure.csv")
  utils::write.csv(s25a_structure, s25a_out, row.names = FALSE)
  message(sprintf(paste("S25A embedding structure: two hepatocyte lobes match sex",
                        "for %.1f%% of nuclei (sequencing run %.1f%%, diet %.1f%%);",
                        "per-animal leading axis vs genes detected median |r| = %.2f"),
                  100 * s25a_sex_share, 100 * s25a_run_share,
                  100 * s25a_diet_share, stats::median(s25a_depth_r)))

  p_s25a <- ggplot(s25a, aes(umap_1, umap_2, colour = cell_type)) +
    ggrastr::rasterise(geom_point(size = 0.05, stroke = 0, alpha = 0.35), dpi = 600) +
    geom_text(data = s25a_lab, aes(label = cell_type), colour = "black",
              size = pt(FCG$annot_small), fontface = "bold", show.legend = FALSE) +
    scale_colour_manual(values = s25_type_cols, guide = "none") +
    labs(x = "UMAP 1", y = "UMAP 2",
         title = sprintf("CF453 nuclei after filtering (n = %s)",
                         s25_comma(nrow(s25a))),
         subtitle = sprintf(paste("No integration: the two hepatocyte lobes are sex",
                                  "(%.1f%% of nuclei),\nand each animal splays along",
                                  "its own genes-detected axis"),
                            100 * s25a_sex_share)) +
    fcgl_theme_supp() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          plot.title = element_text(hjust = 0),
          plot.subtitle = element_text(size = FCG$annot_dense, hjust = 0))

  fcgl_supp_save(p_s25a, "FigS25A_cf453_umap_cell_type.pdf", SUPP$half, 68)

  ## The same embedding also appears in Figure 6A, at thumbnail size with
  ## hepatocytes black and every other cell type one grey. It is drawn there by
  ## scripts/reports/cf453_study_design_panel.R (sdp_umap_raster), from these two
  ## same files, so the main and supplementary views cannot drift apart.
}


### Fig. S25 - Marker detection per cluster (S25B) ###
#
# The evidence behind the labels, not a restatement of them. Rows are the 9
# clusters that survive the filter (resolution 0.03), columns the 15 lineage
# markers scored by cf453_reprocessing.R; the fill is the share of nuclei in
# that cluster with at least one count of that gene. The cell type in the
# right-hand strip is what the fixed rule in cf453_reprocessing.R assigns from
# these numbers: Ptprc >= 0.30 immune, else Clec4g >= 0.20 endothelial, else
# Lrat >= 0.15 stellate, else Epcam >= 0.05 with Hnf4a < 0.20 cholangiocyte,
# else Alb >= 0.80 hepatocyte.

s25b_ann <- read.csv(file.path(s25_dir, "cluster_annotation.csv"),
                     stringsAsFactors = FALSE, check.names = FALSE)
s25b_markers <- c("Alb", "Apoa2", "Hnf4a", "Ptprc", "Vsig4", "Adgre1", "Btnl9",
                  "Clec4g", "Pecam1", "Lrat", "Des", "Reln", "Krt19", "Ankrd1", "Epcam")
stopifnot(all(s25b_markers %in% names(s25b_ann)), nrow(s25b_ann) == 9,
          sum(s25b_ann$n) == nrow(s25_nuclei))

s25b_row <- sprintf("%d  (%s)", s25b_ann$cluster, s25_comma(s25b_ann$n))
s25b <- s25b_ann[, s25b_markers]
s25b$row <- factor(s25b_row, levels = rev(s25b_row))
s25b$cell_type <- factor(s25b_ann$cell_type, levels = s25_types)
s25b <- tidyr::pivot_longer(s25b, dplyr::all_of(s25b_markers),
                            names_to = "marker", values_to = "share")
s25b$marker <- factor(s25b$marker, levels = s25b_markers)

p_s25b <- ggplot(s25b, aes(marker, row, fill = share)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(aes(label = ifelse(share >= 0.05, sub("^0", "", sprintf("%.2f", share)), ""),
                colour = share > 0.55),
            size = pt(FCG$annot_dense)) +
  scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white"), guide = "none") +
  scale_fill_gradient(low = "#f2f2f2", high = "#08306b", limits = c(0, 1),
                      breaks = c(0, 0.5, 1),
                      name = "Share of nuclei\nwith at least one count") +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = "Cluster (nuclei)",
       title = "Lineage marker detection in the 9 retained clusters") +
  fcgl_theme_supp() +
  theme(axis.text.x.top = element_text(angle = 45, hjust = 0, face = "italic"),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.position = "right", legend.key.width = unit(2.6, "mm"),
        plot.title = element_text(hjust = 0))

## The assigned cell type, as a right-hand strip, so the panel shows rule and
## outcome side by side.
p_s25b_type <- ggplot(unique(s25b[, c("row", "cell_type")]),
                      aes(x = 1, y = row, fill = cell_type)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  scale_fill_manual(values = s25_type_cols, name = NULL, drop = FALSE) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  fcgl_theme_supp() +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        axis.line = element_blank(),
        legend.position = "right", legend.key.size = unit(2.6, "mm"))

p_s25b_all <- patchwork::wrap_plots(p_s25b, p_s25b_type, widths = c(1, 0.04))
fcgl_supp_save(p_s25b_all, "FigS25B_cf453_cluster_markers.pdf", SUPP$full, 48)


### Fig. S25 - Cell-type composition per animal (S25C) ###
#
# One point per mouse: the percentage of that animal's nuclei assigned to each
# cell type, grouped by sex and diet, bar = median. Descriptive; no test is
# applied and none is implied. Each facet has its own scale because hepatocytes
# are 79% of the dataset and a shared scale would flatten the other four.

## count(.drop = FALSE) only expands factors, so sample is made one here to keep
## a zero row for any cell type a mouse happens to lack; the group is then
## joined back from the sample roster rather than crossed with it.
s25c_group <- unique(s25_nuclei[, c("sample", "group")])
stopifnot(nrow(s25c_group) == 28)
s25c <- s25_nuclei %>%
  dplyr::mutate(sample = factor(sample, levels = s25c_group$sample)) %>%
  dplyr::count(sample, cell_type, .drop = FALSE) %>%
  dplyr::group_by(sample) %>%
  dplyr::mutate(pct = 100 * n / sum(n)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(sample = as.character(sample)) %>%
  dplyr::left_join(s25c_group, by = "sample")
stopifnot(nrow(s25c) == 28 * length(s25_types), !anyNA(s25c$group),
          all(abs(tapply(s25c$pct, s25c$sample, sum) - 100) < 1e-9))

p_s25c <- ggplot(s25c, aes(group, pct, colour = group)) +
  stat_summary(fun = median, geom = "crossbar", colour = "black",
               width = 0.55, linewidth = 0.3) +
  geom_point(position = position_jitter(width = 0.15, height = 0),
             size = 1.0, stroke = 0) +
  facet_wrap(~cell_type, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = s25_cols, guide = "none") +
  scale_x_discrete(labels = s25_labs) +
  scale_y_continuous(labels = s25_minus, expand = expansion(mult = c(0.08, 0.12))) +
  labs(x = NULL, y = "% of the animal's nuclei",
       title = "Cell-type composition, one point per mouse (7 per group)") +
  fcgl_theme_supp() +
  theme(strip.background = element_blank(),
        plot.title = element_text(hjust = 0))

fcgl_supp_save(p_s25c, "FigS25C_cf453_composition.pdf", SUPP$full, 40)


### Fig. S25 - Reprocessed against published labels (S25D) ###
#
# Why this panel exists: Figure 6 switched to hepatocytes selected by our own
# reprocessing on 2026-12-16, so the agreement with the collaborator's published
# scANVI labels is part of the evidence for that switch rather than a detail.
#
# Nuclei are matched on sample plus the four trailing barcode fields, which is
# unique on both sides. The published labels resolve 10 classes against our 5,
# so they are collapsed to the same five: Hep, EC, {KC, Myeloid, T, B},
# {HSC, SMC, MC}, BEC. Nuclei that our QC keeps but the published metadata does
# not carry are counted in the subtitle and are not plotted: they have no
# published label to agree or disagree with.

s25d_meta <- read.csv(file.path(s25_repo, "data/cohorts/cf453/cell_metadata.csv"),
                      stringsAsFactors = FALSE)
names(s25d_meta)[1] <- "barcode"
s25d_collapse <- c(Hep = "Hepatocytes", EC = "Endothelial cells",
                   KC = "Immune cells", Myeloid = "Immune cells",
                   T = "Immune cells", B = "Immune cells",
                   HSC = "Stellate cells", SMC = "Stellate cells",
                   MC = "Stellate cells", BEC = "Cholangiocytes")
stopifnot(setequal(unique(s25d_meta$cell_type_scanvi), names(s25d_collapse)))

s25d_key <- function(x) vapply(strsplit(x, "_", fixed = TRUE),
                               function(p) paste(utils::tail(p, 4), collapse = "_"), "")
s25d_meta$key <- paste(s25d_meta$sample, s25d_key(s25d_meta$barcode))
s25d_meta$published <- factor(unname(s25d_collapse[s25d_meta$cell_type_scanvi]),
                              levels = s25_types)
stopifnot(!anyDuplicated(s25d_meta$key))

s25d_nuc <- s25_nuclei
s25d_nuc$key <- paste(s25d_nuc$sample, s25d_nuc$X)
stopifnot(!anyDuplicated(s25d_nuc$key))

s25d <- dplyr::inner_join(s25d_nuc[, c("key", "cell_type")],
                          s25d_meta[, c("key", "published")], by = "key")
s25d_unmatched <- nrow(s25d_nuc) - nrow(s25d)
s25d_agree <- 100 * mean(as.character(s25d$cell_type) == as.character(s25d$published))

s25d_tab <- s25d %>%
  dplyr::count(published, cell_type, .drop = FALSE) %>%
  dplyr::group_by(published) %>%
  dplyr::mutate(pct = 100 * n / sum(n)) %>%
  dplyr::ungroup()

## Every disagreement is printed exactly; only the five agreeing cells, which run
## to six figures, are abbreviated, because "136,510" is wider than its tile at
## this panel width. Nothing a reader needs to count is rounded.
s25d_label <- function(n) {
  ifelse(n == 0, "",
         ifelse(n < 10000, s25_comma(n),
                paste0(formatC(n / 1000, format = "f", digits = 0), "k")))
}

p_s25d <- ggplot(s25d_tab, aes(cell_type, published, fill = pct)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = s25d_label(n), colour = pct > 55),
            size = pt(FCG$annot_dense)) +
  scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white"), guide = "none") +
  scale_fill_gradient(low = "#f2f2f2", high = "#08306b", limits = c(0, 100),
                      breaks = c(0, 50, 100), name = "% of the\npublished class") +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0), limits = rev(s25_types),
                   labels = function(v) sub(" ", "\n", v)) +
  labs(x = "This reprocessing", y = "Published scANVI label",
       title = sprintf("%.1f%% of %s matched nuclei agree",
                       s25d_agree, s25_comma(nrow(s25d))),
       subtitle = sprintf("%s further nuclei pass our QC\nand carry no published label",
                          s25_comma(s25d_unmatched))) +
  fcgl_theme_supp() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.title = element_text(hjust = 0),
        plot.subtitle = element_text(size = FCG$annot_dense, hjust = 0),
        legend.position = "right", legend.key.width = unit(2.6, "mm"))

fcgl_supp_save(p_s25d, "FigS25D_cf453_label_agreement.pdf", SUPP$half, 66)


### Fig. S25 - The cluster filter (S25E) ###
#
# Both removal rules of cf453_reprocessing.R on one pair of axes, over all 59
# resolution-1 clusters. x is the median genes per nucleus, which is the "low
# genes" rule (< 300); y is the number of lineage markers detected above their
# thresholds (Hnf4a 0.30, Ptprc 0.30, Clec4g 0.20, Lrat 0.15), which is the
# "doublet" rule (>= 2). Point area is the number of nuclei. scDblFinder was
# computed and written to cluster_filter.csv but was deliberately not used to
# remove nuclei, and is not shown here for that reason.

s25e <- read.csv(file.path(s25_dir, "cluster_filter.csv"), stringsAsFactors = FALSE)
s25e$removed[s25e$removed == ""] <- "kept"
s25e$removed <- factor(s25e$removed, levels = c("kept", "doublet", "low genes"))
stopifnot(nrow(s25e) == 59, sum(s25e$n[s25e$removed == "kept"]) == nrow(s25_nuclei))

s25e_n <- tapply(s25e$n, s25e$removed, sum)
s25e_lab <- sprintf("%s (%d clusters, %s nuclei)", levels(s25e$removed),
                    as.integer(table(s25e$removed)),
                    s25_comma(as.integer(s25e_n)))

p_s25e <- ggplot(s25e, aes(median_genes, lineages, size = n, fill = removed)) +
  geom_vline(xintercept = 300, linetype = "22", linewidth = 0.3, colour = "grey40") +
  geom_hline(yintercept = 1.5, linetype = "22", linewidth = 0.3, colour = "grey40") +
  geom_point(shape = 21, stroke = 0.2, colour = "black", alpha = 0.85,
             position = position_jitter(width = 0, height = 0.06, seed = 1)) +
  scale_fill_manual(values = c(kept = "#d9d9d9", doublet = "#bf2e2e",
                               "low genes" = "#205cbc"),
                    labels = s25e_lab, name = NULL) +
  scale_size_area(max_size = 3.4, breaks = c(1000, 10000, 30000),
                  labels = s25_comma, name = "Nuclei") +
  scale_x_continuous(trans = "log10", labels = s25_comma) +
  scale_y_continuous(breaks = 0:2) +
  guides(fill = guide_legend(order = 1, override.aes = list(size = 2.4)),
         size = guide_legend(order = 2)) +
  labs(x = "Median genes per nucleus", y = "Lineage markers detected",
       title = "Cluster filter, all 59 resolution-1 clusters") +
  fcgl_theme_supp() +
  theme(legend.position = "right",
        legend.spacing.y = unit(1, "mm"),
        plot.title = element_text(hjust = 0))

fcgl_supp_save(p_s25e, "FigS25E_cf453_cluster_filter.pdf", SUPP$half, 56)


### Fig. S25 - Assemble full figure (supp_figures/FigureS25.pdf) ###
#
# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S25"))
