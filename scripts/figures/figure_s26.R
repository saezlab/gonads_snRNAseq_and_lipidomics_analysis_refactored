### Figure S26 panels ###
#
# The CF453 chronic Western diet sci-RNA-seq dataset itself: how the nuclei were
# filtered, how the clusters were annotated, what cell types they resolve to and
# how those labels compare with the collaborator's published scANVI labels.
#
# Sections in this file:
#   S26A  UMAP of all nuclei, coloured by cell type
#   S26B  Marker detection per cluster (the evidence behind the labels)
#   S26C  Cell-type composition per animal, by sex and diet
#   S26D  Reprocessed labels against the published scANVI labels
#   S26E  The cluster filter: what was removed and under which rule
#
# Scope note. Figure 6 and Figure S25 use this cohort for diet and sex results.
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
#       published per-nucleus scANVI labels, for S26D only.
#
# S26A is skipped with a message, and the assembler draws a placeholder, if the
# UMAP coordinate export is absent; no other panel depends on it. S26A also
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

s26_repo <- FCGL_REPO
s26_dir  <- file.path(s26_repo, "data/cohorts/cf453/reprocessed")
s26_minus <- function(v) gsub("-", "\u2212", format(v, trim = TRUE))
s26_comma <- function(v) format(v, big.mark = ",", trim = TRUE)

## Group colours and labels, identical to Figure S25A (drawn by figure_s24.R, which keeps the pre-16-December number) so the two read together.
s26_cols <- c(female_sd = "#ff6969", female_wd = "#bf2e2e",
              male_sd = "#7ba7ff", male_wd = "#205cbc")
## Two lines rather than one: five facets of four groups across half a page put
## "F SD" and "F WD" close enough to run together on a single line.
s26_labs <- c(female_sd = "F\nSD", female_wd = "F\nWD",
              male_sd = "M\nSD", male_wd = "M\nWD")

## The five cell types, in a fixed order used by every panel below.
s26_types <- c("Hepatocytes", "Endothelial cells", "Immune cells",
               "Stellate cells", "Cholangiocytes")
s26_type_cols <- c("Hepatocytes" = "#4d4d4d", "Endothelial cells" = "#1f78b4",
                   "Immune cells" = "#33a02c", "Stellate cells" = "#e6872e",
                   "Cholangiocytes" = "#6a3d9a")

s26_nuclei <- read.csv(file.path(s26_dir, "nuclei.csv.gz"), stringsAsFactors = FALSE)
stopifnot(nrow(s26_nuclei) == 345861, length(unique(s26_nuclei$sample)) == 28)
s26_nuclei$cell_type <- factor(s26_nuclei$cell_type, levels = s26_types)
s26_nuclei$group <- factor(s26_nuclei$group, levels = names(s26_cols))
stopifnot(!anyNA(s26_nuclei$cell_type), !anyNA(s26_nuclei$group))


### Fig. S26 - UMAP of all nuclei, coloured by cell type (S26A) ###
#
# The embedding computed by cf453_reprocessing.R (2,000 variable genes, 20 PCs,
# no integration, RunUMAP on umap.unintegrated) over the nuclei that survive the
# cluster filter. One point per nucleus, drawn in a random order so no cell type
# is systematically painted over another, and rasterised at 600 dpi because a
# vector layer of 345,861 points cannot be opened in Illustrator.

s26a_path <- file.path(s26_dir, "umap_coordinates.csv.gz")
if (!file.exists(s26a_path)) {
  message("S26A skipped: ", s26a_path, " is absent. ",
          "Re-run scripts/reports/cf453_reprocessing.R and export the embedding.")
} else {
  s26a <- read.csv(s26a_path, stringsAsFactors = FALSE)
  stopifnot(all(c("X", "sample", "umap_1", "umap_2") %in% names(s26a)))
  s26a <- dplyr::inner_join(s26a, s26_nuclei[, c("X", "sample", "cell_type")],
                            by = c("X", "sample"))
  stopifnot(nrow(s26a) == nrow(s26_nuclei))
  set.seed(1)
  s26a <- s26a[sample.int(nrow(s26a)), ]

  ## Cell-type labels are placed at each type's median position rather than in a
  ## legend: at this panel width a legend costs more space than the labels do.
  s26a_lab <- s26a %>%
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
  s26a_hep <- s26a %>%
    dplyr::inner_join(s26_nuclei[, c("X", "sample", "sex", "diet",
                                     "sequencing_run", "nFeature_RNA")],
                      by = c("X", "sample")) %>%
    dplyr::filter(cell_type == "Hepatocytes")
  set.seed(1)
  s26a_km <- stats::kmeans(as.matrix(s26a_hep[, c("umap_1", "umap_2")]),
                           centers = 2L, nstart = 25L)
  s26a_lobe <- s26a_km$cluster
  s26a_share <- function(fac) {
    tab <- table(fac, s26a_lobe)
    max(sum(diag(tab)), sum(diag(tab[, 2:1, drop = FALSE]))) / sum(tab)
  }
  s26a_sex_share <- s26a_share(s26a_hep$sex)
  s26a_run_share <- s26a_share(factor(s26a_hep$sequencing_run))
  s26a_diet_share <- s26a_share(s26a_hep$diet)
  ## Per animal: |r| between the leading axis of that animal's own cloud and the
  ## genes detected per nucleus.
  s26a_depth_r <- vapply(split(s26a_hep, s26a_hep$sample), function(g) {
    xy <- scale(as.matrix(g[, c("umap_1", "umap_2")]), scale = FALSE)
    abs(stats::cor(xy %*% svd(xy)$v[, 1], g$nFeature_RNA))
  }, numeric(1))
  s26a_structure <- data.frame(
    quantity = c("hepatocyte nuclei", "animals",
                 "two-lobe agreement with sex",
                 "two-lobe agreement with sequencing run",
                 "two-lobe agreement with diet",
                 "median |r|, per-animal leading UMAP axis vs genes detected",
                 "minimum of that |r| across animals",
                 "maximum of that |r| across animals"),
    value = c(nrow(s26a_hep), length(s26a_depth_r),
              round(s26a_sex_share, 4), round(s26a_run_share, 4),
              round(s26a_diet_share, 4), round(stats::median(s26a_depth_r), 4),
              round(min(s26a_depth_r), 4), round(max(s26a_depth_r), 4)))
  s26a_out <- file.path(s26_repo, "results/current",
                        "06_western_diet_and_gene_lipid_circuitry",
                        "cf453_reprocessing/tables/umap_embedding_structure.csv")
  utils::write.csv(s26a_structure, s26a_out, row.names = FALSE)
  message(sprintf(paste("S26A embedding structure: two hepatocyte lobes match sex",
                        "for %.1f%% of nuclei (sequencing run %.1f%%, diet %.1f%%);",
                        "per-animal leading axis vs genes detected median |r| = %.2f"),
                  100 * s26a_sex_share, 100 * s26a_run_share,
                  100 * s26a_diet_share, stats::median(s26a_depth_r)))

  p_s26a <- ggplot(s26a, aes(umap_1, umap_2, colour = cell_type)) +
    ggrastr::rasterise(geom_point(size = 0.05, stroke = 0, alpha = 0.35), dpi = 600) +
    geom_text(data = s26a_lab, aes(label = cell_type), colour = "black",
              size = pt(FCG$axis_text), fontface = "bold", show.legend = FALSE) +
    scale_colour_manual(values = s26_type_cols, guide = "none") +
    labs(x = "UMAP 1", y = "UMAP 2",
         title = sprintf("CF453 nuclei after filtering (n = %s)",
                         s26_comma(nrow(s26a))),
         ## Wrapped to the panel's own width by fcgl_wrap rather than broken by
         ## hand: at 7 pt the hand-broken first line was 31 pt wider than the
         ## page and the device cut it at "(99.8% of n", losing "uclei),"
         ## (24 December 2026). axis_mm is the width the blanked y axis still
         ## takes - here only its rotated title.
         subtitle = fcgl_wrap(sprintf(paste("No integration: the two hepatocyte lobes",
                                            "are sex (%.1f%% of nuclei), and each animal",
                                            "splays along its own genes-detected axis"),
                                      100 * s26a_sex_share),
                              SUPP$half, size = FCG$axis_text, axis_mm = 4)) +
    fcgl_theme_supp() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          plot.title = element_text(hjust = 0),
          plot.subtitle = element_text(size = FCG$axis_text, hjust = 0))

  fcgl_supp_save(p_s26a, "FigS26A_cf453_umap_cell_type.pdf", SUPP$half, 68)

  ## The same embedding also appears in Figure 6A, at thumbnail size with
  ## hepatocytes black and every other cell type one grey. It is drawn there by
  ## scripts/reports/cf453_study_design_panel.R (sdp_umap_raster), from these two
  ## same files, so the main and supplementary views cannot drift apart.
}


### Fig. S26 - Marker detection per cluster (S26B) ###
#
# The evidence behind the labels, not a restatement of them. Rows are the 9
# clusters that survive the filter (resolution 0.03), columns the 15 lineage
# markers scored by cf453_reprocessing.R; the fill is the share of nuclei in
# that cluster with at least one count of that gene. The cell type in the
# right-hand strip is what the fixed rule in cf453_reprocessing.R assigns from
# these numbers: Ptprc >= 0.30 immune, else Clec4g >= 0.20 endothelial, else
# Lrat >= 0.15 stellate, else Epcam >= 0.05 with Hnf4a < 0.20 cholangiocyte,
# else Alb >= 0.80 hepatocyte.

s26b_ann <- read.csv(file.path(s26_dir, "cluster_annotation.csv"),
                     stringsAsFactors = FALSE, check.names = FALSE)
s26b_markers <- c("Alb", "Apoa2", "Hnf4a", "Ptprc", "Vsig4", "Adgre1", "Btnl9",
                  "Clec4g", "Pecam1", "Lrat", "Des", "Reln", "Krt19", "Ankrd1", "Epcam")
stopifnot(all(s26b_markers %in% names(s26b_ann)), nrow(s26b_ann) == 9,
          sum(s26b_ann$n) == nrow(s26_nuclei))

s26b_row <- sprintf("%d  (%s)", s26b_ann$cluster, s26_comma(s26b_ann$n))
s26b <- s26b_ann[, s26b_markers]
s26b$row <- factor(s26b_row, levels = rev(s26b_row))
s26b$cell_type <- factor(s26b_ann$cell_type, levels = s26_types)
s26b <- tidyr::pivot_longer(s26b, dplyr::all_of(s26b_markers),
                            names_to = "marker", values_to = "share")
s26b$marker <- factor(s26b$marker, levels = s26b_markers)

p_s26b <- ggplot(s26b, aes(marker, row, fill = share)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(aes(label = ifelse(share >= 0.05, sub("^0", "", sprintf("%.2f", share)), ""),
                colour = share > 0.55),
            size = pt(FCG$axis_text)) +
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
p_s26b_type <- ggplot(unique(s26b[, c("row", "cell_type")]),
                      aes(x = 1, y = row, fill = cell_type)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  scale_fill_manual(values = s26_type_cols, name = NULL, drop = FALSE) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  fcgl_theme_supp() +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        axis.line = element_blank(),
        legend.position = "right", legend.key.size = unit(2.6, "mm"))

p_s26b_all <- patchwork::wrap_plots(p_s26b, p_s26b_type, widths = c(1, 0.04))
fcgl_supp_save(p_s26b_all, "FigS26B_cf453_cluster_markers.pdf", SUPP$full, 48)


### Fig. S26 - Cell-type composition per animal (S26C) ###
#
# One point per mouse: the percentage of that animal's nuclei assigned to each
# cell type, grouped by sex and diet, bar = median. Descriptive; no test is
# applied and none is implied. Each facet has its own scale because hepatocytes
# are 79% of the dataset and a shared scale would flatten the other four.

## count(.drop = FALSE) only expands factors, so sample is made one here to keep
## a zero row for any cell type a mouse happens to lack; the group is then
## joined back from the sample roster rather than crossed with it.
s26c_group <- unique(s26_nuclei[, c("sample", "group")])
stopifnot(nrow(s26c_group) == 28)
s26c <- s26_nuclei %>%
  dplyr::mutate(sample = factor(sample, levels = s26c_group$sample)) %>%
  dplyr::count(sample, cell_type, .drop = FALSE) %>%
  dplyr::group_by(sample) %>%
  dplyr::mutate(pct = 100 * n / sum(n)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(sample = as.character(sample)) %>%
  dplyr::left_join(s26c_group, by = "sample")
stopifnot(nrow(s26c) == 28 * length(s26_types), !anyNA(s26c$group),
          all(abs(tapply(s26c$pct, s26c$sample, sum) - 100) < 1e-9))

p_s26c <- ggplot(s26c, aes(group, pct, colour = group)) +
  stat_summary(fun = median, geom = "crossbar", colour = "black",
               width = 0.55, linewidth = 0.3) +
  geom_point(position = position_jitter(width = 0.15, height = 0),
             size = 1.0, stroke = 0) +
  facet_wrap(~cell_type, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = s26_cols, guide = "none") +
  scale_x_discrete(labels = s26_labs) +
  scale_y_continuous(labels = s26_minus, expand = expansion(mult = c(0.08, 0.12))) +
  labs(x = NULL, y = "% of the animal's nuclei",
       title = "Cell-type composition, one point per mouse (7 per group)") +
  fcgl_theme_supp() +
  theme(strip.background = element_blank(),
        plot.title = element_text(hjust = 0))

fcgl_supp_save(p_s26c, "FigS26C_cf453_composition.pdf", SUPP$full, 40)


### Fig. S26 - Reprocessed against published labels (S26D) ###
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

s26d_meta <- read.csv(file.path(s26_repo, "data/cohorts/cf453/cell_metadata.csv"),
                      stringsAsFactors = FALSE)
names(s26d_meta)[1] <- "barcode"
s26d_collapse <- c(Hep = "Hepatocytes", EC = "Endothelial cells",
                   KC = "Immune cells", Myeloid = "Immune cells",
                   T = "Immune cells", B = "Immune cells",
                   HSC = "Stellate cells", SMC = "Stellate cells",
                   MC = "Stellate cells", BEC = "Cholangiocytes")
stopifnot(setequal(unique(s26d_meta$cell_type_scanvi), names(s26d_collapse)))

s26d_key <- function(x) vapply(strsplit(x, "_", fixed = TRUE),
                               function(p) paste(utils::tail(p, 4), collapse = "_"), "")
s26d_meta$key <- paste(s26d_meta$sample, s26d_key(s26d_meta$barcode))
s26d_meta$published <- factor(unname(s26d_collapse[s26d_meta$cell_type_scanvi]),
                              levels = s26_types)
stopifnot(!anyDuplicated(s26d_meta$key))

s26d_nuc <- s26_nuclei
s26d_nuc$key <- paste(s26d_nuc$sample, s26d_nuc$X)
stopifnot(!anyDuplicated(s26d_nuc$key))

s26d <- dplyr::inner_join(s26d_nuc[, c("key", "cell_type")],
                          s26d_meta[, c("key", "published")], by = "key")
s26d_unmatched <- nrow(s26d_nuc) - nrow(s26d)
s26d_agree <- 100 * mean(as.character(s26d$cell_type) == as.character(s26d$published))

s26d_tab <- s26d %>%
  dplyr::count(published, cell_type, .drop = FALSE) %>%
  dplyr::group_by(published) %>%
  dplyr::mutate(pct = 100 * n / sum(n)) %>%
  dplyr::ungroup()

## Every disagreement is printed exactly; only the five agreeing cells, which run
## to six figures, are abbreviated, because "136,510" is wider than its tile at
## this panel width. Nothing a reader needs to count is rounded.
s26d_label <- function(n) {
  ifelse(n == 0, "",
         ifelse(n < 10000, s26_comma(n),
                paste0(formatC(n / 1000, format = "f", digits = 0), "k")))
}

p_s26d <- ggplot(s26d_tab, aes(cell_type, published, fill = pct)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = s26d_label(n), colour = pct > 55),
            size = pt(FCG$axis_text)) +
  scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white"), guide = "none") +
  ## The key's title is broken over three lines, not two (24 December 2026):
  ## "published class" ran to 47.9 pt and was the widest thing in the legend,
  ## so it, and not the colour bar, set how much width the matrix lost. On three
  ## lines the legend is 18 pt narrower and every column is 3.6 pt wider.
  scale_fill_gradient(low = "#f2f2f2", high = "#08306b", limits = c(0, 100),
                      breaks = c(0, 50, 100), name = "% of the\npublished\nclass") +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0), limits = rev(s26_types),
                   labels = function(v) sub(" ", "\n", v)) +
  labs(x = "This reprocessing", y = "Published scANVI label",
       title = sprintf("%.1f%% of %s matched nuclei agree",
                       s26d_agree, s26_comma(nrow(s26d))),
       subtitle = sprintf("%s further nuclei pass our QC\nand carry no published label",
                          s26_comma(s26d_unmatched))) +
  ## clip = "off" for the tile values only (24 December 2026). At this panel
  ## width "1,044", the Cholangiocyte diagonal, is 17.5 pt against a 16.6 pt
  ## column, so without this the last column's value was cut in half at the
  ## right-hand edge of the plotting area. The counts are deliberately printed
  ## exactly, and 7 pt is the floor for panel text, so the half-point of
  ## overhang is the honest way out: nothing else is drawn near enough to
  ## collide with it.
  coord_cartesian(clip = "off") +
  fcgl_theme_supp() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.title = element_text(hjust = 0),
        plot.subtitle = element_text(size = FCG$axis_text, hjust = 0),
        legend.position = "right", legend.key.width = unit(2.6, "mm"))

fcgl_supp_save(p_s26d, "FigS26D_cf453_label_agreement.pdf", SUPP$half, 66)


### Fig. S26 - The cluster filter (S26E) ###
#
# Both removal rules of cf453_reprocessing.R on one pair of axes, over all 59
# resolution-1 clusters. x is the median genes per nucleus, which is the "low
# genes" rule (< 300); y is the number of lineage markers detected above their
# thresholds (Hnf4a 0.30, Ptprc 0.30, Clec4g 0.20, Lrat 0.15), which is the
# "doublet" rule (>= 2). Point area is the number of nuclei. scDblFinder was
# computed and written to cluster_filter.csv but was deliberately not used to
# remove nuclei, and is not shown here for that reason.

s26e <- read.csv(file.path(s26_dir, "cluster_filter.csv"), stringsAsFactors = FALSE)
s26e$removed[s26e$removed == ""] <- "kept"
s26e$removed <- factor(s26e$removed, levels = c("kept", "doublet", "low genes"))
stopifnot(nrow(s26e) == 59, sum(s26e$n[s26e$removed == "kept"]) == nrow(s26_nuclei))

s26e_n <- tapply(s26e$n, s26e$removed, sum)
## "cluster", not "clusters", for the one low-gene cluster (24 December 2026).
s26e_lab <- sprintf("%s (%d cluster%s, %s nuclei)", levels(s26e$removed),
                    as.integer(table(s26e$removed)),
                    ifelse(as.integer(table(s26e$removed)) == 1L, "", "s"),
                    s26_comma(as.integer(s26e_n)))

p_s26e <- ggplot(s26e, aes(median_genes, lineages, size = n, fill = removed)) +
  geom_vline(xintercept = 300, linetype = "22", linewidth = 0.3, colour = "grey40") +
  geom_hline(yintercept = 1.5, linetype = "22", linewidth = 0.3, colour = "grey40") +
  geom_point(shape = 21, stroke = 0.2, colour = "black", alpha = 0.85,
             position = position_jitter(width = 0, height = 0.06, seed = 1)) +
  scale_fill_manual(values = c(kept = "#d9d9d9", doublet = "#bf2e2e",
                               "low genes" = "#205cbc"),
                    labels = s26e_lab, name = NULL) +
  scale_size_area(max_size = 3.4, breaks = c(1000, 10000, 30000),
                  labels = s26_comma, name = "Nuclei") +
  scale_x_continuous(trans = "log10", labels = s26_comma) +
  scale_y_continuous(breaks = 0:2) +
  ## The legend sits under the plot, not beside it (24 December 2026). On the
  ## right it took 125 of the panel's 197 pt - its longest entry, "kept (51
  ## clusters, 345,861 nuclei)", is itself wider than half the page - and left
  ## a plotting area 32 pt wide. Three things broke at that width: the four
  ## x-axis labels (300 .. 10,000) printed on top of one another, and the x
  ## title, which ggplot centres on the plotting area rather than the panel,
  ## overran to the left and was cut to "edian genes per nucleus". Underneath,
  ## the same legend is no wider than the page and the plot keeps its full width.
  guides(fill = guide_legend(order = 1, ncol = 1, override.aes = list(size = 2.4)),
         size = guide_legend(order = 2, nrow = 1)) +
  labs(x = "Median genes per nucleus", y = "Lineage markers detected",
       title = "Cluster filter, all 59 resolution-1 clusters") +
  fcgl_theme_supp() +
  theme(legend.position = "bottom", legend.box = "vertical",
        legend.box.just = "left", legend.justification = "left",
        legend.box.spacing = unit(2, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.spacing.y = unit(1, "mm"),
        plot.title = element_text(hjust = 0))

fcgl_supp_save(p_s26e, "FigS26E_cf453_cluster_filter.pdf", SUPP$half, 56)


### Fig. S26 - Assemble full figure (supp_figures/FigureS26.pdf) ###
#
# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S26"))
