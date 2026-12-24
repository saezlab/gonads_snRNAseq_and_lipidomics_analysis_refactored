# FCG all-nucleus QC, chromosome assignment and cell types (S4A–E, S4F, S4H, S5A).
# Reads the compact exports written by scripts/workflows/00b_fcg_nucleus_exports.R from the
# annotated FCG object. Panel rules follow James's figure_s4.R, figure_s5.R and figure_s6.R.
suppressPackageStartupMessages(source("scripts/core/data_loading.R", local = TRUE))

atlas_cell_types <- c("Hepatocytes", "Endothelial cells", "Stellate cells", "Immune cells", "Cholangiocytes")
atlas_groups <- c("XXO", "XYO", "XXT", "XYT")
atlas_section <- "02_gonadal_sex_and_hepatocyte_gene_expression"
atlas_overview <- c(overview = "data/Suppl_Table_1_OverviewData.xlsx", metadata = "data/RNA/meta_data_df.csv")

# Released genotype per mouse, from the same overview workbook Workflows 02 and 18 use.
atlas_roster <- function(overview, metadata) {
  meta <- load_metadata(overview_file = overview, rna_metadata_file = metadata, verbose = FALSE)
  meta <- unique(meta[meta$cell_type == "Hepatocytes", c("sample_name", "group", "gonadal_type", "allosome_type")])
  meta$sample_name <- gsub("_", "-", meta$sample_name, fixed = TRUE)
  stopifnot(nrow(meta) == 43L, !anyDuplicated(meta$sample_name), all(meta$group %in% atlas_groups),
    all(meta$group == paste0(meta$allosome_type, substr(meta$gonadal_type, 1L, 1L))))
  meta
}

atlas_nuclei <- function(path, roster) {
  d <- cohort_csv(path)
  msp_require(d, c("sample_name", "group", "gonadal_type", "allosome_type", "cell_type", "nCount_RNA",
    "nFeature_RNA", "percent_mt", "xist_counts", "chrY_counts", "umap_1", "umap_2"), "cell")
  stopifnot(!anyNA(d), all(d$cell_type %in% atlas_cell_types), all(d$group %in% c(atlas_groups, "XYT-WT")),
    all(d$nFeature_RNA >= 1 & d$nFeature_RNA <= d$nCount_RNA), all(d$percent_mt >= 0 & d$percent_mt <= 100),
    all(d$xist_counts >= 0), all(d$chrY_counts >= 0))
  d$sample_name <- gsub("_", "-", d$sample_name, fixed = TRUE)
  reference <- d$group == "XYT-WT"
  message(nrow(d), " exported nuclei; ", sum(reference), " from the XYT-WT reference males are left out of the panels")
  map <- unique(d[!reference, c("sample_name", "group", "gonadal_type", "allosome_type")])
  index <- match(map$sample_name, roster$sample_name)
  stopifnot(!anyDuplicated(map$sample_name), setequal(map$sample_name, roster$sample_name),
    identical(map$group, roster$group[index]), identical(map$gonadal_type, roster$gonadal_type[index]),
    identical(map$allosome_type, roster$allosome_type[index]))
  d
}

atlas_sample_qc <- function(d) {
  qc <- dplyr::summarise(dplyr::group_by(d, sample_name, group, gonadal_type, allosome_type),
    n_nuclei = dplyr::n(), median_umis = stats::median(nCount_RNA), median_genes = stats::median(nFeature_RNA),
    median_percent_mt = stats::median(percent_mt), xist_counts = sum(xist_counts),
    chrY_counts = sum(chrY_counts), .groups = "drop")
  qc$group <- factor(qc$group, levels = atlas_groups)
  as.data.frame(qc[order(qc$group, qc$sample_name), ])
}

# One box over the 43 per-mouse values, as figure_s4.R draws each of S4A–D.
atlas_qc_panel <- function(qc, metric, title, label, log = FALSE) {
  points <- qc[c("sample_name", "group", "gonadal_type", metric)]
  names(points)[4L] <- "value"
  scale <- if (log) ggplot2::scale_y_log10(labels = scales::label_comma()) else
    ggplot2::scale_y_continuous(labels = scales::label_comma())
  plot <- ggplot2::ggplot(points, ggplot2::aes("", value)) +
    ggplot2::geom_boxplot(width = .3, outlier.shape = NA, linewidth = .25) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .08, height = 0, seed = 1), size = 1.1, alpha = .7) +
    scale + ggplot2::labs(title = title, x = NULL, y = label) + msp_theme() +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = .5, face = "bold", size = 8.5), plot.title.position = "plot",
      axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
  msp_panel(plot, points, 37, 62)
}

# S4E: summed Xist and Y-linked counts per mouse confirm the recorded chromosome complement.
atlas_sex_panel <- function(qc, genes_y) {
  xx <- qc$allosome_type == "XX"
  stopifnot(max(qc$chrY_counts[xx]) < min(qc$chrY_counts[!xx]), min(qc$xist_counts[xx]) > max(qc$xist_counts[!xx]))
  points <- qc[c("sample_name", "group", "gonadal_type", "allosome_type", "n_nuclei", "xist_counts", "chrY_counts")]
  fills <- stats::setNames(unname(GONADAL_COLORS[c("Ovaries", "Ovaries", "Testes", "Testes")]), atlas_groups)
  shapes <- c(XXO = 21, XYO = 24, XXT = 21, XYT = 24)
  thousands <- scales::label_number(scale_cut = scales::cut_short_scale())
  plot <- ggplot2::ggplot(points, ggplot2::aes(xist_counts, chrY_counts, fill = group, shape = group)) +
    ggplot2::geom_point(size = 2.1, colour = "black", stroke = .25) +
    ggplot2::scale_fill_manual(values = fills, name = NULL) + ggplot2::scale_shape_manual(values = shapes, name = NULL) +
    ggplot2::scale_x_continuous(labels = thousands) + ggplot2::scale_y_continuous(labels = thousands) +
    ggplot2::labs(x = "Xist counts", y = "Y-linked gene counts") + msp_theme() +
    ggplot2::theme(legend.position = "inside", legend.position.inside = c(.86, .72),
      legend.background = ggplot2::element_blank())
  msp_panel(plot, list(points = points, y_linked_genes = data.frame(gene = genes_y)), 69.63, 55)
}

atlas_umap_panel <- function(d) {
  points <- d[c("cell", "sample_name", "cell_type", "umap_1", "umap_2")]
  # Draw in a fixed random order so no cell type is painted over the others.
  points <- points[withr::with_seed(1L, sample.int(nrow(points))), , drop = FALSE]
  centres <- dplyr::summarise(dplyr::group_by(points, cell_type), umap_1 = stats::median(umap_1),
    umap_2 = stats::median(umap_2), n_nuclei = dplyr::n(), .groups = "drop")
  centres$label <- centres$cell_type
  plot <- ggplot2::ggplot(points, ggplot2::aes(umap_1, umap_2, colour = cell_type)) +
    ggrastr::rasterise(ggplot2::geom_point(size = .05, stroke = 0, alpha = .6), dpi = 600) +
    # msp_labels() avoids other labels only; a white halo keeps each label legible over its own cloud.
    ggrepel::geom_text_repel(data = centres, ggplot2::aes(umap_1, umap_2, label = label, colour = cell_type),
      family = manuscript_panel_font, size = 6.5 / ggplot2::.pt, bg.colour = "white", bg.r = .18, seed = 706,
      box.padding = .18, min.segment.length = Inf, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = CELLTYPE_COLORS, guide = "none") +
    ggplot2::labs(x = "UMAP 1", y = "UMAP 2") + msp_theme() +
    ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank())
  msp_panel(plot, list(points = points, centres = as.data.frame(centres)), 69.63, 69.63)
}

# S4H: the five strongest positive markers per cell type (avg_log2FC > 1, detected in at
# least half of that cell type's nuclei), with Seurat::DotPlot's per-gene scaling.
atlas_marker_panel <- function(markers, expression, d) {
  msp_require(markers, c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj"))
  msp_require(expression, c("gene", "cell_type", "sample_name", "n_nuclei", "n_detected", "sum_expm1"))
  stopifnot(all(markers$cluster %in% atlas_cell_types), all(expression$cell_type %in% atlas_cell_types),
    all(expression$n_detected <= expression$n_nuclei), all(expression$sum_expm1 >= 0))
  top <- markers[markers$avg_log2FC > 1 & markers$pct.1 >= .5, ]
  top <- top[order(match(top$cluster, atlas_cell_types), -top$avg_log2FC), ]
  top <- do.call(rbind, lapply(split(top, factor(top$cluster, atlas_cell_types)), utils::head, 5L))
  stopifnot(nrow(top) == 25L, !anyDuplicated(top$gene))
  expression$sample_name <- gsub("_", "-", expression$sample_name, fixed = TRUE)
  expression <- expression[expression$gene %in% top$gene & expression$sample_name %in% d$sample_name, ]
  # The export holds every nucleus of each mouse and cell type, so its totals must match.
  cells <- dplyr::count(d, sample_name, cell_type, name = "n_nuclei")
  check <- merge(unique(expression[c("sample_name", "cell_type", "n_nuclei")]), cells,
    by = c("sample_name", "cell_type"), suffixes = c("_export", "_nuclei"))
  stopifnot(nrow(check) == nrow(cells), all(check$n_nuclei_export == check$n_nuclei_nuclei),
    all(table(expression$gene) == nrow(cells)))
  points <- dplyr::summarise(dplyr::group_by(expression, gene, cell_type), n_nuclei = sum(n_nuclei),
    n_detected = sum(n_detected), avg_exp = sum(sum_expm1) / sum(n_nuclei), .groups = "drop")
  points$pct_exp <- 100 * points$n_detected / points$n_nuclei
  points$avg_exp_scaled <- stats::ave(log1p(points$avg_exp), points$gene,
    FUN = function(x) pmin(pmax(as.numeric(scale(x)), -2.5), 2.5))
  points$marker_of <- factor(top$cluster[match(points$gene, top$gene)], levels = atlas_cell_types)
  points$gene <- factor(points$gene, levels = top$gene)
  points$cell_type <- factor(points$cell_type, levels = rev(atlas_cell_types))
  plot <- ggplot2::ggplot(points, ggplot2::aes(gene, cell_type)) +
    ggplot2::geom_point(ggplot2::aes(size = pct_exp, fill = avg_exp_scaled), shape = 21, stroke = .2, colour = "black") +
    ggplot2::facet_grid(. ~ marker_of, scales = "free_x", space = "free_x") +
    ggplot2::scale_size_area(max_size = 3, breaks = c(25, 50, 75), name = "% expressing") +
    ggplot2::scale_fill_gradient(low = "white", high = "black", name = "Scaled\nexpression") +
    ggplot2::labs(x = NULL, y = NULL) + msp_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(face = "italic", angle = 45, hjust = 1, vjust = 1),
      strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 7),
      panel.spacing.x = grid::unit(1.5, "mm"))
  msp_panel(plot, list(points = as.data.frame(points), markers = top), 148.26, 52)
}

# S5A: per-mouse share of each cell type by gonadal and by chromosomal sex; the pooled shares are exported beside it.
atlas_composition_panel <- function(d) {
  pooled <- rbind(
    data.frame(axis = "Gonadal sex", grp = d$gonadal_type, cell_type = d$cell_type),
    data.frame(axis = "Chromosomal sex", grp = d$allosome_type, cell_type = d$cell_type))
  pooled <- dplyr::count(pooled, axis, grp, cell_type, name = "n_nuclei")
  pooled <- dplyr::mutate(dplyr::group_by(pooled, axis, grp), proportion = n_nuclei / sum(n_nuclei))
  pooled <- as.data.frame(dplyr::ungroup(pooled))
  pooled$axis <- factor(pooled$axis, levels = c("Gonadal sex", "Chromosomal sex"))
  pooled$cell_type <- factor(pooled$cell_type, levels = atlas_cell_types)
  labels <- c(Ovaries = "Gonadal\nfemale", Testes = "Gonadal\nmale", XX = "XX", XY = "XY")
  per_mouse <- dplyr::count(d, sample_name, group, gonadal_type, allosome_type, cell_type, name = "n_nuclei")
  per_mouse <- as.data.frame(dplyr::mutate(dplyr::group_by(per_mouse, sample_name),
    proportion = n_nuclei / sum(n_nuclei)))
  # One point per mouse, a box per group (James, 24 December 2026: no bar plot without its replicates). Until then the
  # panel stacked the pooled proportions; those stay in the proportions source table. A cell type absent from a mouse
  # is drawn as 0 %, not left out.
  mouse <- unique(per_mouse[c("sample_name", "gonadal_type", "allosome_type")])
  shown <- merge(mouse, data.frame(cell_type = atlas_cell_types))
  shown$proportion <- per_mouse$proportion[match(paste(shown$sample_name, shown$cell_type),
    paste(per_mouse$sample_name, per_mouse$cell_type))]
  shown$proportion[is.na(shown$proportion)] <- 0
  shown <- rbind(transform(shown, grp = as.character(gonadal_type)), transform(shown, grp = as.character(allosome_type)))
  shown$grp <- factor(shown$grp, levels = names(labels))
  shown$cell_type <- factor(shown$cell_type, levels = atlas_cell_types)
  gonadal <- get_color_palette("gonadal")
  colours <- c(gonadal["Ovaries"], gonadal["Testes"], XX = unname(gonadal["Ovaries"]), XY = unname(gonadal["Testes"]))
  # The two gonadal groups stand apart from the two chromosomal ones.
  shown$x <- c(1, 2, 3.4, 4.4)[as.integer(shown$grp)]
  plot <- ggplot2::ggplot(shown, ggplot2::aes(x, 100 * proportion, group = grp)) +
    ggplot2::geom_boxplot(ggplot2::aes(fill = grp), width = .7, outlier.shape = NA, linewidth = .2, median.linewidth = .35) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .2, height = 0, seed = 1L), shape = 16, size = .45) +
    ggplot2::facet_wrap(~cell_type, nrow = 1, scales = "free_y", labeller = ggplot2::as_labeller(function(x) sub(" cells", "\ncells", x))) +
    ggplot2::scale_fill_manual(values = colours, guide = "none") +
    ggplot2::scale_x_continuous(breaks = c(1, 2, 3.4, 4.4), labels = c("Gonadal female", "Gonadal male", "XX", "XY"),
      expand = ggplot2::expansion(add = .55)) +
    ggplot2::scale_y_continuous(breaks = scales::breaks_pretty(4)) +
    ggplot2::labs(x = NULL, y = "**% of nuclei** per mouse") + msp_theme() + msp_markdown_titles("y") + msp_plain_strips(7) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = .5), panel.spacing.x = grid::unit(1, "mm"))
  msp_panel(plot, list(proportions = pooled, per_mouse = per_mouse), 100, 55)
}

# Immune proportion in gonadal females relative to males (Results: "32% higher"), for the 43
# FCG mice and, for comparison, with the XYT-WT males that figure_s6.R also counted.
atlas_immune_summary <- function(nuclei, population) {
  mice <- dplyr::summarise(dplyr::group_by(nuclei, sample_name, gonadal_type),
    immune = mean(cell_type == "Immune cells"), n_immune = sum(cell_type == "Immune cells"), n = dplyr::n(),
    .groups = "drop")
  f <- mice[mice$gonadal_type == "Ovaries", ]
  m <- mice[mice$gonadal_type == "Testes", ]
  female <- c(stats::median(f$immune), mean(f$immune), sum(f$n_immune) / sum(f$n))
  male <- c(stats::median(m$immune), mean(m$immune), sum(m$n_immune) / sum(m$n))
  data.frame(population = population,
    summary = c("Median of per-mouse proportions", "Mean of per-mouse proportions", "Pooled nuclei"),
    female, male, female_relative_to_male_percent = 100 * (female / male - 1),
    n_female_mice = nrow(f), n_male_mice = nrow(m), p_wilcox_per_mouse = stats::wilcox.test(f$immune, m$immune)$p.value)
}

atlas_cohort_panels <- function(input, panels, overrides = character()) {
  needed <- c(nuclei = "fcg_all_nuclei.csv.gz", genes = "genes_Y.csv")
  if ("S4H" %in% panels) {
    needed <- c(needed, markers = "FigS4H_celltype_markers.csv", expression = "fcg_marker_expression_by_mouse.csv.gz")
  }
  path <- cohort_paths(input, needed, overrides)
  provenance <- analysis_provenance(c(path, atlas_overview))
  roster <- atlas_roster(atlas_overview[["overview"]], atlas_overview[["metadata"]])
  exported <- atlas_nuclei(path[["nuclei"]], roster)
  d <- exported[exported$group != "XYT-WT", , drop = FALSE]
  genes_y <- cohort_csv(path[["genes"]])
  stopifnot(ncol(genes_y) == 1L, nrow(genes_y) > 0L, !anyNA(genes_y[[1L]]), !anyDuplicated(genes_y[[1L]]))
  qc <- atlas_sample_qc(d)
  nuclei <- data.frame(population = c("All exported nuclei, XYT-WT reference males included",
      "Nuclei of the 43 FCG mice (Results: 419,906)", "FCG mice", "Nuclei per FCG mouse, median"),
    value = c(nrow(exported), nrow(d), nrow(qc), stats::median(qc$n_nuclei)))
  out <- list(panels = list(), tables = list(fcg_atlas_sample_qc = qc, fcg_atlas_nuclei = nuclei),
    title = "FCG all-nucleus QC, chromosome assignment and cell types", section = atlas_section,
    description = c("All panels use the nuclei of the 43 FCG mice; the five XYT-WT reference males are excluded.",
      "S4A–D and S4E are per mouse. S4F, S4H and S5A use every nucleus."), provenance = provenance)
  qc_panels <- list(S4A = c("median_umis", "nUMIs", "Median UMIs per nucleus", "log"),
    S4B = c("median_genes", "nGenes", "Median genes per nucleus", "log"),
    S4C = c("median_percent_mt", "% mitochondrial", "Median mitochondrial reads (%)", ""),
    S4D = c("n_nuclei", "Nuclei per sample", "Number of nuclei", ""))
  for (panel in intersect(names(qc_panels), panels)) {
    rule <- qc_panels[[panel]]
    out$panels[[panel]] <- atlas_qc_panel(qc, rule[1L], rule[2L], rule[3L], log = nzchar(rule[4L]))
  }
  if ("S4E" %in% panels) out$panels[["S4E"]] <- atlas_sex_panel(qc, genes_y[[1L]])
  if ("S4F" %in% panels) out$panels[["S4F"]] <- atlas_umap_panel(d)
  if ("S4H" %in% panels) {
    out$panels[["S4H"]] <- atlas_marker_panel(cohort_csv(path[["markers"]]), cohort_csv(path[["expression"]]), d)
  }
  if ("S5A" %in% panels) {
    panel <- atlas_composition_panel(d)
    out$panels[["S5A"]] <- panel
    out$tables[["fcg_atlas_immune_proportion"]] <- rbind(atlas_immune_summary(d, "43 FCG mice"),
      atlas_immune_summary(exported, "43 FCG mice and 5 XYT-WT males, as figure_s6.R counted"))
  }
  out
}
