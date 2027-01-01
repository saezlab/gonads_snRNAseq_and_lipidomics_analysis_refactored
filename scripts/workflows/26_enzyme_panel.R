#!/usr/bin/env Rscript
# Workflow 26: chain-length and saturation enzyme panel (Figures old 2E, S7A, S7B and the
# panel component of Table S15).
#
# Two panels can be scored, and `--panel` chooses between them. `expanded` is
# the 366-gene lipid-structure panel of
# data/RNA/enzyme_panel/enzyme_panel_expanded_list.csv, drawn from Gene Ontology
# (release 2026.1.Mm) and, since 28 December 2026, the panel the manuscript
# reports: Figures old 2E, S7A and S7B and Table S15 are all the expanded panel.
# `original`, still the function default so that the published 97-enzyme values
# can be reproduced on demand, is the 97-gene list the November 2026 analysis
# used; the expanded list marks which of its genes were among those 97 so that
# either set can be read off. Whichever panel is run, the 97-gene list's cited
# values are checked on that list alone.
#
# The panel (data/RNA/enzyme_panel/) is scored on
# limma-voom fits of the raw-count cell-type pseudobulks
# (data/RNA/cell_type_counts/), as in the November 2026 analysis behind the
# manuscript:
#   FCG hepatocytes (43 mice)  edgeR filterByExpr(group = gonad) + TMM, voom,
#                              ~ gonadal_type; "expressed" = passes the filter
#   GDX hepatocytes (22 vehicle mice)  same steps, ~ 0 + group,
#                              contrast m_g_v - m_s_v (male gonadectomy)
#   All FCG cell types         mean log2(CPM + 1) over the 43 mice
# The tracked scaled-expression fit of Workflow 02 is reported beside the voom
# fit for every enzyme, because the reviewer letter quotes its t-values.
# See docs/workflow_plans/26_enzyme_panel.md.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/core/cell_type_counts.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")

EP_REFERENCE <- file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel",
  "figure_script_source_data/TableS15_enzyme_panel_figure_s10.csv")
EP_PANEL <- "data/RNA/enzyme_panel/enzyme_panel_97_list.csv"
EP_PANEL_EXPANDED <- "data/RNA/enzyme_panel/enzyme_panel_expanded_list.csv"
EP_PANEL_FILES <- c(original = EP_PANEL, expanded = EP_PANEL_EXPANDED)
EP_TRACKED <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData"
EP_GH <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gh_stat5_public_reanalysis/tables/fcg_vs_gh_stat5_genes.csv"
EP_GROUPS <- c("De novo synthesis", "Elongation cycle", "Desaturation", "Sphingoid base and N-acyl length", "Acyl-CoA pool")
# The expanded panel adds three groups, for the head-group and backbone enzymes, the storage
# route and phospholipid reacylation. They are placed last so that the five original groups keep
# their order on every axis that shows them.
EP_GROUPS_EXPANDED <- c(EP_GROUPS, "Head group and backbone", "Storage and mobilisation",
  "Phospholipid remodelling")
ep_groups_of <- function(panel_id) if (identical(panel_id, "expanded")) EP_GROUPS_EXPANDED else EP_GROUPS
EP_CELL_TYPES <- c("Hepatocytes", "Endothelial cells", "Stellate cells", "Immune cells", "Cholangiocytes")
# The enzymes named on the face of Figure S7A. Every one of them is sex-biased, because the two
# scatters name only genes they draw as sex-biased. old Figure 2E names FEWER than these - just the four
# genes the knockdown round follows (B_NAMED in sphingolipid_chain_length_panels.R) - because at 97
# sex-biased markers a complete set of names cannot be placed clear of the markers, and James asked
# on 28 December 2026 for "maybe even just the four genes of interest", each with a leader line.
# Sgms1 joined this list on 28 December 2026: it is one of the four followed genes and it enters the
# panel with the expanded list.
EP_NAMED <- c("Elovl3", "Elovl1", "Scd1", "Sgms1", "Elovl5", "Hacd2", "Hacd3", "Cers6", "Acot3",
  "Acot4")
EP_FDR <- 0.05
EP_PERMUTATIONS <- 100000L

ep_voom <- function(counts, group, design) {
  y <- edgeR::DGEList(counts)
  keep <- edgeR::filterByExpr(y, group = group)
  y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  # Pin the voom mean-variance trend: limma >= 3.64 changed the lowess span
  # default (adaptive), which moved the background to 4,011 hits and the GDX
  # reversal p to 2.1e-8 under limma 3.68.5.
  vargs <- list(y, design, span = 0.5)
  if ("adaptive.span" %in% names(formals(limma::voom))) vargs$adaptive.span <- FALSE
  limma::lmFit(do.call(limma::voom, vargs), design)
}

ep_fits <- function() {
  fcg <- ctc_read("fcg_cell_types")
  hep <- fcg$profiles$cell_type == "Hepatocytes"
  stopifnot(sum(hep) == 43L, !anyDuplicated(fcg$profiles$sample_name[hep]))
  gonad <- factor(fcg$profiles$gonadal_type[hep], levels = c("Ovaries", "Testes"))
  stopifnot(!anyNA(gonad))
  design <- stats::model.matrix(~gonad)
  sex <- limma::topTable(limma::eBayes(ep_voom(fcg$counts[, hep], gonad, design)), coef = "gonadTestes",
    number = Inf, sort.by = "none")

  gdx <- ctc_read("gdx_cell_types")
  ghep <- gdx$profiles$cell_type == "Hepatocytes"
  grp <- factor(gsub("-", "_", gdx$profiles$group[ghep]))
  stopifnot(sum(ghep) == 22L, setequal(levels(grp), c("f_g_v", "f_s_v", "m_g_v", "m_s_v")))
  gdes <- stats::model.matrix(~ 0 + grp)
  colnames(gdes) <- levels(grp)
  fit <- limma::contrasts.fit(ep_voom(gdx$counts[, ghep], grp, gdes),
    limma::makeContrasts(male_gdx = m_g_v - m_s_v, levels = gdes))
  gdx_tab <- limma::topTable(limma::eBayes(fit), coef = 1, number = Inf, sort.by = "none")

  stopifnot(setequal(unique(fcg$profiles$cell_type), EP_CELL_TYPES), all(table(fcg$profiles$cell_type) == 43L))
  lcpm <- log2(edgeR::cpm(fcg$counts) + 1)
  by_type <- sapply(EP_CELL_TYPES, function(ct) rowMeans(lcpm[, fcg$profiles$cell_type == ct, drop = FALSE]))
  list(sex = sex, gdx = gdx_tab, cell_types = by_type)
}

ep_table <- function(fits, panel_id = "original") {
  stopifnot(panel_id %in% names(EP_PANEL_FILES))
  panel <- utils::read.csv(EP_PANEL_FILES[[panel_id]], stringsAsFactors = FALSE)
  groups <- ep_groups_of(panel_id)
  # The expanded list carries its membership flag rather than the as-run columns of the original,
  # which are taken from the original list for the 97 genes the two panels share.
  if (is.null(panel$in_original_97)) panel$in_original_97 <- TRUE
  if (is.null(panel$expressed)) {
    as_run <- utils::read.csv(EP_PANEL, stringsAsFactors = FALSE)
    j <- match(panel$gene, as_run$gene)
    panel$expressed <- as_run$expressed[j]
    panel$t <- as_run$t[j]
    panel$sex_biased <- as_run$sex_biased[j]
  }
  stopifnot(nrow(panel) == if (identical(panel_id, "original")) 97L else nrow(panel),
            sum(panel$in_original_97) == 97L,
            !anyDuplicated(panel$gene), all(panel$group %in% groups))
  e <- new.env(); load(EP_TRACKED, envir = e)
  tracked <- e$ttop_full_list[["Testes vs Ovaries"]][["Hepatocytes"]]
  s <- fits$sex[match(panel$gene, rownames(fits$sex)), ]
  g <- fits$gdx[match(panel$gene, rownames(fits$gdx)), ]
  k <- match(panel$gene, tracked$ID)
  ct <- fits$cell_types[match(panel$gene, rownames(fits$cell_types)), , drop = FALSE]
  expressed <- panel$gene %in% rownames(fits$sex)
  # NA, not FALSE, for the enzymes that fail filterByExpr: they were not tested.
  biased <- ifelse(expressed, s$adj.P.Val < EP_FDR, NA)
  out <- data.frame(gene = panel$gene, group = panel$group, expressed_hepatocytes = expressed,
    sex_logFC = s$logFC, sex_t = s$t, sex_FDR = s$adj.P.Val, sex_biased = biased,
    direction = ifelse(!biased, "", ifelse(s$t > 0, "male", "female")),
    gdx_logFC = g$logFC, gdx_t = g$t, gdx_FDR = g$adj.P.Val,
    tracked_scaled_t = tracked$t_Hepatocytes[k], tracked_scaled_FDR = tracked$adj.P.Val[k],
    as_run_t = ifelse(panel$expressed == "True", panel$t, NA_real_), stringsAsFactors = FALSE)
  colnames(ct) <- paste0("log2CPM_", gsub(" ", "_", colnames(ct)))
  out <- cbind(out, ct)
  out$highest_cell_type <- ifelse(rowSums(is.finite(ct)) > 0, EP_CELL_TYPES[max.col(replace(ct, !is.finite(ct), -Inf), ties.method = "first")], NA)
  if (!identical(panel_id, "original")) {
    # Every row carries what admitted its gene, so that the published table is both the panel's
    # definition and its result. The group is the functional category; `selection` and the two
    # `go_` columns say which Gene Ontology term admitted a gene that the original panel left out.
    definition <- intersect(c("in_original_97", "selection", "go_term", "go_term_name",
      "go_term_genes", "lipid_enzyme_activity", "annotation_release"), names(panel))
    out <- cbind(out[1:2], panel[definition], out[-(1:2)])
    out$as_run_t <- NULL
  }
  # The as-run list and the tracked handoff cover the original 97 only, so the verification below
  # runs on those rows whichever panel is being scored; nothing new is checked against them.
  o <- panel$in_original_97
  stopifnot(identical(expressed[o], panel$expressed[o] == "True"),
    identical(biased[o][expressed[o]], panel$sex_biased[o][expressed[o]] == "True"))
  # Compare only after reproducing the precision and direction labels of the handoff.
  ref <- utils::read.csv(EP_REFERENCE, stringsAsFactors = FALSE)
  original <- out[o, , drop = FALSE]
  stopifnot(!anyDuplicated(ref$gene), setequal(ref$gene, original$gene))
  ref <- ref[match(original$gene, ref$gene), ]
  check <- original
  check$direction <- ifelse(is.na(biased[o]) | !biased[o], "", paste0(original$direction, "-biased"))
  check$sex_t_panel_csv <- ifelse(panel$expressed[o] == "True", panel$t[o], NA_real_)
  for (k in c("sex_t", "sex_logFC", "gdx_t", colnames(ct))) check[[k]] <- round(check[[k]], 3L)
  for (k in c("sex_FDR", "gdx_FDR")) check[[k]] <- signif(check[[k]], 3L)
  rownames(check) <- rownames(ref) <- NULL
  delta <- all.equal(check[names(ref)], ref, tolerance = 1e-10)
  if (!isTRUE(delta)) stop("Table S15 handoff mismatch: ", paste(delta, collapse = ". "))
  message("Verified all 97 Table S15 expression rows at handoff precision.")
  out
}

ep_statistics <- function(tab, fits, panel_id = "original") {
  groups <- ep_groups_of(panel_id)
  ex <- tab[tab$expressed_hepatocytes, ]
  all_sb <- fits$sex$adj.P.Val < EP_FDR
  in_panel <- rownames(fits$sex) %in% ex$gene
  ft <- stats::fisher.test(table(factor(in_panel, c(TRUE, FALSE)), factor(all_sb, c(TRUE, FALSE))))
  rows <- list()
  add <- function(id, n, value, p = NA_real_, note = "") rows[[length(rows) + 1L]] <<-
    data.frame(id = id, n = n, value = value, p = p, note = note, stringsAsFactors = FALSE)
  add("panel_enzymes", nrow(tab), nrow(tab))
  add("expressed_in_hepatocytes", nrow(tab), nrow(ex))
  add("sex_biased", nrow(ex), sum(ex$sex_biased))
  add("sex_biased_pct", nrow(ex), 100 * mean(ex$sex_biased))
  add("background_expressed_genes", length(all_sb), length(all_sb), note = "passing filterByExpr in hepatocytes")
  add("background_sex_biased", length(all_sb), sum(all_sb))
  add("background_sex_biased_pct", length(all_sb), 100 * mean(all_sb))
  add("panel_vs_background_or_conditional", length(all_sb), unname(ft$estimate), ft$p.value, "fisher.test conditional MLE")
  for (gr in groups) {
    d <- ex[ex$group == gr, ]
    add(paste0("step_", gsub("[^A-Za-z]+", "_", tolower(gr))), nrow(d), sum(d$sex_biased), note = gr)
  }
  el <- ex$group == "Elongation cycle"
  fe <- stats::fisher.test(table(factor(el, c(TRUE, FALSE)), factor(ex$sex_biased, c(TRUE, FALSE))))
  add("elongation_vs_rest_or_conditional", nrow(ex), unname(fe$estimate), fe$p.value, "fisher.test conditional MLE")
  # The letter's "odds ratio 2.45, p = 0.14" compares the elongation cycle with
  # all other expressed hepatocyte genes, not with the rest of the panel.
  eg <- rownames(fits$sex) %in% ex$gene[el]
  fb <- stats::fisher.test(table(factor(eg, c(TRUE, FALSE)), factor(all_sb, c(TRUE, FALSE))))
  add("elongation_vs_expressed_background_or_conditional", length(all_sb), unname(fb$estimate), fb$p.value,
    "fisher.test conditional MLE; elongation cycle vs all other expressed genes")
  # Is sex bias concentrated in any one substrate-preference group? Chi-square
  # statistic across the five groups, referred to 100,000 permutations of the
  # sex-bias labels among the expressed enzymes (seed fixed).
  grp <- factor(ex$group, groups)
  chi <- function(s) unname(suppressWarnings(stats::chisq.test(table(grp, s), correct = FALSE)$statistic))
  obs <- chi(ex$sex_biased)
  set.seed(1)
  perm <- replicate(EP_PERMUTATIONS, chi(sample(ex$sex_biased)))
  add("substrate_group_permutation_chisq", nrow(ex), obs, (1 + sum(perm >= obs - 1e-12)) / (1 + EP_PERMUTATIONS),
    sprintf("chi-square across the %s groups vs %d label permutations",
      c("five", "six", "seven", "eight")[length(groups) - 4L], EP_PERMUTATIONS))
  sb <- ex[ex$sex_biased, ]
  r <- stats::cor.test(sb$sex_t, sb$gdx_t)
  add("gdx_reversal_pearson_r", nrow(sb), unname(r$estimate), r$p.value, "voom sex t vs voom male-GDX t")
  add("gdx_reversal_sign_flipped", nrow(sb), sum(sign(sb$gdx_t) != sign(sb$sex_t)))
  add("gdx_fdr_significant", nrow(sb), sum(sb$gdx_FDR < EP_FDR), note = paste(sb$gene[sb$gdx_FDR < EP_FDR], collapse = ";"))
  rt <- stats::cor.test(sb$tracked_scaled_t, sb$gdx_t)
  add("gdx_reversal_pearson_r_tracked_sex_t", nrow(sb), unname(rt$estimate), rt$p.value, "sensitivity: Workflow 02 scaled-data sex t")
  add("highest_in_hepatocytes", nrow(ex), sum(ex$highest_cell_type == "Hepatocytes"))
  if (!is.null(ex$in_original_97)) {
    # The expanded panel is reported as two halves as well as a whole, so that the 97-gene list the
    # November 2026 analysis used can still be read off the panel that replaced it.
    for (part in c(original = TRUE, added = FALSE)) {
      d <- ex[ex$in_original_97 == part, ]
      label <- if (part) "original_97" else "added_genes"
      add(paste0(label, "_expressed"), sum(tab$in_original_97 == part), nrow(d))
      add(paste0(label, "_sex_biased"), nrow(d), sum(d$sex_biased))
      add(paste0(label, "_sex_biased_pct"), nrow(d), 100 * mean(d$sex_biased))
      f <- stats::fisher.test(table(factor(rownames(fits$sex) %in% d$gene, c(TRUE, FALSE)),
        factor(all_sb, c(TRUE, FALSE))))
      add(paste0(label, "_vs_background_or_conditional"), length(all_sb), unname(f$estimate), f$p.value,
        "fisher.test conditional MLE; this half of the panel vs all other expressed genes")
    }
  } else {
    add("as_run_t_max_abs_difference", nrow(ex), max(abs(ex$sex_t - ex$as_run_t)))
    add("as_run_t_median_abs_difference", nrow(ex), stats::median(abs(ex$sex_t - ex$as_run_t)))
  }
  # GH-pulse responsiveness (Workflow 25) of sex-biased versus other expressed panel enzymes.
  if (file.exists(EP_GH)) {
    gh <- utils::read.csv(EP_GH, stringsAsFactors = FALSE)
    x <- ex[ex$gene %in% gh$gene[is.finite(gh$gh_any_fdr)], ]
    resp <- gh$gh_any_fdr[match(x$gene, gh$gene)] < EP_FDR
    a <- sum(x$sex_biased & resp); b <- sum(x$sex_biased & !resp); c <- sum(!x$sex_biased & resp); d <- sum(!x$sex_biased & !resp)
    add("gh_pulse_responsive_sex_biased", a + b, a, note = sprintf("%d of %d sex-biased vs %d of %d other expressed", a, a + b, c, c + d))
    add("gh_pulse_panel_or_sample", nrow(x), (a * d) / (b * c), stats::fisher.test(matrix(c(a, c, b, d), 2L))$p.value,
      "sample odds ratio, Fisher exact p")
  }
  do.call(rbind, rows)
}

# Values the manuscript (Results, Figure S7 legend) and the reviewer letter
# (major point 5, R1.12) cite. The run stops if any moves.
EP_EXPECTED <- list(panel_enzymes = 97, expressed_in_hepatocytes = 89, sex_biased = 26, sex_biased_pct = 29.2,
  background_expressed_genes = 13827, background_sex_biased = 4005, background_sex_biased_pct = 29.0, panel_vs_background_or_conditional = 1.01,
  step_elongation_cycle = 7, step_desaturation = 2, step_de_novo_synthesis = 1,
  step_sphingoid_base_and_n_acyl_length = 2, step_acyl_coa_pool = 14,
  elongation_vs_expressed_background_or_conditional = 2.45,
  gdx_reversal_pearson_r = -0.86, highest_in_hepatocytes = 53)

ep_check <- function(st, tab) {
  v <- stats::setNames(st$value, st$id)
  digits <- c(sex_biased_pct = 1, background_sex_biased_pct = 1, panel_vs_background_or_conditional = 2, gdx_reversal_pearson_r = 2,
    elongation_vs_expressed_background_or_conditional = 2)
  got <- vapply(names(EP_EXPECTED), function(n) round(v[[n]], if (n %in% names(digits)) digits[[n]] else 0), numeric(1L))
  check <- data.frame(id = names(EP_EXPECTED), cited = unlist(EP_EXPECTED), reproduced = got,
    matches = got == unlist(EP_EXPECTED), row.names = NULL)
  print(check, row.names = FALSE)
  p <- st$p[st$id == "gdx_reversal_pearson_r"]
  if (signif(p, 2) != 1.9e-8) stop("Gonadectomy reversal p moved: ", p, call. = FALSE)
  if ("gh_pulse_panel_or_sample" %in% st$id && round(st$p[st$id == "gh_pulse_panel_or_sample"], 3) != 0.109)
    stop("Panel GH-pulse enrichment p moved", call. = FALSE)
  if (st$p[st$id == "panel_vs_background_or_conditional"] < 0.995) stop("Panel background p moved", call. = FALSE)
  if (round(st$p[st$id == "substrate_group_permutation_chisq"], 2) != 0.44) stop("Substrate-group permutation p moved", call. = FALSE)
  if (!all(check$matches)) stop("Cited enzyme-panel values no longer reproduce: ", paste(check$id[!check$matches], collapse = ", "), call. = FALSE)
  if (tab$highest_cell_type[tab$gene == "Cers6"] != "Immune cells") stop("Cers6 is no longer highest in immune cells", call. = FALSE)
  if (v[["as_run_t_max_abs_difference"]] > 0.11) stop("voom t drifted from the as-run panel", call. = FALSE)
  check
}

enzyme_groups <- c("De novo synthesis" = "De novo\nsynthesis", "Elongation cycle" = "Elongation\ncycle",
  "Desaturation" = "Desaturation", "Sphingoid base and N-acyl length" = "Sphingoid base\n& N-acyl length",
  "Acyl-CoA pool" = "Acyl-CoA pool", "Head group and backbone" = "Head group\n& backbone",
  "Storage and mobilisation" = "Storage &\nmobilisation",
  "Phospholipid remodelling" = "Phospholipid\nremodelling")

# The axis labels of whichever panel is drawn, in the order of its groups.
ep_group_labels <- function(points) enzyme_groups[intersect(names(enzyme_groups),
  if (is.factor(points$group)) levels(points$group) else unique(points$group))]

enzyme_gonadal_panel <- function(points, colours) {
  enzyme_groups <- ep_group_labels(points)
  levels <- names(enzyme_groups)
  points$group <- factor(points$group, levels = levels)
  counts <- points |>
    dplyr::group_by(group, .drop = FALSE) |>
    dplyr::summarise(n_tested = dplyr::n(), n_bh = sum(sex_biased), .groups = "drop")
  points$plot_x <- as.integer(points$group) + withr::with_seed(106L, stats::runif(nrow(points), -.24, .24))
  points$label <- ifelse(points$gene %in% EP_NAMED, points$gene, "")
  plot <- ggplot2::ggplot(points, ggplot2::aes(plot_x, sex_t, colour = direction)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .28, colour = "grey56") +
    ggplot2::geom_point(size = 1.4) +
    msp_labels(points, ggplot2::aes(x = plot_x, y = sex_t, label = label, colour = direction),
      italic = TRUE, size = 7) +
    ggplot2::scale_colour_manual(values = colours, breaks = names(colours),
      labels = c("Female-biased", "Male-biased", "BH q ≥ 0.05"), name = NULL) +
    ggplot2::scale_x_continuous(breaks = seq_along(levels),
      labels = sprintf("%s\n(n = %d)", enzyme_groups, counts$n_tested),
      expand = ggplot2::expansion(add = .55)) +
    ggplot2::scale_y_continuous(breaks = seq(-15, 10, by = 5), expand = ggplot2::expansion(mult = .12)) +
    ggplot2::labs(x = NULL, y = "Hepatocyte gonadal sex bias t\n(Testes − Ovaries)") +
    msp_theme(8) + ggplot2::theme(axis.ticks.x = ggplot2::element_blank(), legend.position = "top")
  msp_panel(plot, list(points = points, group_counts = counts), 170, 66)
}

enzyme_gdx_panel <- function(points, colours) {
  points <- points[points$sex_biased, ]
  r <- stats::cor.test(points$sex_t, points$gdx_t, method = "pearson")
  annotation <- sprintf("Pearson r = %.2f, p = %.2g", r$estimate, r$p.value)
  plot <- ggplot2::ggplot(points, ggplot2::aes(sex_t, gdx_t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .24, colour = "grey68") +
    ggplot2::geom_vline(xintercept = 0, linewidth = .24, colour = "grey68") +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey40", linewidth = .35) +
    ggplot2::geom_point(ggplot2::aes(colour = direction), size = 1.35) +
    ggrepel::geom_text_repel(ggplot2::aes(label = gene, colour = direction), seed = 706,
      family = manuscript_panel_font, fontface = "italic", size = 6.5 / ggplot2::.pt,
      bg.color = "white", bg.r = .08, point.padding = .22,
      box.padding = .32, segment.size = .18, min.segment.length = 0, max.overlaps = Inf,
      max.iter = 15000L, max.time = Inf, force = 3) +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(-10, 10, by = 5), expand = ggplot2::expansion(mult = .17)) +
    ggplot2::scale_y_continuous(n.breaks = 5, expand = ggplot2::expansion(mult = .17)) +
    ggplot2::labs(x = "Hepatocyte gonadal sex bias t\n(Testes − Ovaries)",
      y = "Male gonadectomy t (GDX − sham)", subtitle = annotation) +
    msp_theme(8) + ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 8, hjust = .5))
  msp_panel(plot, points, 120, 90)
}

# Figure S7B: mean HEPATOCYTE expression of every hepatocyte-expressed enzyme of the panel. The
# page is set on its side with respect to the first submission - a gene is a ROW, not a column, so
# its name is read horizontally - and the run of genes is broken into columns, because at the 7 pt
# type floor a legible row needs EP_HEAT_PITCH points and the panel now carries several hundred
# genes. Nothing here is a fixed number of columns: the count follows the gene count, and the page
# stops the run rather than letting it overflow.
#
# The other four liver cell types are not drawn, but the one comparison the manuscript makes across
# them is kept: a gene whose mean expression is highest in another cell type carries an open mark
# beside its tile. The cell type itself stays in the source data and in Table S15's
# highest_cell_type column, so nothing is lost, only moved off the page.
EP_HEAT_PITCH <- 7.6     # pt per gene row, the floor a 7 pt name can be read at
EP_HEAT_TILE <- 14       # pt for the one hepatocyte tile of a row
EP_HEAT_MARK <- 9        # pt right of the tile, for the highest-elsewhere mark
EP_HEAT_LABEL <- 38      # pt reserved for a gene name at the left of its row
EP_HEAT_GAP <- 11        # pt between one column of genes and the next
EP_HEAT_HEADER <- 2L     # slots a group heading takes, because it is set on two lines
EP_HEAT_TOP <- 16        # pt for the key above the first row
EP_HEAT_BOTTOM <- 34     # pt for the colour bar and its title
EP_HEAT_RIGHT <- 4       # pt of right margin; nothing overhangs the last column now
EP_HEAT_RUN <- 700       # pt of run a column may use, so the page stays a portrait page
EP_HEAT_PAGE <- 578      # pt of usable width on a 612 pt supplementary page

# The colour key is written as coloured words rather than a legend box, as Figure S7A writes it.
ep_key_of_words <- function(labels, colours, gap_pt = 14) paste(
  sprintf("<span style='color:%s'>**%s**</span>", colours, labels),
  collapse = sprintf("<span style='font-size:%gpt'> </span>", gap_pt))

# The genes in order, each group headed by its name, dealt into columns. The number of columns is
# not written down: it follows the gene count and the page width. A group starts a fresh column
# rather than be broken, unless it is taller than a whole column, and then only it is broken.
#
# As many columns as the page holds are used, and then the shortest packing for that many, because
# the page is as tall as its longest column: more columns means a shorter page, and a short page is
# what a supplementary figure of several hundred rows needs.
EP_HEAT_COLUMN_PT <- EP_HEAT_LABEL + EP_HEAT_TILE + EP_HEAT_MARK + EP_HEAT_GAP
EP_HEAT_COLUMNS <- as.integer(floor((EP_HEAT_PAGE - EP_HEAT_RIGHT) / EP_HEAT_COLUMN_PT))

ep_heatmap_pack <- function(block, rows) {
  out <- list(); col <- 1L; used <- 0L
  for (name in names(block)) {
    members <- block[[name]]
    while (length(members)) {
      whole <- EP_HEAT_HEADER + length(members)
      if (used > 0L && used + whole > rows && whole <= rows) { col <- col + 1L; used <- 0L }
      take <- min(length(members), rows - used - EP_HEAT_HEADER)
      if (take < 1L) { col <- col + 1L; used <- 0L; next }
      out[[length(out) + 1L]] <- data.frame(index = NA_integer_, column = col, slot = used + 1L,
        header = name, stringsAsFactors = FALSE)
      out[[length(out) + 1L]] <- data.frame(index = members[seq_len(take)], column = col,
        slot = used + EP_HEAT_HEADER + seq_len(take), header = NA_character_, stringsAsFactors = FALSE)
      used <- used + EP_HEAT_HEADER + take
      members <- members[-seq_len(take)]
      if (length(members)) { col <- col + 1L; used <- 0L }
    }
  }
  do.call(rbind, out)
}

ep_heatmap_columns <- function(group, gene) {
  block <- split(seq_along(gene), group)
  block <- block[order(match(names(block), levels(group)))]
  slots <- sum(lengths(block)) + EP_HEAT_HEADER * length(block)
  rows_max <- floor(EP_HEAT_RUN / EP_HEAT_PITCH)
  # The most columns the page holds first, and within that the shortest column that packs into them.
  for (columns in rev(seq_len(EP_HEAT_COLUMNS))) {
    start <- max(EP_HEAT_HEADER + 1L, ceiling(slots / columns))
    if (start > rows_max) next
    for (rows in start:rows_max) {
      packed <- ep_heatmap_pack(block, rows)
      if (max(packed$column) <= columns) return(packed)
    }
  }
  stop(sprintf(paste("Figure S7B cannot hold %d genes in %d columns of %d rows: it needs a second",
    "supplementary page, which is not a decision this script can take."),
    length(gene), EP_HEAT_COLUMNS, rows_max), call. = FALSE)
}

enzyme_expression_panel <- function(points, means, colours) {
  enzyme_groups <- ep_group_labels(points)
  cell_types <- colnames(means)
  points$group <- factor(points$group, levels = names(enzyme_groups), labels = unname(enzyme_groups))
  points <- points[order(points$group, points$gene), ]
  means <- means[points$gene, , drop = FALSE]
  peak <- data.frame(gene = points$gene, highest_cell_type = cell_types[max.col(means, ties.method = "first")])
  layout <- ep_heatmap_columns(points$group, points$gene)
  genes <- layout[!is.na(layout$index), ]
  genes <- cbind(points[genes$index, c("gene", "group", "direction")], genes[c("column", "slot")])
  headers <- layout[is.na(layout$index), c("column", "slot", "header")]
  # The heading is set on two lines so it fits the column it heads.
  headers$header <- unname(enzyme_groups[match(headers$header, unname(enzyme_groups))])
  # Every cell type stays in the exported long table; only hepatocytes are drawn.
  long <- cbind(genes[c("gene", "group", "column", "slot")],
    as.data.frame(means[genes$gene, , drop = FALSE])) |>
    tidyr::pivot_longer(dplyr::all_of(cell_types), names_to = "cell_type", values_to = "mean_log2_cpm_plus_one") |>
    dplyr::mutate(cell_type = factor(cell_type, levels = cell_types))
  stopifnot("Figure S7B has no hepatocyte column to draw" = "Hepatocytes" %in% cell_types)
  values <- as.data.frame(long[long$cell_type == "Hepatocytes", ])
  values$elsewhere <- peak$highest_cell_type[match(values$gene, peak$gene)] != "Hepatocytes"
  colours["not biased"] <- "grey18"

  mark_x <- 1.5 + .5 * EP_HEAT_MARK / EP_HEAT_TILE
  per_column <- max(c(genes$slot, headers$slot))
  width_pt <- length(unique(layout$column)) * EP_HEAT_COLUMN_PT + EP_HEAT_RIGHT
  height_pt <- per_column * EP_HEAT_PITCH + EP_HEAT_TOP + EP_HEAT_BOTTOM
  longest <- msp_width_pt(as.character(genes$gene), 7, "italic")
  stopifnot(
    "Figure S7B's tallest column of genes no longer fits the page" =
      per_column * EP_HEAT_PITCH <= EP_HEAT_RUN,
    "A gene name of Figure S7B is wider than the space reserved for it" =
      longest <= EP_HEAT_LABEL - 4,
    "A group heading of Figure S7B is wider than the column it heads" =
      msp_width_pt(unlist(strsplit(headers$header, "\n", fixed = TRUE)), 7, "bold") <=
        EP_HEAT_LABEL + EP_HEAT_TILE + EP_HEAT_MARK + EP_HEAT_GAP,
    "Figure S7B is wider than the 612 pt supplementary page" = width_pt <= EP_HEAT_PAGE,
    "A gene of Figure S7B was dealt into no column, or into two" =
      nrow(genes) == nrow(points) && !anyDuplicated(genes$gene),
    "A gene of Figure S7B is drawn more than once" =
      nrow(values) == nrow(genes) && !anyDuplicated(values$gene),
    "A gene of Figure S7B has no highest cell type" = !anyNA(values$elsewhere))

  key <- data.frame(
    label = c("\u2640-biased", "\u2642-biased", "BH q \u2265 0.05"),
    colour = unname(colours[c("female-biased", "male-biased", "not biased")]),
    stringsAsFactors = FALSE)
  subtitle <- paste0(ep_key_of_words(key$label, key$colour),
    sprintf("<span style='font-size:14pt'> </span>\u25cb highest in another liver cell type (%d of %d)",
      sum(values$elsewhere), nrow(values)))
  plot <- ggplot2::ggplot(values, ggplot2::aes(1, -slot)) +
    ggplot2::geom_tile(ggplot2::aes(fill = mean_log2_cpm_plus_one), colour = "white", linewidth = .17) +
    ggplot2::geom_point(data = values[values$elsewhere, ], ggplot2::aes(x = mark_x, y = -slot),
      inherit.aes = FALSE, shape = 1, size = .85, stroke = .3, colour = "grey26") +
    ggplot2::geom_text(data = genes, ggplot2::aes(x = .4, y = -slot, label = gene, colour = direction),
      inherit.aes = FALSE, hjust = 1, size = 7, size.unit = "pt",
      family = manuscript_panel_font, fontface = "italic") +
    ggplot2::geom_text(data = headers,
      ggplot2::aes(x = .4 - EP_HEAT_LABEL / EP_HEAT_TILE, y = -(slot + (EP_HEAT_HEADER - 1) / 2),
        label = header),
      inherit.aes = FALSE, hjust = 0, vjust = .5, size = 7, size.unit = "pt", colour = "black",
      lineheight = .95, family = manuscript_panel_font, fontface = "bold") +
    ggplot2::facet_wrap(ggplot2::vars(column), nrow = 1L) +
    ggplot2::scale_fill_viridis_c(option = "mako", direction = -1,
      limits = range(values$mean_log2_cpm_plus_one), breaks = seq(0, 12, 3),
      name = "Mean hepatocyte log2(CPM + 1)") +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_x_continuous(limits = c(.4 - EP_HEAT_LABEL / EP_HEAT_TILE,
      1.5 + EP_HEAT_MARK / EP_HEAT_TILE), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(-per_column - .5, -.5), expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL, subtitle = subtitle) +
    msp_theme(8) +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(), axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(), panel.spacing.x = grid::unit(EP_HEAT_GAP, "pt"),
      strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(2, EP_HEAT_RIGHT, 2, 2, "pt"),
      plot.subtitle = ggtext::element_markdown(size = 7, hjust = 0),
      legend.position = "bottom", legend.key.width = grid::unit(10, "mm"),
      legend.title = ggplot2::element_text(size = 7), legend.text = ggplot2::element_text(size = 6.4))
  long <- as.data.frame(long)
  long$row <- match(long$cell_type, cell_types)
  msp_panel(plot, list(heatmap_values = long, highest_cell_type = peak,
    column_layout = layout[c("column", "slot", "header")]),
    msp_page_mm(width_pt), msp_page_mm(height_pt))
}

ep_panels <- function(tab, fits, stem) {
  ex <- tab[tab$expressed_hepatocytes, ]
  sb <- ex[ex$sex_biased, ]
  points <- ex[c("gene", "group", "sex_t", "sex_biased", "gdx_t")]
  points$direction <- ifelse(ex$sex_biased, paste0(ex$direction, "-biased"), "not biased")
  palette <- get_color_palette("gonadal")
  colours <- c("female-biased" = palette[["Ovaries"]], "male-biased" = palette[["Testes"]], "not biased" = "grey68")
  panels <- list(enzyme_sex_bias_by_group = enzyme_gonadal_panel(points, colours),
    enzyme_gonadectomy_reversal = enzyme_gdx_panel(points, colours),
    enzyme_hepatocyte_expression = enzyme_expression_panel(points, fits$cell_types, colours))
  for (id in names(panels)) {
    panel <- panels[[id]]
    manuscript_panel_graphics(panel$plot, paste0(stem, id), panel$width, panel$height)
  }
  background <- data.frame(gene = rownames(fits$sex), sex_t = fits$sex$t, sex_FDR = fits$sex$adj.P.Val,
    in_panel = rownames(fits$sex) %in% ex$gene, bh_hit = fits$sex$adj.P.Val < EP_FDR)
  long <- panels$enzyme_hepatocyte_expression$data$heatmap_values
  long$group <- names(enzyme_groups)[match(long$group, enzyme_groups)]
  long$value <- long$mean_log2_cpm_plus_one
  list(enzyme_sex_bias_by_group_background = background,
    enzyme_sex_bias_by_group_counts = panels$enzyme_sex_bias_by_group$data$group_counts,
    enzyme_hepatocyte_expression_highest_cell_type = panels$enzyme_hepatocyte_expression$data$highest_cell_type,
    enzyme_sex_bias_by_group = ex[, c("gene", "group", "sex_t", "sex_FDR", "direction")],
    enzyme_gonadectomy_reversal = sb[, c("gene", "group", "sex_t", "gdx_t", "gdx_FDR", "direction")],
    enzyme_hepatocyte_expression = long[, c("gene", "group", "cell_type", "value")])
}

run_enzyme_panel <- function(args = commandArgs(TRUE)) {
  usage <- paste("Rscript scripts/workflows/26_enzyme_panel.R [--panel=original|expanded]",
    "--validate-only | --output=FRESH_DIR")
  if (identical(args, "--help")) return(cat(usage, "\n"))
  panel_id <- "original"
  chosen <- grepl("^--panel=", args)
  if (any(chosen)) {
    panel_id <- sub("^--panel=", "", args[chosen][[1L]])
    if (!panel_id %in% names(EP_PANEL_FILES)) stop(usage, call. = FALSE)
    args <- args[!chosen]
  }
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args))) stop(usage, call. = FALSE)
  if (!validate) {
    output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
    if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  }
  fits <- ep_fits()
  # The published values are checked on the original 97 on every run, whichever panel is scored,
  # so that a drift in the fits is caught before the expanded panel is read.
  tab <- ep_table(fits, "original")
  st <- ep_statistics(tab, fits, "original")
  check <- ep_check(st, tab)
  if (!identical(panel_id, "original")) {
    message("The 97-enzyme list still reproduces the values of the November 2026 analysis; now ",
      "scoring the expanded Gene Ontology panel, which is what the manuscript reports.")
    tab <- ep_table(fits, panel_id)
    st <- ep_statistics(tab, fits, panel_id)
  }
  print(st, row.names = FALSE)
  named <- intersect(c("gene", "sex_t", "sex_FDR", "tracked_scaled_t", "tracked_scaled_FDR",
    "as_run_t", "gdx_t"), names(tab))
  print(tab[tab$gene %in% c(EP_NAMED, "Cers5", "Sgms1", "Ugcg"), named], row.names = FALSE, digits = 3)
  if (validate) return(invisible(tab))

  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(paste0(".", basename(output), "-"), tmpdir = dirname(output))
  for (d in c("tables", "panels", "source_data")) dir.create(file.path(staging, d), recursive = TRUE)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  src <- ep_panels(tab, fits, file.path(staging, "panels", ""))
  for (p in names(src)) utils::write.csv(src[[p]], file.path(staging, "source_data", paste0(p, ".csv")), row.names = FALSE, na = "")
  utils::write.csv(tab, file.path(staging, "tables", "TableS15_enzyme_panel.csv"), row.names = FALSE, na = "")
  utils::write.csv(st, file.path(staging, "tables", "enzyme_panel_statistics.csv"), row.names = FALSE, na = "")
  # `check` always scores the ORIGINAL 97-enzyme panel, whichever panel was requested (see the
  # comment above `tab <- ep_table(fits, "original")`), because it reproduces the values cited in
  # the manuscript. So the 97 / 89 / 26 / 53 in this file under enzyme_panel_expanded/ are not a
  # stale copy of the expanded panel's 366 / 324 / 97 / 148: the expanded counts live in
  # enzyme_panel_statistics.csv and TableS15_enzyme_panel.csv beside it.
  utils::write.csv(check, file.path(staging, "tables", "enzyme_panel_cited_values.csv"), row.names = FALSE, na = "")
  paths <- c(unique(c(EP_PANEL_FILES[[panel_id]], EP_PANEL)), EP_REFERENCE, EP_TRACKED, EP_GH,
    unlist(lapply(c("fcg_cell_types", "gdx_cell_types"),
    function(role) file.path(CTC_ROOT, role, c("counts.csv", "profiles.csv", "manifest.json")))))
  utils::write.csv(data.frame(path = paths, sha256 = vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    file.path(staging, "input_provenance.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "session_info.txt"))
  if (file.exists(output) || !file.rename(staging, output)) stop("Could not publish to fresh directory: ", output)
  message("Wrote the enzyme panels (Figures old 2E, S7A and S7B) and the Table S15 enzyme panel to ", output)
}

if (sys.nframe() == 0L) run_enzyme_panel()
