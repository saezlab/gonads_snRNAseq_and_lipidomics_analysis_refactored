#!/usr/bin/env Rscript
# Workflow 26: chain-length and saturation enzyme panel (Figure S10A-C and the
# panel component of Table S15).
#
# The a priori panel of 97 enzymes (data/RNA/enzyme_panel/) is scored on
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
source("scripts/reports/manuscript_panel_io.R")

EP_PANEL <- "data/RNA/enzyme_panel/enzyme_panel_97_list.csv"
EP_TRACKED <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData"
EP_GH <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gh_stat5_public_reanalysis/tables/fcg_vs_gh_stat5_genes.csv"
EP_GROUPS <- c("De novo synthesis", "Elongation cycle", "Desaturation", "Sphingoid base and N-acyl length", "Acyl-CoA pool")
EP_CELL_TYPES <- c("Hepatocytes", "Endothelial cells", "Stellate cells", "Immune cells", "Cholangiocytes")
EP_NAMED <- c("Elovl3", "Elovl1", "Scd1", "Elovl5", "Hacd2", "Hacd3", "Cers6", "Acot3", "Acot4")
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

ep_table <- function(fits) {
  panel <- utils::read.csv(EP_PANEL, stringsAsFactors = FALSE)
  stopifnot(nrow(panel) == 97L, !anyDuplicated(panel$gene), all(panel$group %in% EP_GROUPS))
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
  # The as-run list must agree on membership and calls.
  stopifnot(identical(expressed, panel$expressed == "True"),
    identical(biased[expressed], panel$sex_biased[expressed] == "True"))
  out
}

ep_statistics <- function(tab, fits) {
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
  for (gr in EP_GROUPS) {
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
  grp <- factor(ex$group, EP_GROUPS)
  chi <- function(s) unname(suppressWarnings(stats::chisq.test(table(grp, s), correct = FALSE)$statistic))
  obs <- chi(ex$sex_biased)
  set.seed(1)
  perm <- replicate(EP_PERMUTATIONS, chi(sample(ex$sex_biased)))
  add("substrate_group_permutation_chisq", nrow(ex), obs, (1 + sum(perm >= obs - 1e-12)) / (1 + EP_PERMUTATIONS),
    sprintf("chi-square across the five groups vs %d label permutations", EP_PERMUTATIONS))
  sb <- ex[ex$sex_biased, ]
  r <- stats::cor.test(sb$sex_t, sb$gdx_t)
  add("gdx_reversal_pearson_r", nrow(sb), unname(r$estimate), r$p.value, "voom sex t vs voom male-GDX t")
  add("gdx_reversal_sign_flipped", nrow(sb), sum(sign(sb$gdx_t) != sign(sb$sex_t)))
  add("gdx_fdr_significant", nrow(sb), sum(sb$gdx_FDR < EP_FDR), note = paste(sb$gene[sb$gdx_FDR < EP_FDR], collapse = ";"))
  rt <- stats::cor.test(sb$tracked_scaled_t, sb$gdx_t)
  add("gdx_reversal_pearson_r_tracked_sex_t", nrow(sb), unname(rt$estimate), rt$p.value, "sensitivity: Workflow 02 scaled-data sex t")
  add("highest_in_hepatocytes", nrow(ex), sum(ex$highest_cell_type == "Hepatocytes"))
  add("as_run_t_max_abs_difference", nrow(ex), max(abs(ex$sex_t - ex$as_run_t)))
  add("as_run_t_median_abs_difference", nrow(ex), stats::median(abs(ex$sex_t - ex$as_run_t)))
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

# Values the manuscript (Results, Figure S10 legend) and the reviewer letter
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

ep_panels <- function(tab, stem) {
  ex <- tab[tab$expressed_hepatocytes, ]
  ex$group <- factor(ex$group, EP_GROUPS)
  ex$bias <- factor(ifelse(ex$direction == "", "Not biased", ifelse(ex$direction == "female", "Female-biased", "Male-biased")),
    c("Female-biased", "Male-biased", "Not biased"))
  cols <- c("Female-biased" = "#e54141", "Male-biased" = "#4173d8", "Not biased" = "grey70")
  set.seed(1)
  ex$x <- as.integer(ex$group) + stats::runif(nrow(ex), -.25, .25)
  a <- ggplot2::ggplot(ex, ggplot2::aes(x, sex_t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = "grey60") +
    ggplot2::geom_point(ggplot2::aes(colour = bias), size = 1.1) +
    msp_labels(ex[ex$gene %in% EP_NAMED, ], ggplot2::aes(label = gene, colour = bias), italic = TRUE) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::scale_x_continuous(breaks = seq_along(EP_GROUPS), labels = gsub(" and ", "\n& ", EP_GROUPS)) +
    ggplot2::labs(x = NULL, y = "Hepatocyte gonadal t (testes vs ovaries)") + msp_theme() +
    ggplot2::theme(legend.position = "top")
  sb <- ex[ex$sex_biased, ]
  r <- stats::cor.test(sb$sex_t, sb$gdx_t)
  b <- ggplot2::ggplot(sb, ggplot2::aes(sex_t, gdx_t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = "grey60") +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25, colour = "grey60") +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey40", linewidth = .4) +
    ggplot2::geom_point(ggplot2::aes(colour = bias), size = 1.2) +
    msp_labels(sb, ggplot2::aes(label = gene, colour = bias), italic = TRUE) +
    ggplot2::scale_colour_manual(values = cols, guide = "none") +
    ggplot2::labs(x = "Gonadal sex t (testes vs ovaries)", y = "Male gonadectomy t (GDX vs sham)",
      subtitle = sprintf("Pearson r = %.2f, p = %.1e, n = %d", r$estimate, r$p.value, nrow(sb))) + msp_theme()
  long <- do.call(rbind, lapply(EP_CELL_TYPES, function(ct) data.frame(gene = ex$gene, group = ex$group,
    cell_type = ct, value = ex[[paste0("log2CPM_", gsub(" ", "_", ct))]])))
  long$gene <- factor(long$gene, ex$gene[order(ex$group, ex$gene)])
  long$cell_type <- factor(long$cell_type, rev(EP_CELL_TYPES))
  c <- ggplot2::ggplot(long, ggplot2::aes(gene, cell_type, fill = value)) + ggplot2::geom_tile() +
    ggplot2::facet_grid(~group, scales = "free_x", space = "free_x", labeller = ggplot2::label_wrap_gen(14)) +
    ggplot2::scale_fill_viridis_c(name = "Mean log2(CPM + 1)") +
    ggplot2::labs(x = NULL, y = NULL) + msp_theme(6) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = .5, face = "italic", size = 5),
      legend.position = "top", strip.text = ggplot2::element_text(size = 5.5))
  manuscript_panel_graphics(a, paste0(stem, "FigureS10A"), 180, 70)
  manuscript_panel_graphics(b, paste0(stem, "FigureS10B"), 90, 80)
  manuscript_panel_graphics(c, paste0(stem, "FigureS10C"), 180, 70)
  list(A = ex[, c("gene", "group", "sex_t", "sex_FDR", "direction")],
    B = sb[, c("gene", "group", "sex_t", "gdx_t", "gdx_FDR", "direction")],
    C = long[, c("gene", "group", "cell_type", "value")])
}

run_enzyme_panel <- function(args = commandArgs(TRUE)) {
  usage <- "Rscript scripts/workflows/26_enzyme_panel.R --validate-only | --output=FRESH_DIR"
  if (identical(args, "--help")) return(cat(usage, "\n"))
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args))) stop(usage, call. = FALSE)
  if (!validate) {
    output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
    if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  }
  fits <- ep_fits()
  tab <- ep_table(fits)
  st <- ep_statistics(tab, fits)
  print(st, row.names = FALSE)
  print(tab[tab$gene %in% c(EP_NAMED, "Cers5", "Sgms1", "Ugcg"), c("gene", "sex_t", "sex_FDR", "tracked_scaled_t",
    "tracked_scaled_FDR", "as_run_t", "gdx_t")], row.names = FALSE, digits = 3)
  check <- ep_check(st, tab)
  if (validate) return(invisible(tab))

  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(paste0(".", basename(output), "-"), tmpdir = dirname(output))
  for (d in c("tables", "panels", "source_data")) dir.create(file.path(staging, d), recursive = TRUE)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  src <- ep_panels(tab, file.path(staging, "panels", ""))
  for (p in names(src)) utils::write.csv(src[[p]], file.path(staging, "source_data", paste0("FigureS10", p, ".csv")), row.names = FALSE, na = "")
  utils::write.csv(tab, file.path(staging, "tables", "TableS15_enzyme_panel.csv"), row.names = FALSE, na = "")
  utils::write.csv(st, file.path(staging, "tables", "enzyme_panel_statistics.csv"), row.names = FALSE, na = "")
  utils::write.csv(check, file.path(staging, "tables", "enzyme_panel_cited_values.csv"), row.names = FALSE, na = "")
  paths <- c(EP_PANEL, EP_TRACKED, file.path(CTC_ROOT, c("fcg_cell_types", "gdx_cell_types"), "counts.csv"), EP_GH)
  utils::write.csv(data.frame(path = paths, sha256 = vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    file.path(staging, "input_provenance.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "session_info.txt"))
  if (file.exists(output) || !file.rename(staging, output)) stop("Could not publish to fresh directory: ", output)
  message("Wrote Figure S10A-C and the Table S15 enzyme panel to ", output)
}

if (sys.nframe() == 0L) run_enzyme_panel()
