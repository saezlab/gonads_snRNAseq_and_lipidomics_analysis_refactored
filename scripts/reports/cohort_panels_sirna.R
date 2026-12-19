# All-round primary-hepatocyte knockdown checks for Figure S15C and Table S19.
source("scripts/reports/cohort_panels_assay_transcripts.R", local = TRUE)
source("scripts/reports/cohort_panels_assay_responses.R", local = TRUE)

sirna_march_counts <- function(count_path, metadata_path) {
  input <- cohort_csv(count_path)
  sheet <- cohort_csv(metadata_path)
  msp_require(sheet, "target", "sample")
  gene <- input[[1L]]
  counts <- as.matrix(input[-1L])
  rownames(counts) <- gene
  conditions <- unique(sheet$target)
  stopifnot(identical(colnames(counts), sheet$sample), identical(sheet$target, rep(conditions, 2L)),
    !anyNA(gene), !anyDuplicated(gene), is.numeric(counts),
    all(is.finite(counts) & counts >= 0 & counts == floor(counts)), all(colSums(counts) > 0))
  message(basename(count_path), ": ", nrow(counts), " genes × ", ncol(counts), " samples (",
    paste(utils::head(colnames(counts), 3L), collapse = ", "), ")")
  list(counts = counts, gene = gene, metadata = data.frame(sample = sheet$sample, condition = sheet$target,
    block = factor(rep(seq_len(2L), each = length(conditions))), metadata_crosscheck = TRUE))
}

sirna_april_counts <- function(paths) {
  data <- assay_april_blocked_counts(assay_april_counts(paths[["april"]]), paths[["april-sdrf"]])
  sheet <- cohort_csv(paths[["april-metadata"]])
  msp_require(sheet, c("group", "sample_name"), "sample")
  stopifnot(setequal(data$metadata$sample, sheet$sample))
  sheet <- sheet[match(data$metadata$sample, sheet$sample), ]
  stopifnot(identical(data$metadata$condition, sheet$group),
    identical(paste0("csb275_", data$metadata$well), sheet$sample_name))
  data$metadata$metadata_crosscheck <- TRUE
  data$metadata$block_source <- "consecutive blocks of six collection wells, checked against sequencing IDs"
  data
}

sirna_round_results <- function(input, round, control) {
  sirnas <- setdiff(unique(input$metadata$condition), c(control, "luc"))
  targets <- lapply(sirnas, function(siRNA) {
    if (siRNA == "Pld1 + Pld2") return(c("Pld1", "Pld2"))
    hit <- which(tolower(input$gene) == tolower(siRNA))
    stopifnot(length(hit) == 1L)
    input$gene[hit]
  })
  pairs <- data.frame(sirna = rep(sirnas, lengths(targets)), gene = unlist(targets, use.names = FALSE))
  # The fixed LOWESS span reproduces the supplied Table S19.
  voom_options <- list(span = .5)
  if ("adaptive.span" %in% names(formals(limma::voom))) voom_options$adaptive.span <- FALSE
  fit <- assay_csb_fit(input, control, unique(pairs$gene), voom_options)
  selected <- dplyr::left_join(pairs, fit$table,
    by = c(sirna = "contrast", gene = "gene_name"), relationship = "one-to-one")
  stopifnot(nrow(selected) == nrow(pairs), !anyNA(selected[["P.Value"]]))
  ref <- fit$metadata$condition == control
  results <- lapply(seq_len(nrow(selected)), function(i) {
    row <- selected[i, ]
    control_cpm <- mean(fit$cpm[row$gene_id, ref])
    treated <- fit$metadata$condition == row$sirna
    cpm <- unname(fit$cpm[row$gene_id, treated])
    summary <- data.frame(round = round, sirna = row$sirna, gene = row$gene, n_control = sum(ref),
      n_sirna = sum(treated), control_cpm = control_cpm, sirna_cpm = mean(cpm),
      frac_remaining = mean(cpm) / control_cpm, logFC = row$logFC, AveExpr = row$AveExpr,
      P.Value = row$P.Value, adj.P.Val = row$adj.P.Val)
    points <- data.frame(round = round, sirna = row$sirna, gene = row$gene,
      sample = fit$metadata$sample[treated], block = fit$metadata$block[treated],
      tmm_cpm = cpm, control_cpm = control_cpm, fraction = cpm / control_cpm)
    list(summary = summary, points = points)
  })
  list(summary = dplyr::bind_rows(lapply(results, function(row) row$summary)),
    points = dplyr::bind_rows(lapply(results, function(row) row$points)),
    roster = transform(fit$metadata, round = round))
}

# Table S19 reports the matched-lipid ULM, the statistic Figure 3F (Cyp2c38)
# and Figure S14E (Cyp2d9) plot: the univariate fit is restricted to the lipids
# the in vivo network assigns to the knocked-down gene, rather than run across
# all 661 measured lipids with a weight of zero outside the set. Table S9 keeps
# the whole-matrix scores and supplies the roster of genes that carry lipid
# edges at all.
sirna_matched_ulm <- function(knockdown_path, network_path, genes, figure_path) {
  source("scripts/core/validation_fig3fg.R", local = TRUE)
  t_table <- cohort_csv(knockdown_path)
  sif <- cohort_csv(network_path)
  msp_require(sif, c("node1", "node2", "mor"))
  network <- stats::setNames(sif[c("node1", "node2", "mor")], c("source", "target", "mor"))
  fig3fg_check_inputs(t_table, network, genes, "Table S19")
  fits <- lapply(genes, function(gene) {
    fit <- fig3fg_matched_ulm(t_table, network, gene, paste0("Table S19 (", gene, ")"))
    data.frame(gene = gene, n_matched_lipids = fit$n_matched_lipids,
      ulm_score = fit$score, ulm_p = fit$p_value)
  })
  matched <- do.call(rbind, fits)
  # The two genes those panels plot must come out at the saved panel values.
  figure <- cohort_csv(figure_path)
  msp_require(figure, c("gene", "n_matched_lipids", "ULM_score", "nominal_ULM_p"), "gene")
  shared <- match(figure$gene, matched$gene)
  stopifnot(!anyNA(shared))
  check <- all.equal(matched[shared, c("n_matched_lipids", "ulm_score", "ulm_p")],
    stats::setNames(figure[c("n_matched_lipids", "ULM_score", "nominal_ULM_p")],
      c("n_matched_lipids", "ulm_score", "ulm_p")),
    check.attributes = FALSE, tolerance = 1e-8)
  if (!isTRUE(check)) stop("Table S19 matched-lipid ULM differs from the saved matched-lipid panel values: ",
    paste(check, collapse = "; "), call. = FALSE)
  message("Matched-lipid ULM recomputed for ", nrow(matched), " April targets (",
    paste(matched$n_matched_lipids, collapse = ", "), " matched lipids); saved panel values reproduced.")
  matched
}

sirna_efficiency_table <- function(summary, ulm_path, reference_path, knockdown_path,
                                   network_path, figure_path) {
  ulm <- cohort_csv(ulm_path)
  msp_require(ulm, c("source", "condition", "score", "p_value"), c("source", "condition"))
  matched <- sirna_matched_ulm(knockdown_path, network_path,
    sort(ulm$source[tolower(ulm$source) == ulm$condition]), figure_path)
  on_target <- ulm |>
    dplyr::filter(tolower(source) == condition) |>
    dplyr::select(gene = source) |>
    dplyr::left_join(matched, by = "gene", relationship = "one-to-one") |>
    dplyr::transmute(round = "2025-04-23", gene, ulm_score, ulm_p)
  table <- summary |>
    dplyr::left_join(on_target, by = c("round", "gene"), relationship = "many-to-one") |>
    dplyr::mutate(status = dplyr::case_when(
      control_cpm < .1 ~ "Not expressed (Neg2 CPM < 0.1)",
      adj.P.Val < .05 & frac_remaining <= .5 ~ "Efficient",
      TRUE ~ "Inefficient (negative)"),
      low_expression = control_cpm < 1, excluded_samples = "none",
      lipid_outcome = dplyr::case_when(
        !is.na(ulm_score) ~ sub("-", "\u2212", sprintf("%.2f (p = %s)", ulm_score,
          sub("e-0?", "e\u2212", trimws(formatC(ulm_p, format = "g", digits = 2L))))),
        round == "2025-04-23" ~ "not in network",
        round %in% c("2025-03-19", "2025-03-25") ~ "not validated",
        TRUE ~ "no lipidomics"))
  reference <- cohort_csv(reference_path)
  key <- c("round", "sirna", "gene")
  msp_require(reference, names(table), key)
  stopifnot(nrow(reference) == nrow(table))
  reference <- dplyr::left_join(table[key], reference, by = key, relationship = "one-to-one")[names(table)]
  # CSB334 lipidomics arrived after the handoff (Workflow 07 --enzyme-kd-only;
  # Figure S12A-B, Table S15). The siRNA ordered against Elovl3 (not expressed)
  # depletes Elovl1 and is reported as an Elovl1 knockdown
  # (scripts/reports/csb334_elovl_arm_depletion.R). The handoff check skips this
  # one column for these rows.
  csb334 <- table$round == "CSB334 (2026-10)"
  table$lipid_outcome[csb334] <- ifelse(table$sirna[csb334] == "Elovl3",
    "Table S15 (as Elovl1 KD)", "Table S15; Fig. S12A\u2013D")
  reference$lipid_outcome[csb334] <- table$lipid_outcome[csb334]
  # The handoff carried the whole-matrix ULM for the three April targets that
  # sit in the global network. The table now reports the matched-lipid fit
  # instead, so that the number here is the one Figures 3F and S14E show; the
  # ULM columns of those rows are checked against the saved panel values in
  # sirna_matched_ulm() and are skipped here.
  rescored <- !is.na(table$ulm_score)
  stopifnot(sum(rescored) == nrow(matched), all(table$round[rescored] == "2025-04-23"),
    !anyNA(reference$ulm_score[rescored]))
  for (column in c("ulm_score", "ulm_p", "lipid_outcome")) {
    reference[[column]][rescored] <- table[[column]][rescored]
  }
  difference <- all.equal(table, reference, tolerance = 1e-8)
  if (!isTRUE(difference)) stop("Recomputed Table S19 differs from the handoff: ", paste(difference, collapse = "; "),
    call. = FALSE)
  table
}

sirna_efficiency_panel <- function(table, points, roster) {
  rounds <- unique(table$round)
  unknown <- "Not expressed (Neg2 CPM < 0.1)"
  row_id <- function(data) paste(data$round, data$sirna, data$gene)
  rows <- rev(row_id(table))
  labels <- stats::setNames(lapply(seq_len(nrow(table)), function(i) {
    gene <- table$gene[i]
    if (table$sirna[i] == "Pld1 + Pld2") bquote(italic(.(gene)) ~ "(dual)") else bquote(italic(.(gene)))
  }), row_id(table))
  table$row <- factor(row_id(table), levels = rows)
  points$row <- factor(row_id(points), levels = rows)
  table$round <- factor(table$round, levels = rounds)
  points$round <- factor(points$round, levels = rounds)
  plotted <- points[is.finite(points$fraction), ]
  assessed <- table$status != unknown
  colours <- stats::setNames(c("#0072B2", "#D55E00", "grey55"), c("Efficient", "Inefficient (negative)", unknown))
  base_theme <- msp_theme(7.5) + ggplot2::theme(strip.background = ggplot2::element_blank(),
    panel.spacing.y = grid::unit(1.1, "mm"), strip.placement = "outside")
  round_labels <- stats::setNames(sub(" \\(", "\n(", rounds), rounds)
  bars <- ggplot2::ggplot(table, ggplot2::aes(y = row)) +
    ggplot2::geom_blank(ggplot2::aes(x = 0)) +
    ggplot2::geom_vline(xintercept = .5, linetype = "dotted", colour = "grey55", linewidth = .23) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55", linewidth = .23) +
    ggplot2::geom_col(data = table[assessed, ], ggplot2::aes(x = frac_remaining, fill = status),
      width = .67, colour = "grey25", linewidth = .18) +
    ggplot2::geom_point(data = plotted, ggplot2::aes(x = fraction), size = .7) +
    ggplot2::geom_point(data = table[!assessed, ], ggplot2::aes(x = .06), shape = 4, size = 1.35, colour = "grey45") +
    ggplot2::geom_point(data = table[assessed & table$low_expression, ], ggplot2::aes(x = -.12),
      shape = 1, size = 1.3) +
    ggplot2::facet_grid(round ~ ., scales = "free_y", space = "free_y", switch = "y",
      labeller = ggplot2::labeller(round = round_labels)) +
    ggplot2::scale_y_discrete(labels = function(x) as.expression(unname(labels[x]))) +
    ggplot2::scale_x_continuous(breaks = c(0, .5, 1, 1.5, 2, 3)) +
    ggplot2::scale_fill_manual(values = colours, breaks = names(colours)[1:2],
      labels = c("Efficient", "Inefficient"), name = NULL) +
    ggplot2::labs(x = "Fraction of mean Neg2 CPM", y = NULL) + base_theme +
    ggplot2::theme(legend.position = "bottom", strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 1))
  values <- table |>
    dplyr::transmute(round, row, CPM = formatC(control_cpm, format = "fg", digits = 2L),
      log2FC = sprintf("%.2f", logFC), `BH q` = formatC(adj.P.Val, format = "g", digits = 2L),
      n = paste0(n_control, " vs ", n_sirna), Excluded = excluded_samples, `Lipid outcome` = lipid_outcome) |>
    tidyr::pivot_longer(-c(round, row), names_to = "field", values_to = "value")
  columns <- c(CPM = 0, log2FC = 13, `BH q` = 25, n = 38, Excluded = 49, `Lipid outcome` = 65)
  values$x <- unname(columns[values$field])
  ledger <- ggplot2::ggplot(values, ggplot2::aes(x, row, label = trimws(value))) +
    ggplot2::geom_text(hjust = 0, family = manuscript_panel_font, size = 7 / ggplot2::.pt) +
    ggplot2::facet_grid(round ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_x_continuous(position = "top", limits = c(-1, 100), breaks = columns, labels = names(columns)) +
    ggplot2::labs(x = NULL, y = NULL) + base_theme +
    ggplot2::theme(axis.text.x.top = ggplot2::element_text(hjust = 0, face = "bold"),
      axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(), strip.text = ggplot2::element_blank())
  plot <- patchwork::wrap_plots(bars, ledger, widths = c(1, 1.85)) +
    patchwork::plot_annotation(caption = "Open circle: 0.1 ≤ Neg2 CPM < 1. Cross: Neg2 CPM < 0.1.",
      theme = ggplot2::theme(plot.caption = ggplot2::element_text(family = manuscript_panel_font, size = 7, hjust = 0)))
  msp_panel(plot, list(points = points, roster = roster), 174, 115)
}

sirna_cohort_panels <- function(input, panels, overrides = character()) {
  transfer <- file.path(input, "large_transfer/primary_heps_rnaseq")
  march19 <- file.path(transfer, "20250319transfections")
  march25 <- file.path(transfer, "20250325transfections")
  april <- file.path(transfer, "20250423transfections")
  paths <- c(march19 = file.path(march19, "merged_counts_matrix_20250319transfections_with_gene_symbols.csv"),
    "march19-metadata" = file.path(march19, "metadata.csv"),
    march25 = file.path(march25, "merged_counts_matrix_20250325transfections_with_gene_symbols.csv"),
    "march25-metadata" = file.path(march25, "metadata.csv"),
    april = file.path(april, "merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv"),
    "april-metadata" = file.path(april, "metadata.csv"),
    csb334 = "../original_datasets/bulk_rnaseq/salmon.merged.gene_counts_length_scaled_csb334.tsv",
    csb336 = "../original_datasets/bulk_rnaseq/salmon.merged.gene_counts_length_scaled_csb336.tsv",
    ulm = analysis_current("03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS9_global_knockdown_ULM.csv"),
    knockdown = analysis_current("03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv"),
    network = analysis_current("03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv"),
    "fig3fg" = analysis_current("03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/fig3fg_matched/Fig3FG_matched_ULM.csv"),
    "table-s19" = file.path(input, "exports/TableS19_knockdown_efficiency_all_rounds.csv"))
  paths[names(overrides)] <- overrides
  paths <- cohort_paths(".", character(), paths)
  paths[] <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  provenance <- data.frame(path = unname(paths), resolved_path = unname(paths),
    sha256 = unname(vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    sha256_scope = "file_bytes", verification = "direct_file_bytes")
  inputs <- as.list(paths)
  rounds <- list(
    "2025-03-19" = sirna_march_counts(inputs[["march19"]], inputs[["march19-metadata"]]),
    "2025-03-25" = sirna_march_counts(inputs[["march25"]], inputs[["march25-metadata"]]),
    "2025-04-23" = sirna_april_counts(inputs),
    "CSB334 (2026-10)" = assay_csb_counts(inputs[["csb334"]], "CSB334", c("Neg2", "Cers6", "Elovl3", "Elovl6", "Scd1", "Sgms1"),
      inputs[["csb334-metadata"]]),
    "CSB336 (2026-11)" = assay_csb_counts(inputs[["csb336"]], "CSB336", c("Neg2", "Pld1", "Pld1 + Pld2", "Rxra", "Cebpb", "Pla2g4a"),
      inputs[["csb336-metadata"]]))
  results <- Map(sirna_round_results, rounds, names(rounds), c("neg2", "neg2", "neg2", "Neg2", "Neg2"))
  table <- sirna_efficiency_table(dplyr::bind_rows(lapply(results, function(round) round$summary)),
    inputs[["ulm"]], inputs[["table-s19"]], inputs[["knockdown"]], inputs[["network"]],
    inputs[["fig3fg"]])
  points <- dplyr::bind_rows(lapply(results, function(round) round$points))
  roster <- dplyr::bind_rows(lapply(results, function(round) round$roster))
  message("Verified all ", nrow(table), " Table S19 rows across ", length(rounds), " siRNA rounds against the handoff.")
  list(panels = list(S15C = sirna_efficiency_panel(table, points, roster)),
    tables = list(TableS19_knockdown_efficiency_all_rounds = table), provenance = provenance,
    panel_inputs = data.frame(panel = panels, input = names(paths), path = unname(paths)),
    section = "03_gonadal_sex_biased_regulatory_circuitry", title = "Primary-hepatocyte knockdown efficiency",
    description = c("Five RNA-seq rounds supply the blocked limma-voom contrasts and TMM CPM ratios.",
      "Table S19 verifies all targets and reports the matched-lipid ULM of Figures 3F and S14E."))
}
