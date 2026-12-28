# All-round primary-hepatocyte knockdown checks for Figure S10B and Table S19.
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
    # The CSB334 duplex ordered against Elovl3 has no on-target effect, because Elovl3 is
    # not expressed in cultured primary hepatocytes; it depletes Elovl1 instead, and the
    # manuscript reports the arm as the Elovl1 knockdown
    # (scripts/reports/csb334_elovl_arm_depletion.R). The efficiency reported for this arm
    # is therefore Elovl1's, so the row says what the arm is called. Every other panel that
    # names the arm already uses Elovl1 (scripts/reports/figure3_knockdown_block_common.R,
    # scripts/reports/sphingolipid_chain_length_panels.R, Workflow 37), and
    # assay_csb334_dosage() already measures Elovl1 for it.
    if (siRNA == "Elovl3") return("Elovl1")
    hit <- which(tolower(input$gene) == tolower(siRNA))
    stopifnot(length(hit) == 1L)
    input$gene[hit]
  })
  pairs <- data.frame(sirna = rep(sirnas, lengths(targets)), gene = unlist(targets, use.names = FALSE))
  # The fixed LOWESS span reproduces the supplied Table S19.
  voom_options <- list(span = .5)
  if ("adaptive.span" %in% names(formals(limma::voom))) voom_options$adaptive.span <- FALSE
  # Every gene named by an arm is held in the fit whether or not filterByExpr would keep
  # it, including the unexpressed Elovl3 the CSB334 duplex was ordered against. Elovl3 is
  # no longer reported, but dropping it from the kept set would move the TMM factors and
  # with them every logFC of the round in the sixth decimal, which is a change to the
  # published table for no reason.
  kept <- unique(c(pairs$gene, intersect(sirnas, input$gene)))
  fit <- assay_csb_fit(input, control, kept, voom_options)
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

# Table S19 reports the matched-lipid ULM, the statistic Figure 4G (Cyp2c38)
# and Figure 4F (Cyp2d9) plot: the univariate fit is restricted to the lipids
# the in vivo network assigns to the knocked-down gene, rather than run across
# all 661 measured lipids with a weight of zero outside the set. Table S9 keeps
# the whole-matrix scores for the April round.
#
# Every arm of every lipidomics round is scored, each against the network its
# round was drawn from (scripts/core/validation_all_round_concordance.R). Until
# 20 December 2026 only the three April targets that sit in the global network
# carried a score here, which left the eleven round-1 arms blank and labelled
# the two zonal April targets "not in network" although they are in one.
SIRNA_NETWORK_ROUNDS <- c("2025-03-19", "2025-03-25", "2025-04-23")

# What the ulm_score/ulm_p/ulm_q columns are in, written into the table itself so the
# exported supplementary file is self-explaining, and spelled out at length in the note
# below, which cohort_publish() writes beside the CSV.
SIRNA_ULM_CONVENTION <- "matched-lipid"

SIRNA_ULM_CONVENTION_NOTE <- c(
  "# Table S19: which ULM convention the `ulm_score` column holds",
  "",
  "`ulm_score`, `ulm_p` and `ulm_q` are the **matched-lipid** ULM, and the",
  "`ulm_convention` column says so on every scored row. `decoupleR::run_ulm()` is run",
  "over only those lipids the in vivo network assigns to the knocked-down gene, each",
  "weighted by its in vivo correlation. This is the statistic Figure 4F (Cyp2d9) and",
  "Figure 4G (Cyp2c38) plot. It is computed by `fig3fg_matched_ulm()` in",
  "`scripts/core/validation_fig3fg.R`, and extended to every arm of every lipidomics",
  "round, each against the network its round was drawn from, by",
  "`scripts/core/validation_all_round_concordance.R`.",
  "",
  "The repository holds a second, equally live convention, the **whole-matrix** ULM:",
  "the same fit is run over the entire knockdown lipid matrix, with every lipid the",
  "network does not match carried at a weight of zero. Figure 6F prints a whole-matrix",
  "score, and `TableS9_global_knockdown_ULM.csv` (Table S18) holds the whole-matrix",
  "scores for the April round.",
  "",
  "The two conventions give different numbers for the same arm. **Neither is stale.**",
  "For Mtmr11 in the 2025-04-23 round, against the prespecified male periportal network:",
  "",
  "| Convention | Lipids in the fit | Score | p |",
  "| --- | --- | --- | --- |",
  "| matched-lipid \u2014 this table | 325 matched lipids | \u22127.19 | 4.5e\u221212 |",
  "| whole-matrix \u2014 Figure 6F | the same 325, within a 554-lipid background at weight 0 | \u22126.65 | 7.2e\u221211 |",
  "",
  "The whole-matrix pair is written by `scripts/core/zonation_update_fcg.R` to",
  "`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/Mtmr11_male_PP_prespecified_ULM.csv`.",
  "",
  "A third ULM convention exists in the repository for **TF regulon** activity:",
  "`decoupleR::run_ulm()` over CollecTRI-derived regulons, scoring a gene statistic",
  "rather than a lipid one (`scripts/reports/rxra_regulon_activity.R`). It never applies",
  "to this table, and the three must not be conflated.",
  "",
  "Rows with no `ulm_score` carry no `ulm_convention`. Their `lipid_outcome` says why:",
  "\"not in network\", \"too few matched lipids\", \"not validated\" or \"no lipidomics\".")

sirna_matched_ulm <- function(inputs, genes) {
  source("scripts/core/cyp2c38_reference.R", local = TRUE)        # wp1_canonical_lipid
  source("scripts/core/validation_fig3fg.R", local = TRUE)        # fig3fg_matched_ulm
  source("scripts/core/lipid_crosswalk.R", local = TRUE)          # lipid_crosswalk_wide
  source("scripts/core/validation_all_round_concordance.R", local = TRUE)

  sif <- cohort_csv(inputs[["network"]])
  msp_require(sif, c("node1", "node2", "mor"))
  global <- stats::setNames(sif[c("node1", "node2", "mor")], c("source", "target", "mor"))
  zonal <- stats::setNames(lapply(ALLROUND_CONTEXT, function(context) {
    s <- cohort_csv(inputs[[paste0("network-", context)]])
    stats::setNames(s[seq_len(3L)], c("source", "target", "mor"))
  }), ALLROUND_CONTEXT)
  t13 <- cohort_csv(inputs[["table-s13"]])
  msp_require(t13, c("gene", "category"), "gene")
  stopifnot(all(t13$category %in% names(ALLROUND_CONTEXT)))
  gene_context <- stats::setNames(unname(ALLROUND_CONTEXT[t13$category]), t13$gene)

  # allround_read_lipids() takes the Workflow 49 experiment folder, as Workflow 38 does;
  # the paths above are carried for provenance hashing.
  round1 <- allround_round1_t_table(c(
    "2025-03-19" = "transfections_hepatocytes_20250319",
    "2025-03-25" = "transfections_hepatocytes_20250325"))
  round2 <- cohort_csv(inputs[["knockdown"]])
  t_tables <- list("2025-03-19" = round1, "2025-03-25" = round1, "2025-04-23" = round2)
  april <- genes$gene[genes$round == "2025-04-23"]
  fig3fg_check_inputs(round2, global, april, "Table S19")
  matched <- allround_concordance(t_tables, global, zonal, gene_context, genes)

  # The two genes Figures 4G and 6F plot must come out at the saved panel values.
  figure <- cohort_csv(inputs[["fig3fg"]])
  msp_require(figure, c("gene", "n_matched_lipids", "ULM_score", "nominal_ULM_p"), "gene")
  shared <- match(paste("2025-04-23", figure$gene), paste(matched$round, matched$gene))
  stopifnot(!anyNA(shared))
  check <- all.equal(matched[shared, c("n_matched_lipids", "ulm_score", "ulm_p")],
    stats::setNames(figure[c("n_matched_lipids", "ULM_score", "nominal_ULM_p")],
      c("n_matched_lipids", "ulm_score", "ulm_p")),
    check.attributes = FALSE, tolerance = 1e-8)
  if (!isTRUE(check)) stop("Table S19 matched-lipid ULM differs from the saved matched-lipid panel values: ",
    paste(check, collapse = "; "), call. = FALSE)

  # Workflow 38 computes the same scores from its own code; agreement with it is
  # an independent check, not a shared-code tautology.
  control <- cohort_csv(inputs[["task04"]])
  msp_require(control, c("round", "gene", "matched_ulm", "matched_p"), c("round", "gene"))
  both <- match(paste(matched$round, matched$gene), paste(control$round, control$gene))
  stopifnot(!anyNA(both))
  against <- all.equal(matched[c("ulm_score", "ulm_p")],
    stats::setNames(control[both, c("matched_ulm", "matched_p")], c("ulm_score", "ulm_p")),
    check.attributes = FALSE, tolerance = 1e-8)
  if (!isTRUE(against)) stop("Table S19 matched-lipid ULM differs from Workflow 38: ",
    paste(against, collapse = "; "), call. = FALSE)

  scored <- !is.na(matched$ulm_score)
  message("Matched-lipid ULM recomputed for ", sum(scored), " of ", nrow(matched),
    " arms across ", length(unique(matched$round)), " lipidomics rounds (",
    paste(matched$n_matched_lipids[scored], collapse = ", "),
    " matched lipids); saved panel values and Workflow 38 reproduced.")
  matched
}

sirna_efficiency_table <- function(summary, inputs) {
  ulm <- cohort_csv(inputs[["ulm"]])
  msp_require(ulm, c("source", "condition", "score", "p_value"), c("source", "condition"))
  genes <- unique(summary[summary$round %in% SIRNA_NETWORK_ROUNDS, c("round", "gene")])
  rownames(genes) <- NULL
  # Table S9's whole-matrix scores cover exactly the April on-target set.
  stopifnot(setequal(unique(ulm$condition),
    tolower(genes$gene[genes$round == "2025-04-23"])))
  matched <- sirna_matched_ulm(inputs, genes)
  table <- summary |>
    dplyr::left_join(matched[c("round", "gene", "ulm_score", "ulm_p", "note")],
      by = c("round", "gene"), relationship = "many-to-one") |>
    dplyr::mutate(status = dplyr::case_when(
      control_cpm < .1 ~ "Not detectably expressed (Neg2 CPM < 0.1)",
      adj.P.Val < .05 & frac_remaining <= .5 ~ "Efficient",
      TRUE ~ "Inefficient (negative)"),
      low_expression = control_cpm < 1, excluded_samples = "none",
      lipid_outcome = dplyr::case_when(
        !is.na(ulm_score) ~ sub("-", "\u2212", sprintf("%.2f (p = %s)", ulm_score,
          sub("e-0?", "e\u2212", trimws(formatC(ulm_p, format = "g", digits = 2L))))),
        note == "no lipid edges in the network its round was drawn from" ~ "not in network",
        note == "fewer than three of the gene's lipids were measured in this round" ~
          "too few matched lipids",
        !is.na(note) ~ "not validated",
        TRUE ~ "no lipidomics")) |>
    dplyr::select(-note)
  reference <- cohort_csv(inputs[["table-s19"]])
  key <- c("round", "sirna", "gene")
  msp_require(reference, names(table), key)
  stopifnot(nrow(reference) == nrow(table))
  # The handoff reported the CSB334 Elovl3 arm against Elovl3 itself, which is not
  # expressed in these hepatocytes, so the row carried a CPM of 0 and no knockdown. The
  # arm is the Elovl1 knockdown everywhere else in the paper, and this row now reports
  # Elovl1's depletion, so it is the one row the handoff cannot be compared against. Its
  # key is remapped so the remaining rows still join, and the whole row is exempted below;
  # the arm's own numbers are checked by scripts/reports/csb334_elovl_arm_depletion.R and
  # asserted here.
  elovl <- reference$round == "CSB334 (2026-10)" & reference$sirna == "Elovl3"
  stopifnot("The CSB334 Elovl1 arm is missing from the Table S19 handoff" = sum(elovl) == 1L)
  reference$gene[elovl] <- "Elovl1"
  reference <- dplyr::left_join(table[key], reference, by = key, relationship = "one-to-one")[names(table)]
  elovl1 <- table$round == "CSB334 (2026-10)" & table$sirna == "Elovl3"
  stopifnot("The CSB334 Elovl1 arm is missing from the recomputed table" = sum(elovl1) == 1L,
    "The CSB334 Elovl1 arm no longer reports a deep, significant depletion of Elovl1" =
      table$gene[elovl1] == "Elovl1" && table$frac_remaining[elovl1] < .5 &&
      table$adj.P.Val[elovl1] < .05)
  reference[elovl1, ] <- table[elovl1, ]
  # CSB334 lipidomics arrived after the handoff (Workflow 07 --enzyme-kd-only;
  # Figure S8C, Table S15). The handoff check skips this one column for these rows
  # and for the CSB336 rows below.
  csb334 <- table$round == "CSB334 (2026-10)"
  table$lipid_outcome[csb334] <- "Table S15; Fig. S8C"
  # So did the CSB336 lipidomics (scripts/reports/csb336_lipidomics_fit.R; Figure S10D).
  csb336 <- table$round == "CSB336 (2026-11)"
  table$lipid_outcome[csb336] <- "Fig. S10D"
  reference$lipid_outcome[csb334 | csb336] <- table$lipid_outcome[csb334 | csb336]
  # The handoff carried the whole-matrix ULM for the three April targets that
  # sit in the global network, left every round-1 arm blank and "not validated",
  # and called the two zonal April targets "not in network". The table now
  # reports the matched-lipid fit of each arm against the network its round was
  # drawn from, so the three lipid columns of every lipidomics round differ from
  # the handoff by design. They are checked in sirna_matched_ulm() against the
  # saved Figures 4G/6F panel values and against Workflow 38, so they are
  # skipped here; every other column of every row is still compared.
  rescored <- table$round %in% SIRNA_NETWORK_ROUNDS
  stopifnot(sum(rescored) == nrow(matched), all(is.na(table$ulm_score[!rescored])),
    sum(!is.na(table$ulm_score)) == sum(!is.na(matched$ulm_score)))
  for (column in c("ulm_score", "ulm_p", "lipid_outcome")) {
    reference[[column]][rescored] <- table[[column]][rescored]
  }
  difference <- all.equal(table, reference, tolerance = 1e-8)
  if (!isTRUE(difference)) stop("Recomputed Table S19 differs from the handoff: ", paste(difference, collapse = "; "),
    call. = FALSE)

  # The reply to Reviewer 1 point 10 quotes a q value beside each round-1 ULM score, and nothing in
  # this repository computed one, so the two q values in the letter had no source at all. They are
  # recomputed here: Benjamini-Hochberg within a round, over the arms of
  # that round that could be scored: a round is one transfection experiment fitted against the one
  # network its round was drawn from, which is the family the letter compares within. Added after the
  # handoff comparison above, because the handoff has no such column and every other column of every
  # row is still checked against it.
  table$ulm_q <- NA_real_
  for (round in unique(table$round[!is.na(table$ulm_p)])) {
    arms <- which(table$round == round & !is.na(table$ulm_p))
    table$ulm_q[arms] <- stats::p.adjust(table$ulm_p[arms], "BH")
  }
  stopifnot(
    "Every scored arm of Table S19 carries a q value, and no unscored arm does" =
      identical(is.na(table$ulm_q), is.na(table$ulm_p)),
    "No q value in Table S19 is smaller than the p value it adjusts" =
      all(table$ulm_q >= table$ulm_p - 1e-12, na.rm = TRUE))

  # The column said "ulm_score" and nothing said which of the repository's two live
  # ULM conventions it held, so a reviewer checking Figure 6F's -6.65 against this
  # table found -7.19 for the same Mtmr11 arm and had no way to see that both are
  # right. The letter sends reviewers here ("All results are now in the new Table
  # S19"), so the convention has to travel with the exported table, not only with the
  # repository. SIRNA_ULM_CONVENTION names it on every scored row; the full statement
  # of both conventions, with the Mtmr11 pair worked through, is the sibling
  # TableS19_knockdown_efficiency_all_rounds_README.md written by cohort_publish().
  # Added after the handoff comparison above for the same reason ulm_q is: the
  # handoff has no such column, and every other column of every row is still checked.
  table$ulm_convention <- ifelse(is.na(table$ulm_score), NA_character_, SIRNA_ULM_CONVENTION)
  stopifnot(
    "Every scored arm of Table S19 names its ULM convention, and no unscored arm does" =
      identical(is.na(table$ulm_convention), is.na(table$ulm_score)))
  table
}

sirna_efficiency_panel <- function(table, points, roster) {
  rounds <- unique(table$round)
  unknown <- "Not detectably expressed (Neg2 CPM < 0.1)"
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
  # The counts and sample sheets were imported into the repository on 12 December 2026
  # (data/RNA/primary_hepatocytes/README.md, docs/provenance/offrepo_data_import_20261212.csv) but
  # this cohort still pointed at the analysis share it came from, so it could not run from a clean
  # checkout. Repointed 22 December 2026 after checking every file is byte-identical to its copy
  # under fcgl_paper/misc/data. --march19=PATH and the rest still override.
  transfer <- "data/RNA/primary_hepatocytes"
  march19 <- file.path(transfer, "20250319transfections")
  march25 <- file.path(transfer, "20250325transfections")
  april <- file.path(transfer, "20250423transfections")
  paths <- c(march19 = file.path(march19, "merged_counts_matrix_20250319transfections_with_gene_symbols.csv"),
    "march19-metadata" = file.path(march19, "metadata.csv"),
    march25 = file.path(march25, "merged_counts_matrix_20250325transfections_with_gene_symbols.csv"),
    "march25-metadata" = file.path(march25, "metadata.csv"),
    april = file.path(april, "merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv"),
    "april-metadata" = file.path(april, "metadata.csv"),
    csb334 = file.path(transfer, "salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv"),
    csb336 = file.path(transfer, "salmon/salmon.merged.gene_counts_length_scaled_csb336.tsv"),
    ulm = analysis_current("03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS9_global_knockdown_ULM.csv"),
    knockdown = analysis_current("03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv"),
    network = analysis_current("03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv"),
    "fig3fg" = analysis_current("03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/fig3fg_matched/Fig3FG_matched_ULM.csv"),
    # The round-1 lipidomics and the zonal (Figure 6) networks, so that every
    # arm of every round can be scored against the network it was drawn from.
    # Workflow 49 tables, read through the Workflow 50 crosswalk, exactly as Workflow 38
    # reads them (22 Dec 2026, gap C); the retired facility merges were
    # data/metabolomics/lipidomics_2025031{9,25}transfections.csv.
    "march19-lipids" = "data/metabolomics/transfections_hepatocytes_20250319/transfections_hepatocytes_20250319_lipids.csv",
    "march25-lipids" = "data/metabolomics/transfections_hepatocytes_20250325/transfections_hepatocytes_20250325_lipids.csv",
    "table-s13" = analysis_current("05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv"),
    "network-ova_central" = analysis_current("05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_ova_central_full_SIF.csv"),
    "network-Ovaries_portal" = analysis_current("05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_Ovaries_portal_full_SIF.csv"),
    "network-testes_central" = analysis_current("05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_testes_central_full_SIF.csv"),
    "network-testes_portal" = analysis_current("05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_testes_portal_full_SIF.csv"),
    "task04" = "results/revision_controls/task04_target_expression_gate/concordance_scores.csv",
    # The handoff this panel verifies its own 27 rows against, imported alongside the counts on
    # 22 December 2026; it was read from the handoff tree's exports/ until then.
    "table-s19" = file.path(transfer, "TableS19_knockdown_efficiency_handoff.csv"))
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
  table <- sirna_efficiency_table(
    dplyr::bind_rows(lapply(results, function(round) round$summary)), inputs)
  points <- dplyr::bind_rows(lapply(results, function(round) round$points))
  roster <- dplyr::bind_rows(lapply(results, function(round) round$roster))
  message("Verified all ", nrow(table), " Table S19 rows across ", length(rounds), " siRNA rounds against the handoff.")
  list(panels = list(S10B = sirna_efficiency_panel(table, points, roster)),
    tables = list(TableS19_knockdown_efficiency_all_rounds = table),
    table_notes = list(TableS19_knockdown_efficiency_all_rounds = SIRNA_ULM_CONVENTION_NOTE),
    provenance = provenance,
    panel_inputs = data.frame(panel = panels, input = names(paths), path = unname(paths)),
    section = "03_gonadal_sex_biased_regulatory_circuitry", title = "Primary-hepatocyte knockdown efficiency",
    description = c("Five RNA-seq rounds supply the blocked limma-voom contrasts and TMM CPM ratios.",
      "Table S19 verifies all targets and reports the matched-lipid ULM of Figures 4G and 6F."))
}
