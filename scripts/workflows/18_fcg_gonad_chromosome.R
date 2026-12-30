#!/usr/bin/env Rscript
# Revised Figures S1G and S4A and Table S4.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
suppressPackageStartupMessages(source("scripts/core/data_loading.R"))
source("scripts/reports/manuscript_panel_io.R")

factorial_input_paths <- c(
  overview = "data/Suppl_Table_1_OverviewData.xlsx",
  metadata = "data/RNA/meta_data_df.csv",
  lipids = "../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv",
  stats::setNames(file.path("data/RNA", sprintf("scaled_RNA_%d.csv", 1:3)), paste0("rna", 1:3)))

factorial_fcg_inputs <- function() {
  paths <- factorial_input_paths
  lipid <- load_lipidomic_data(paths[["lipids"]], verbose = FALSE)
  lipid_meta <- load_metadata(paths[["overview"]], verbose = FALSE)
  rna <- load_rna_data(dirname(paths[["rna1"]]), verbose = FALSE)
  rna_meta <- load_metadata(paths[["overview"]], paths[["metadata"]], verbose = FALSE)
  rna_meta <- dplyr::filter(rna_meta, cell_type == "Hepatocytes")
  mouse <- gsub("-", "_", rna_meta$sample_name)
  stopifnot(!anyNA(mouse), !anyDuplicated(mouse), !anyDuplicated(lipid_meta$sample),
    !anyDuplicated(colnames(lipid)), !anyDuplicated(colnames(rna)),
    all(mouse %in% colnames(lipid)), all(rna_meta$sample %in% colnames(rna)))
  matched <- match(mouse, lipid_meta$sample)
  stopifnot(!anyNA(matched), all(rna_meta$group == lipid_meta$group[matched]),
    all(rna_meta$gonadal_type == lipid_meta$gonadal_type[matched]),
    all(rna_meta$allosome_type == lipid_meta$allosome_type[matched]))
  samples <- data.frame(mouse_id = mouse, rna_sample_id = rna_meta$sample,
    lipid_sample_id = lipid_meta$sample[matched], group = rna_meta$group,
    gonad = factor(rna_meta$gonadal_type, levels = c("Ovaries", "Testes")),
    chromosome = factor(rna_meta$allosome_type, levels = c("XX", "XY")))
  stopifnot(!anyNA(samples), !anyDuplicated(samples$rna_sample_id),
    all(samples$group == paste0(samples$chromosome, substr(samples$gonad, 1L, 1L))))
  lipid <- as.matrix(lipid[, samples$lipid_sample_id, drop = FALSE])
  rna <- as.matrix(rna[, samples$rna_sample_id, drop = FALSE])
  stopifnot(identical(colnames(lipid), samples$lipid_sample_id),
    identical(colnames(rna), samples$rna_sample_id))
  colnames(lipid) <- colnames(rna) <- samples$mouse_id
  list(samples = samples, lipid_species = lipid, hepatocyte_genes = rna)
}

fit_gonad_chromosome <- function(values, samples, assay, effect_unit) {
  stopifnot(is.matrix(values), is.numeric(values), all(is.finite(values)),
    length(rownames(values)) == nrow(values), !anyDuplicated(rownames(values)),
    identical(colnames(values), samples$mouse_id))
  message(assay, ": ", nrow(values), " features × ", ncol(values), " mice (",
    paste(utils::head(colnames(values), 4L), collapse = ", "), ", …)")
  design <- stats::model.matrix(~ gonad * chromosome, data = samples,
    contrasts.arg = list(gonad = stats::contr.sum, chromosome = stats::contr.sum))
  stopifnot(qr(design)$rank == 4L, identical(colnames(design),
    c("(Intercept)", "gonad1", "chromosome1", "gonad1:chromosome1")))
  fit <- limma::eBayes(limma::lmFit(values, design))
  terms <- c("gonad", "chromosome", "interaction", "gonad_within_XX", "gonad_within_XY")

  # Refit the same model as four cell means to verify signs, moderation and
  # equal weighting across the other factor, even with unequal cell sizes.
  group <- factor(samples$group, levels = c("XXO", "XXT", "XYO", "XYT"))
  stopifnot(!anyNA(group), all(table(group) > 0L))
  cells <- stats::model.matrix(~ 0 + group)
  colnames(cells) <- levels(group)
  contrasts <- limma::makeContrasts(
    gonad = ((XXT - XXO) + (XYT - XYO)) / 2,
    chromosome = ((XYO - XXO) + (XYT - XXT)) / 2,
    interaction = (XYT - XYO) - (XXT - XXO),
    gonad_within_XX = XXT - XXO, gonad_within_XY = XYT - XYO, levels = cells)
  check <- limma::eBayes(limma::contrasts.fit(limma::lmFit(values, cells), contrasts))
  equal_values <- function(x, y) isTRUE(all.equal(unname(x), unname(y), tolerance = 1e-10))
  estimate <- check$coefficients
  moderated_t <- check$t
  probability <- check$p.value
  estimate[, 1:3] <- sweep(fit$coefficients[, 2:4], 2, c(-2, -2, 4), "*")
  moderated_t[, 1:3] <- sweep(fit$t[, 2:4], 2, c(-1, -1, 1), "*")
  probability[, 1:3] <- fit$p.value[, 2:4]
  stopifnot(equal_values(estimate, check$coefficients),
    equal_values(moderated_t, check$t), equal_values(probability, check$p.value),
    equal_values(fit$df.total, check$df.total), length(unique(fit$df.total)) == 1L,
    identical(colnames(estimate), terms))

  table <- data.frame(assay = assay, feature_id = rownames(values), effect_unit = effect_unit,
    mean_abundance = rowMeans(values), residual_sd = fit$sigma, moderated_df = fit$df.total, row.names = NULL)
  # Keep the sum-coded statistics for the three factorial terms.
  for (term in terms) {
    table[[paste0("effect_", term)]] <- estimate[, term]
    table[[paste0("t_", term)]] <- moderated_t[, term]
    table[[paste0("p_", term)]] <- probability[, term]
    table[[paste0("q_", term)]] <- stats::p.adjust(probability[, term], method = "BH")
  }
  summary <- do.call(rbind, lapply(terms, function(term) {
    t <- table[[paste0("t_", term)]]
    p <- table[[paste0("p_", term)]]
    q <- table[[paste0("q_", term)]]
    data.frame(assay = assay, term = term, features = length(t), mice = ncol(values),
      n_p_lt_05 = sum(p < .05), percent_p_lt_05 = 100 * mean(p < .05), n_q_lt_05 = sum(q < .05),
      max_abs_t = max(abs(t)), max_abs_t_feature = table$feature_id[which.max(abs(t))], min_q = min(q))
  }))
  correlations <- do.call(rbind, lapply(list(all_tested = rep(TRUE, nrow(table)),
    gonad_q_lt_05 = table$q_gonad < .05), function(keep) {
      data.frame(assay = assay, features = sum(keep),
        pearson_r_effect = stats::cor(table$effect_gonad_within_XX[keep], table$effect_gonad_within_XY[keep]),
        pearson_r_moderated_t = stats::cor(table$t_gonad_within_XX[keep], table$t_gonad_within_XY[keep]))
    }))
  correlations <- data.frame(selection = rownames(correlations), correlations, row.names = NULL)
  list(table = table, summary = summary, correlations = correlations)
}

factorial_panel <- function(result, rna = FALSE) {
  stats <- result$table
  gonad <- get_color_palette("gonadal")
  colour <- c(negative = unname(gonad["Ovaries"]), positive = unname(gonad["Testes"]), other = "grey70")
  cutoff <- stats::qt(.975, stats$moderated_df[[1L]])
  scatter <- function(term, title, ylabel, pseudo_log = FALSE) {
    d <- data.frame(feature_id = stats$feature_id, x = stats$t_gonad, y = stats[[paste0("t_", term)]],
      p = stats[[paste0("p_", term)]])
    d$direction <- ifelse(d$p >= .05, "other", ifelse(d$y < 0, "negative", "positive"))
    d <- d[order(d$direction != "other"), ]
    s <- result$summary[result$summary$term == term, ]
    plot <- ggplot2::ggplot(d, ggplot2::aes(x, y)) +
      ggplot2::geom_hline(yintercept = c(-cutoff, cutoff), linetype = "dashed", linewidth = .24, colour = "grey40") +
      ggplot2::geom_point(ggplot2::aes(colour = direction), size = if (rna) .56 else .75, stroke = 0) +
      ggplot2::scale_colour_manual(values = colour, guide = "none") +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = .06)) +
      ggplot2::labs(title = title, x = "Gonadal t (testes vs ovaries)", y = ylabel,
        subtitle = sprintf("Nominal p < 0.05  %s (%0.1f%%)\nBH q < 0.05  %s",
          scales::comma(s$n_p_lt_05), s$percent_p_lt_05, scales::comma(s$n_q_lt_05))) +
      msp_theme() +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 8),
        plot.subtitle = ggplot2::element_text(size = 7), plot.title.position = "plot")
    if (pseudo_log) {
      labels <- d[d$feature_id %in% c("Xist", "Uty", "Eif2s3y", "Kdm5d", "Ddx3y"), ]
      plot <- plot +
        ggplot2::scale_y_continuous(transform = scales::transform_pseudo_log(sigma = 1, base = 10),
          breaks = c(-100, -10, 0, 10, 100), expand = ggplot2::expansion(mult = .17)) +
        msp_labels(labels, ggplot2::aes(label = feature_id, colour = direction), italic = TRUE)
    } else {
      # Display both nominal thresholds, including when all points on one side fall inside them.
      plot <- plot + ggplot2::expand_limits(y = c(-cutoff, cutoff))
    }
    plot
  }
  patchwork::wrap_plots(
    scatter("chromosome", "Chromosome main effect", if (rna) "Chromosome t (XY vs XX), pseudo-log" else "Chromosome t (XY vs XX)", rna),
    scatter("interaction", "Gonad × chromosome", "Gonad × chromosome interaction t"),
    ncol = 2)
}

run_fcg_gonad_chromosome <- function(args = commandArgs(TRUE)) {
  usage <- "Rscript scripts/workflows/18_fcg_gonad_chromosome.R --output=FRESH_DIR | --validate-only"
  if (identical(args, "--help")) return(cat(usage, "\n"))
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args))) stop(usage, call. = FALSE)
  if (!validate) {
    output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
    if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  }
  provenance <- analysis_provenance(factorial_input_paths)
  inputs <- factorial_fcg_inputs()
  lipid <- fit_gonad_chromosome(inputs$lipid_species, inputs$samples, "lipid_species", "log2 intensity")
  rna <- fit_gonad_chromosome(inputs$hepatocyte_genes, inputs$samples, "hepatocyte_genes", "scaled expression")
  print(table(inputs$samples$group))
  print(rbind(lipid$summary, rna$summary), row.names = FALSE)
  print(rbind(lipid$correlations, rna$correlations), row.names = FALSE)
  if (validate) return(invisible(NULL))

  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(paste0(".", basename(output), "-"), tmpdir = dirname(output))
  dir.create(staging)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  panels <- c(S1G = "01_gonadal_sex_and_hepatic_lipid_homeostasis",
    S4A = "02_gonadal_sex_and_hepatocyte_gene_expression")
  for (panel in names(panels)) dir.create(file.path(staging, panels[[panel]], "panels"), recursive = TRUE)
  stems <- file.path(staging, panels, "panels", paste0("Figure", names(panels)))
  # 113 mm: Figure S1G shares its row with S1F.
  manuscript_panel_graphics(factorial_panel(lipid), stems[[1L]], 113, 74)
  manuscript_panel_graphics(factorial_panel(rna, rna = TRUE), stems[[2L]], 148, 76)
  dir.create(file.path(staging, "supplementary_tables"))
  tables <- list("supplementary_tables/TableS4" = rbind(lipid$table, rna$table),
    "supplementary_tables/TableS4_summary" = rbind(lipid$summary, rna$summary),
    "supplementary_tables/TableS4_within_chromosome_concordance" = rbind(lipid$correlations, rna$correlations),
    samples = inputs$samples, input_sha256 = analysis_portable_manifest(provenance))
  for (name in names(tables)) {
    utils::write.csv(tables[[name]], file.path(staging, paste0(name, ".csv")), row.names = FALSE, na = "")
  }
  writeLines(c("# FCG gonad × chromosome", "",
    sprintf("- Figure %s: `%s/panels/Figure%s.pdf` in the run folder, `results/figure_panels/Figure%s/Figure%s.pdf` in the repository",
      names(panels), panels, names(panels), sub("[A-Z]$", "", names(panels)), names(panels)),
    "- [Table S4](supplementary_tables/TableS4.csv), [summary](supplementary_tables/TableS4_summary.csv), [within-chromosome concordance](supplementary_tables/TableS4_within_chromosome_concordance.csv)",
    "- [Matched mouse roster](samples.csv) and [input file hashes](input_sha256.csv)", "",
    "Workflow 18 builds on the input preparation from Workflows 02 and 03. See docs/workflow_plans/18_fcg_gonad_chromosome.md.",
    "The hepatocyte result reproduces the original unfiltered scaled-expression fit. The 14,245-gene fit described in the draft has no matching supplied inputs or filter specification.",
    "Per-assay effect units are log2 lipid intensity and scaled expression. BH is applied separately to each term within each assay.",
    "The concordance table reports Pearson r across the two within-chromosome effects and across their moderated t-statistics."),
    file.path(staging, "README.md"), useBytes = TRUE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "sessionInfo.txt"))
  if (file.exists(output) || !file.rename(staging, output)) stop("Could not publish to fresh directory: ", output)
  message("Wrote Figures S1G and S4A and Table S4 to ", output)
}

if (sys.nframe() == 0L) run_fcg_gonad_chromosome()
