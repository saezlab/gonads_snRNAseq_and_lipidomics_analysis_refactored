#!/usr/bin/env Rscript
# Workflow 41 - Internal-standard renormalisation (revision control, Task 7).
#
# A reviewer asks whether the lipid conclusions survive renormalising each sample to its spiked internal
# standards (EquiSPLASH / SPLASH LIPIDOMIX) instead of the facility pipeline's own normalisation.
#
# The plan, the normalisation arms, the endpoints and the decision rule were fixed in
# docs/workflow_plans/41_internal_standard_renormalisation.md BEFORE any result here was printed, and no
# threshold in that file was revised afterwards.
#
# The headline fact of the inventory: the FCG export carries no internal-standard rows in any tracked
# repository file, so the Figure 1D class-level ULM cannot be renormalised. Nothing is substituted for the
# missing standards. The identical class-level ULM is instead run, under both normalisations, in the six
# cohorts that do carry standards.
#
# Usage: Rscript scripts/workflows/41_internal_standard_renormalisation.R [--quick]
#   --quick skips the leave-one-standard-out and bootstrap sensitivities.

if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
for (p in c("limma", "decoupleR", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing package: ", p)
}
source("scripts/core/lipid_classes.R")
source("scripts/core/cyp2c38_reference.R")
source("scripts/reports/manuscript_panel_io.R")

ARGS <- commandArgs(trailingOnly = TRUE)
QUICK <- "--quick" %in% ARGS
OUT <- "results/revision_controls/task07_internal_standard"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SEED <- 20261219L
BOOT <- 2000L

# Exclusions, exactly as the repository's own intake code defines them.
EXCLUDED_CLASSES <- c("BA", "DGGA", "HBMP", "LPE-N", "NATau", "PEtOH", "PMeOH", "SL", "CAR", "SPB", "VAE")
EXCLUDED_ONTOLOGY <- c("ASM", "Cer_EOS", "Cer_EODS")
IS_PREFIX <- "^IS[: ]"
ISO_PATTERN <- "\\([dD][0-9]+\\)|\\b[0-9]+[Cc]\\b"
# Longest first, so that HexCer is not read as Cer.
IS_CLASS_VOCAB <- c("HexCer", "LPC", "LPE", "LPG", "LPI", "LPS", "Cer", "SM", "PC", "PE", "PG", "PI", "PS",
                    "DG", "TG", "MG", "CE")

say <- function(...) cat(..., "\n", sep = "")
STAT <- new.env(parent = emptyenv()); STAT$rows <- list()
record <- function(cohort, contrast, comparison, endpoint, scope, estimate,
                   ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_, n = NA_integer_, note = "") {
  STAT$rows[[length(STAT$rows) + 1L]] <- data.frame(
    cohort = cohort, contrast = contrast, comparison = comparison, endpoint = endpoint, scope = scope,
    estimate = estimate, ci_low = ci_low, ci_high = ci_high, p_value = p_value,
    n = as.integer(n), note = note, stringsAsFactors = FALSE)
  invisible(NULL)
}

# ------------------------------------------------------------------ readers

# MS-DIAL .txt export: four preamble rows (Class, File type, Injection order, Batch ID), then the header.
tis_read_txt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  # Some facility exports quote every field, the header and class rows included; others quote
  # nothing. Detect which convention this file uses and read it on its own terms.
  header <- which(startsWith(lines, "Alignment ID") | startsWith(lines, "\"Alignment ID"))[1L]
  if (is.na(header)) stop("No Alignment ID header in ", path)
  quoted <- startsWith(lines[header], "\"")
  class_row <- trimws(strsplit(lines[1L], "\t", fixed = TRUE)[[1L]])
  if (quoted) class_row <- sub('^"', "", sub('"$', "", class_row))
  table <- utils::read.delim(text = paste(lines[header:length(lines)], collapse = "\n"),
                             check.names = FALSE, stringsAsFactors = FALSE,
                             quote = if (quoted) "\"" else "",
                             na.strings = character(0), colClasses = "character")
  class_row <- c(class_row, rep("", max(0L, ncol(table) - length(class_row))))[seq_len(ncol(table))]
  list(table = table, class_row = class_row)
}

tis_numeric <- function(df, columns) {
  m <- vapply(columns, function(k) as.numeric(df[[k]]), numeric(nrow(df)))
  m <- matrix(m, nrow = nrow(df), dimnames = list(NULL, columns))
  m
}

tis_mode_of_adduct <- function(adduct) {
  a <- trimws(adduct)
  ifelse(grepl("\\+$", a), "pos", ifelse(grepl("-$", a), "neg", NA_character_))
}

tis_is_class <- function(name) {
  stripped <- sub(IS_PREFIX, "", name)
  vapply(stripped, function(s) {
    hit <- IS_CLASS_VOCAB[vapply(IS_CLASS_VOCAB, function(k) grepl(paste0("\\b", k, "\\b"), s), logical(1))]
    if (length(hit)) hit[1L] else NA_character_
  }, character(1), USE.NAMES = FALSE)
}

# ------------------------------------------------------- feature-level ledger

# One ledger builder for both file shapes. `fcg_recipe = TRUE` adds the two steps that
# sorted_lipidomics_clean.py uses for stacked two-mode exports (replicate ions collapsed to the higher
# pooled-QC ion, acyl-sphingolipid ontologies dropped); the merged .csv cohorts use their own intake rule,
# which has neither.
tis_build <- function(annotation, values, avg_qc, qc_cv, fcg_recipe) {
  name <- annotation[["Metabolite name"]]
  canonical <- wp1_canonical_lipid(name)
  ledger <- data.frame(
    metabolite_name = name, canonical = canonical, lipid_class = harmonised_lipid_class(canonical),
    ontology = annotation[["Ontology"]], adduct = annotation[["Adduct type"]],
    ion_mode = annotation[["ion_mode"]], avg_qc = avg_qc, qc_cv_percent = qc_cv,
    stringsAsFactors = FALSE)
  ledger$fate <- ""
  is_std <- grepl(IS_PREFIX, name) | ledger$ontology == "IS"
  ledger$fate[is_std] <- "internal_standard"
  ledger$fate[ledger$fate == "" & grepl(ISO_PATTERN, name)] <- "isotope_labelled"
  if (fcg_recipe) {
    open <- which(ledger$fate == "")
    by <- open[order(ledger$metabolite_name[open], -ledger$avg_qc[open])]
    ledger$fate[by[duplicated(ledger$metabolite_name[by])]] <- "replicate_ion_lower_QC"
  }
  ledger$fate[ledger$fate == "" & ledger$lipid_class %in% EXCLUDED_CLASSES] <- "excluded_class"
  if (fcg_recipe) {
    ledger$fate[ledger$fate == "" & ledger$ontology %in% EXCLUDED_ONTOLOGY] <- "excluded_acyl_sphingolipid"
    open <- which(ledger$fate == "")
    by <- open[order(ledger$canonical[open], -ledger$avg_qc[open])]
    ledger$fate[by[duplicated(ledger$canonical[by])]] <- "canonical_collision_lower_QC"
  }
  ledger$fate[ledger$fate == ""] <- "kept"
  keep <- ledger$fate == "kept"
  if (anyDuplicated(ledger$canonical[keep])) stop("Retained canonical lipid names are not unique.")
  primary <- values[keep, , drop = FALSE]
  rownames(primary) <- ledger$canonical[keep]
  standards <- values[is_std, , drop = FALSE]
  rownames(standards) <- make.unique(paste0(ledger$metabolite_name[is_std], " [", ledger$adduct[is_std], "]"))
  list(ledger = ledger, primary = primary, standards = standards,
       feature_mode = ledger$ion_mode[keep], feature_class = ledger$lipid_class[keep],
       feature_qc_cv = ledger$qc_cv_percent[keep],
       standard_mode = ledger$ion_mode[is_std], standard_class = tis_is_class(ledger$metabolite_name[is_std]),
       standard_qc_cv = ledger$qc_cv_percent[is_std])
}

# A merged pos+neg .csv export (CF453, Cyp2c38 KO, GDX). Ion mode comes from the adduct polarity.
tis_cohort_csv <- function(path, sample_pattern) {
  raw <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
  samples <- grep(sample_pattern, names(raw), value = TRUE)
  qc_columns <- grep("^QC[0-9]+$", names(raw), value = TRUE)
  if (!length(samples) || !length(qc_columns)) stop("No samples or QC columns in ", path)
  annotation <- raw[, c("Metabolite name", "Ontology", "Adduct type"), drop = FALSE]
  annotation$ion_mode <- tis_mode_of_adduct(raw[["Adduct type"]])
  qc <- tis_numeric(raw, qc_columns)
  built <- tis_build(annotation, tis_numeric(raw, samples), rowMeans(qc),
                     100 * apply(qc, 1L, stats::sd) / rowMeans(qc), fcg_recipe = FALSE)
  built$samples <- samples
  built
}

# One mode folder of a facility run. `root` may carry a %s that the mode fills (the XO export).
tis_mode_dir <- function(root, mode) if (grepl("%s", root, fixed = TRUE)) sprintf(root, mode) else file.path(root, mode)

tis_cohort_txt <- function(root, variant_file, modes = c("neg", "pos")) {
  parts <- lapply(modes, function(mode) {
    read <- tis_read_txt(file.path(tis_mode_dir(root, mode), variant_file))
    # Blank injections appear only in the RawData exports and in a different order per mode; they are
    # neither biological samples nor pooled QCs.
    labelled <- read$class_row != "" & read$class_row != "Class" & !startsWith(read$class_row, "Blank")
    samples <- names(read$table)[labelled & read$class_row != "QC"]
    qc_columns <- names(read$table)[labelled & read$class_row == "QC"]
    if (!length(samples) || !length(qc_columns)) stop("No samples or QC injections in ", root, "/", mode)
    annotation <- read$table[, c("Metabolite name", "Ontology", "Adduct type"), drop = FALSE]
    annotation$ion_mode <- mode
    qc <- tis_numeric(read$table, qc_columns)
    list(annotation = annotation, values = tis_numeric(read$table, samples),
         avg_qc = rowMeans(qc), qc_cv = 100 * apply(qc, 1L, stats::sd) / rowMeans(qc),
         samples = samples, group = read$class_row[match(samples, names(read$table))])
  })
  names(parts) <- modes
  samples <- parts[[1L]]$samples
  group <- parts[[1L]]$group
  for (mode in modes) {
    if (!identical(parts[[mode]]$samples, samples) || !identical(parts[[mode]]$group, group)) {
      stop("Positive and negative mode disagree on the sample roster in ", root)
    }
  }
  built <- tis_build(do.call(rbind, lapply(parts, `[[`, "annotation")),
                     do.call(rbind, lapply(parts, `[[`, "values")),
                     unlist(lapply(parts, `[[`, "avg_qc"), use.names = FALSE),
                     unlist(lapply(parts, `[[`, "qc_cv"), use.names = FALSE), fcg_recipe = TRUE)
  built$samples <- samples
  built$group <- group
  built
}

# ------------------------------------------------------------- normalisation

# Per-sample, per-mode internal-standard offsets on the log2 scale, centred to mean zero so the matrix keeps
# its scale. Returns a named list; offsets[[mode]] is one value per sample.
tis_offsets <- function(standards_log, standard_mode, scope = "mode", drop = integer(0)) {
  use <- setdiff(seq_len(nrow(standards_log)), drop)
  groups <- if (scope == "mode") split(use, standard_mode[use]) else list(all = use)
  lapply(groups, function(rows) {
    value <- apply(standards_log[rows, , drop = FALSE], 2L, stats::median)
    value - mean(value)
  })
}

tis_apply_offsets <- function(y, feature_mode, offsets) {
  out <- y
  for (mode in names(offsets)) {
    rows <- if (identical(names(offsets), "all")) seq_len(nrow(y)) else which(feature_mode == mode)
    if (!length(rows)) next
    out[rows, ] <- sweep(y[rows, , drop = FALSE], 2L, offsets[[mode]], "-")
  }
  out
}

# ---------------------------------------------------------------- the models

tis_fit <- function(y, group, contrast_expressions, trend = TRUE, robust = TRUE) {
  g <- factor(group, levels = unique(group))
  design <- stats::model.matrix(~ 0 + g)
  colnames(design) <- make.names(levels(g))
  fit <- limma::lmFit(y, design)
  cm <- limma::makeContrasts(contrasts = unname(contrast_expressions), levels = design)
  colnames(cm) <- names(contrast_expressions)
  limma::eBayes(limma::contrasts.fit(fit, cm), trend = trend, robust = robust)
}

tis_tables <- function(fit) {
  stats::setNames(lapply(colnames(fit$coefficients), function(ct)
    limma::topTable(fit, coef = ct, number = Inf, sort.by = "none", adjust.method = "BH")),
    colnames(fit$coefficients))
}

tis_ulm <- function(t_vector, classes, label) {
  mat <- matrix(t_vector, ncol = 1L, dimnames = list(names(t_vector), label))
  net <- data.frame(source = classes, target = names(t_vector), mor = 1, stringsAsFactors = FALSE)
  net <- net[!is.na(net$source), , drop = FALSE]
  d <- as.data.frame(decoupleR::run_ulm(mat = mat, network = net, minsize = lipid_class_min_species))
  d$q_value <- stats::p.adjust(d$p_value, "BH")
  d[order(d$source), c("source", "score", "p_value", "q_value")]
}

# ----------------------------------------------------------------- endpoints

fisher_ci <- function(r, n) {
  if (!is.finite(r) || n < 4L || abs(r) >= 1) return(c(NA_real_, NA_real_))
  tanh(atanh(r) + c(-1, 1) * stats::qnorm(.975) / sqrt(n - 3))
}

spearman_boot_ci <- function(x, y, draws = BOOT, seed = SEED) {
  if (QUICK) return(c(NA_real_, NA_real_))
  set.seed(seed)
  n <- length(x)
  value <- replicate(draws, {
    i <- sample.int(n, n, replace = TRUE)
    suppressWarnings(stats::cor(x[i], y[i], method = "spearman"))
  })
  unname(stats::quantile(value, c(.025, .975), na.rm = TRUE))
}

# The only route by which a per-sample normalisation can move a contrast: the group difference in offsets.
tis_offset_shift <- function(offset, group, contrast_expressions) {
  g <- factor(group, levels = unique(group))
  X <- stats::model.matrix(~ 0 + g); colnames(X) <- make.names(levels(g))
  cm <- limma::makeContrasts(contrasts = unname(contrast_expressions), levels = X)
  colnames(cm) <- names(contrast_expressions)
  model <- stats::lm(offset ~ 0 + X)
  beta <- stats::setNames(stats::coef(model), colnames(X))
  residual_df <- length(offset) - ncol(X)
  sigma2 <- sum(stats::residuals(model)^2) / residual_df
  xtx <- solve(crossprod(X))
  do.call(rbind, lapply(colnames(cm), function(ct) {
    k <- cm[, ct]
    est <- sum(k * beta)
    se <- sqrt(sigma2 * as.numeric(t(k) %*% xtx %*% k))
    data.frame(contrast = ct, estimate = -est,
               ci_low = -est - stats::qt(.975, residual_df) * se,
               ci_high = -est + stats::qt(.975, residual_df) * se,
               p_value = 2 * stats::pt(-abs(est / se), residual_df), stringsAsFactors = FALSE)
  }))
}

# ------------------------------------------------------------- cohort driver

ULM_SCORES <- list(); SPECIES <- list(); OFFSETS <- list(); STANDARD_QC <- list()

tis_compare <- function(cohort, label_a, label_b, tables_a, tables_b, classes) {
  comparison <- paste(label_b, "vs", label_a)
  for (ct in names(tables_a)) {
    a <- tables_a[[ct]]
    b <- tables_b[[ct]][rownames(a), , drop = FALSE]
    n <- nrow(a)
    # Prediction (i) of the plan: the logFC difference must be one constant for every lipid.
    delta <- b$logFC - a$logFC
    record(cohort, ct, comparison, "logfc_shift_is_constant", "all lipids",
           max(abs(delta - stats::median(delta))), n = n,
           note = "max |per-lipid shift - median shift|; a per-sample normalisation predicts 0")
    record(cohort, ct, comparison, "logfc_common_shift_log2", "all lipids", stats::median(delta), n = n,
           note = "the common log2 offset this renormalisation adds to the contrast")
    rp <- stats::cor(a$t, b$t); ci <- fisher_ci(rp, n)
    record(cohort, ct, comparison, "species_t_pearson_r", "all lipids", rp, ci[1], ci[2], n = n)
    rs <- suppressWarnings(stats::cor(a$t, b$t, method = "spearman"))
    cis <- spearman_boot_ci(a$t, b$t)
    record(cohort, ct, comparison, "species_t_spearman_rho", "all lipids", rs, cis[1], cis[2], n = n,
           note = if (QUICK) "interval skipped (--quick)" else paste0(BOOT, " bootstrap draws, seed ", SEED))
    sig_a <- a$adj.P.Val < .05; sig_b <- b$adj.P.Val < .05
    record(cohort, ct, comparison, "significant_lipids", label_a, sum(sig_a), n = n)
    record(cohort, ct, comparison, "significant_lipids", label_b, sum(sig_b), n = n)
    if (any(sig_a)) {
      record(cohort, ct, comparison, "sign_kept_among_significant", label_a,
             mean(sign(a$logFC[sig_a]) == sign(b$logFC[sig_a])), n = sum(sig_a))
      record(cohort, ct, comparison, "still_significant_same_sign", label_a,
             mean(sig_b[sig_a] & sign(a$logFC[sig_a]) == sign(b$logFC[sig_a])), n = sum(sig_a))
    }
    record(cohort, ct, comparison, "newly_significant_lipids", label_b, sum(sig_b & !sig_a), n = n)
    ua <- tis_ulm(stats::setNames(a$t, rownames(a)), classes, ct)
    ub <- tis_ulm(stats::setNames(b$t, rownames(b)), classes, ct)
    ub <- ub[match(ua$source, ub$source), , drop = FALSE]
    ULM_SCORES[[length(ULM_SCORES) + 1L]] <<- data.frame(
      cohort = cohort, contrast = ct, comparison = comparison, lipid_class = ua$source,
      score_a = ua$score, q_a = ua$q_value, score_b = ub$score, q_b = ub$q_value, stringsAsFactors = FALSE)
    r <- stats::cor(ua$score, ub$score); ci <- fisher_ci(r, nrow(ua))
    record(cohort, ct, comparison, "class_ulm_pearson_r", "classes", r, ci[1], ci[2], n = nrow(ua),
           note = "P1: survives if >= 0.90")
    sig <- ua$q_value < .05
    record(cohort, ct, comparison, "class_ulm_sign_kept", "classes q<0.05 in pipeline",
           if (any(sig)) mean(sign(ua$score[sig]) == sign(ub$score[sig])) else NA_real_, n = sum(sig),
           note = "P2: survives if 1")
    record(cohort, ct, comparison, "class_ulm_opposite_sign_new_significant", "classes",
           sum(ub$q_value < .05 & sign(ub$score) != sign(ua$score)), n = nrow(ua), note = "P3: survives if 0")
    record(cohort, ct, comparison, "class_ulm_max_abs_score_change", "classes",
           max(abs(ub$score - ua$score)), n = nrow(ua))
  }
  invisible(NULL)
}

tis_run_cohort <- function(cohort, built, group, contrast_expressions, trend = TRUE, robust = TRUE,
                           feature_filter = NULL, reproduction = NULL, extra_variants = list()) {
  say("\n==== ", cohort, " ====")
  keep <- if (is.null(feature_filter)) rep(TRUE, nrow(built$primary)) else feature_filter
  y_pipeline <- log2(built$primary[keep, , drop = FALSE])
  classes <- built$feature_class[keep]
  modes <- built$feature_mode[keep]
  standards_log <- log2(built$standards)
  say("  ", nrow(y_pipeline), " lipids x ", ncol(y_pipeline), " samples; ", nrow(standards_log),
      " internal standards (", paste(names(table(built$standard_mode)), table(built$standard_mode),
      sep = " ", collapse = ", "), ")")
  record(cohort, "-", "-", "lipids_analysed", "features", nrow(y_pipeline), n = ncol(y_pipeline))

  cv <- function(m) 100 * apply(m, 1L, stats::sd) / rowMeans(m)
  sq <- data.frame(cohort = cohort, standard = rownames(built$standards), ion_mode = built$standard_mode,
                   matched_class = built$standard_class, cv_across_samples = cv(built$standards),
                   cv_across_qc = built$standard_qc_cv, stringsAsFactors = FALSE)
  sq$uninformative <- sq$cv_across_qc >= sq$cv_across_samples
  STANDARD_QC[[cohort]] <<- sq
  record(cohort, "-", "-", "standards_available", "features", nrow(standards_log))
  record(cohort, "-", "-", "standards_cv_across_samples_median_percent", "features",
         stats::median(sq$cv_across_samples), n = nrow(sq))
  record(cohort, "-", "-", "standards_cv_across_qc_median_percent", "features",
         stats::median(sq$cv_across_qc, na.rm = TRUE), n = nrow(sq))
  record(cohort, "-", "-", "standards_uninformative", "features", sum(sq$uninformative, na.rm = TRUE),
         n = nrow(sq), note = "QC CV >= sample CV: the standard carries no sample-to-sample signal")

  offsets <- tis_offsets(standards_log, built$standard_mode, scope = "mode")
  pooled <- tis_offsets(standards_log, built$standard_mode, scope = "pooled")
  OFFSETS[[cohort]] <<- do.call(rbind, lapply(names(offsets), function(m) data.frame(
    cohort = cohort, ion_mode = m, sample = colnames(standards_log), group = group,
    offset_log2 = offsets[[m]], stringsAsFactors = FALSE)))
  record(cohort, "-", "-", "lipids_renormalised", "features", sum(modes %in% names(offsets)),
         n = length(modes), note = "features whose ion mode has at least one standard")
  for (m in names(offsets)) {
    record(cohort, "-", "-", "is_offset_range_log2", paste("mode", m), diff(range(offsets[[m]])),
           n = length(offsets[[m]]), note = "spread of the per-sample internal-standard offset")
    shift <- tis_offset_shift(offsets[[m]], group, contrast_expressions)
    for (i in seq_len(nrow(shift))) {
      record(cohort, shift$contrast[i], "IS_global vs pipeline", "is_offset_contrast_shift_log2",
             paste("mode", m), shift$estimate[i], shift$ci_low[i], shift$ci_high[i], shift$p_value[i],
             n = length(offsets[[m]]),
             note = "the whole effect of renormalisation on this contrast's log2 fold changes")
    }
  }

  arms <- list(pipeline = y_pipeline,
               IS_global = tis_apply_offsets(y_pipeline, modes, offsets),
               IS_pooled = tis_apply_offsets(y_pipeline, modes, pooled))
  by_class <- split(seq_len(nrow(standards_log)), built$standard_class)
  class_offsets <- lapply(by_class, function(rows) {
    v <- apply(standards_log[rows, , drop = FALSE], 2L, stats::median); v - mean(v)
  })
  matched <- classes %in% names(class_offsets)
  y_cm <- arms$IS_global
  for (k in names(class_offsets)) {
    rows <- which(classes == k)
    if (length(rows)) y_cm[rows, ] <- sweep(y_pipeline[rows, , drop = FALSE], 2L, class_offsets[[k]], "-")
  }
  arms$IS_classmatched <- y_cm
  for (extra in names(extra_variants)) arms[[extra]] <- extra_variants[[extra]]
  record(cohort, "-", "-", "lipids_with_class_matched_standard", "features", sum(matched),
         n = length(classes))

  fit_one <- function(y) tis_fit(y, group, contrast_expressions, trend = trend, robust = robust)
  tables <- lapply(arms, function(y) tis_tables(fit_one(y)))
  if (!is.null(reproduction)) reproduction(tables$pipeline)

  for (ct in names(tables$pipeline)) {
    tt <- tables$pipeline[[ct]]
    SPECIES[[length(SPECIES) + 1L]] <<- data.frame(
      cohort = cohort, contrast = ct, lipid = rownames(tt), lipid_class = classes,
      logFC_pipeline = tt$logFC, t_pipeline = tt$t, q_pipeline = tt$adj.P.Val,
      logFC_IS = tables$IS_global[[ct]][rownames(tt), "logFC"],
      t_IS = tables$IS_global[[ct]][rownames(tt), "t"],
      q_IS = tables$IS_global[[ct]][rownames(tt), "adj.P.Val"], stringsAsFactors = FALSE)
  }
  for (arm in setdiff(names(arms), "pipeline")) {
    tis_compare(cohort, "pipeline", arm, tables$pipeline, tables[[arm]], classes)
  }
  if (any(matched) && sum(matched) > 10L) {
    tis_compare(paste0(cohort, " [class-matched lipids only]"), "pipeline", "IS_classmatched",
                lapply(tables$pipeline, function(d) d[matched, , drop = FALSE]),
                lapply(tables$IS_classmatched, function(d) d[matched, , drop = FALSE]), classes[matched])
  }

  if (!QUICK && nrow(standards_log) > 2L) {
    base_ulm <- lapply(names(tables$pipeline), function(ct)
      tis_ulm(stats::setNames(tables$pipeline[[ct]]$t, rownames(tables$pipeline[[ct]])), classes, ct))
    names(base_ulm) <- names(tables$pipeline)
    loo <- do.call(rbind, lapply(seq_len(nrow(standards_log)), function(i) {
      o <- tis_offsets(standards_log, built$standard_mode, scope = "mode", drop = i)
      tb <- tis_tables(fit_one(tis_apply_offsets(y_pipeline, modes, o)))
      vapply(names(tb), function(ct) {
        ub <- tis_ulm(stats::setNames(tb[[ct]]$t, rownames(tb[[ct]])), classes, ct)
        stats::cor(base_ulm[[ct]]$score, ub$score[match(base_ulm[[ct]]$source, ub$source)])
      }, numeric(1))
    }))
    for (ct in colnames(loo)) {
      record(cohort, ct, "IS_global leave-one-standard-out vs pipeline", "class_ulm_pearson_r_loo_min",
             "classes", min(loo[, ct]), n = nrow(loo), note = "worst leave-one-standard-out replicate")
      record(cohort, ct, "IS_global leave-one-standard-out vs pipeline", "class_ulm_pearson_r_loo_median",
             "classes", stats::median(loo[, ct]), n = nrow(loo))
    }
  }
  invisible(tables)
}

# ======================================================================= run

say("Internal-standard renormalisation (revision control, Task 7)")
say("Plan: docs/workflow_plans/41_internal_standard_renormalisation.md")

# ---- 1. Inventory of every tracked lipidomics export.
inventory_paths <- unique(c(
  "../misc/data/metabolomics/fcg_liver_csb126/lipidomics_fcg.csv", "../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv",
  "../misc/data/metabolomics/cf453_liver_diet_20260617/lipidomics_cf453.csv", "../misc/data/metabolomics/cyp2c38ko_liver_20260609/lipidomics_cyp2c38ko.csv",
  # data/metabolomics/wd/lipidomics_wd.csv (CF459) was dropped with that cohort on 22 Dec 2026.
  "../misc/data/metabolomics/lipidomics_gdxhr.csv",
  "../misc/data/metabolomics/lipidomics_expt2.csv", "../misc/data/metabolomics/lipidomics_20250319transfections.csv",
  "../misc/data/metabolomics/lipidomics_20250325transfections.csv",
  "../misc/data/metabolomics/lipidomics_20250423transfections.csv",
  list.files("data", pattern = "curated.*\\.txt$", recursive = TRUE, full.names = TRUE)))
inventory <- do.call(rbind, lapply(sort(inventory_paths[file.exists(inventory_paths)]), function(p) {
  if (grepl("\\.txt$", p)) {
    d <- tis_read_txt(p)$table
    n_is <- sum(grepl(IS_PREFIX, d[["Metabolite name"]]) | d[["Ontology"]] == "IS")
  } else {
    # The WD export is semicolon-separated with comma decimals; everything else is a plain comma CSV.
    d <- tryCatch(utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE,
                                  fileEncoding = "UTF-8-BOM"),
                  error = function(e) utils::read.csv2(p, check.names = FALSE, stringsAsFactors = FALSE,
                                                       fileEncoding = "UTF-8-BOM"))
    if (!"Ontology" %in% names(d)) d$Ontology <- ""
    n_is <- if ("Metabolite name" %in% names(d))
      sum(grepl(IS_PREFIX, d[["Metabolite name"]]) | d[["Ontology"]] == "IS") else
      sum(grepl(IS_PREFIX, names(d)))
  }
  data.frame(file = p, rows = nrow(d), internal_standards = n_is, bytes = file.size(p),
             tracked = system2("git", c("ls-files", "--error-unmatch", shQuote(p)),
                               stdout = FALSE, stderr = FALSE) == 0L, stringsAsFactors = FALSE)
}))
utils::write.csv(inventory, file.path(OUT, "input_inventory.csv"), row.names = FALSE)
say("\nInventory: ", nrow(inventory), " lipidomics exports; ",
    sum(inventory$internal_standards == 0), " carry no internal standards.")
print(inventory[, c("file", "rows", "internal_standards", "tracked")], row.names = FALSE)

fcg_is <- inventory$internal_standards[inventory$file == "../misc/data/metabolomics/fcg_liver_csb126/lipidomics_fcg.csv"]
if (length(fcg_is) != 1L || fcg_is != 0L) stop("The FCG internal-standard count changed; re-read the plan.")
say("\nFCG (Figure 1D cohort): ", fcg_is, " internal standards.",
    " The Figure 1D class ULM CANNOT be renormalised; nothing is substituted for it.")
record("FCG (Figure 1D)", "gonadal", "-", "standards_available", "features", 0,
       note = "no internal standards in any tracked FCG file; Figure 1D cannot be renormalised")

# ---- 2. Is the pipeline normalisation one scalar per sample?
rr <- tis_read_txt("../misc/data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/pos/RawData/RawData_curated_raw.txt")
tt <- tis_read_txt("../misc/data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/pos/Normalized_TIC/Normalized-TIC_curated_TIC.txt")
labelled <- function(x) names(x$table)[x$class_row != "" & x$class_row != "Class"]
cols <- intersect(labelled(rr), labelled(tt))
if (!length(cols)) stop("No shared injections between the raw and TIC exports.")
d <- log2(tis_numeric(tt$table, cols)) - log2(tis_numeric(rr$table, cols))
d[!is.finite(d)] <- NA
within <- apply(d, 2L, stats::sd, na.rm = TRUE)
record("Exp3 pos (raw vs TIC)", "-", "TIC vs RawData", "per_sample_scalar_residual_sd_log2", "samples",
       max(within, na.rm = TRUE), n = ncol(d),
       note = "largest within-sample SD of log2(TIC) - log2(raw); 0 means the normalisation is one scalar")
say("\nThe pipeline normalisation is a per-sample scalar: largest within-sample SD of ",
    "log2(TIC) - log2(raw) = ", signif(max(within, na.rm = TRUE), 3))

# ---- 3. Does the class ULM absorb a common shift? Verified, not assumed.
set.seed(SEED)
probe_t <- stats::setNames(stats::rnorm(60), paste0("l", 1:60))
probe_class <- rep(c("A", "B", "C", "D", "E", "F"), each = 10)
u0 <- tis_ulm(probe_t, probe_class, "probe"); u1 <- tis_ulm(probe_t + 3.7, probe_class, "probe")
record("ULM probe", "-", "shifted vs unshifted", "class_ulm_max_abs_score_change", "classes",
       max(abs(u0$score - u1$score[match(u0$source, u1$source)])), n = nrow(u0),
       note = "run_ulm carries an intercept, so a shift common to every lipid leaves the scores unchanged")

# ---- 4. CF453 / WDSD (Figure 7).
cf <- tis_cohort_csv("../misc/data/metabolomics/cf453_liver_diet_20260617/lipidomics_cf453.csv", "^CF453-[0-9]+_[FM]-(SD|WD)$")
cf_group <- paste(ifelse(grepl("_F-", cf$samples), "female", "male"),
                  tolower(sub("^.*-", "", cf$samples)), sep = "_")
cf_order <- order(factor(cf_group, levels = c("female_sd", "female_wd", "male_sd", "male_wd")))
cf$primary <- cf$primary[, cf_order, drop = FALSE]; cf$standards <- cf$standards[, cf_order, drop = FALSE]
cf$samples <- cf$samples[cf_order]; cf_group <- cf_group[cf_order]
cf_contrasts <- c(sex_SD = "male_sd - female_sd", sex_WD = "male_wd - female_wd",
                  diet_female = "female_wd - female_sd", diet_male = "male_wd - male_sd",
                  sex_diet = "(male_wd - female_wd) - (male_sd - female_sd)")
cf_check <- function(tables) {
  published <- utils::read.csv(
    "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/lipid_results.csv",
    stringsAsFactors = FALSE)
  worst <- 0; matched <- 0
  for (ct in intersect(names(tables), unique(published$contrast))) {
    p <- published[published$contrast == ct, ]
    i <- match(p$lipid_label, rownames(tables[[ct]]))
    matched <- matched + sum(!is.na(i))
    worst <- max(worst, max(abs(p$effect[!is.na(i)] - tables[[ct]]$logFC[i[!is.na(i)]])))
  }
  # Without this, a published table whose lipid names this arm no longer carries gives
  # max() over an empty vector, so worst stays 0 and the check records a perfect
  # reproduction over nothing at all.
  if (!matched) stop("No published CF453 lipid matched this arm; the reproduction check compared nothing.")
  record("CF453 (Figure 7)", "-", "pipeline vs published", "reproduction_max_abs_logfc_difference",
         "all lipids x contrasts", worst, n = matched,
         note = "this script's pipeline arm against cf453_direct_diet/tables/lipid_results.csv")
  say("  reproduction of the published CF453 lipid model over ", matched,
      " lipid x contrast values: max |logFC difference| = ", signif(worst, 3))
}
tis_run_cohort("CF453 (Figure 7)", cf, cf_group, cf_contrasts, trend = FALSE, robust = FALSE,
               feature_filter = cf$feature_qc_cv <= 30, reproduction = cf_check)

# ---- 5. Cyp2c38 KO in vivo (Figure 4).
ko <- tis_cohort_csv("../misc/data/metabolomics/cyp2c38ko_liver_20260609/lipidomics_cyp2c38ko.csv", "^Cyp-[0-9]+_[FM]-(Ctrl|KO)$")
ko_group <- paste(ifelse(grepl("_F-", ko$samples), "F", "M"),
                  ifelse(grepl("-KO$", ko$samples), "KO", "WT"), sep = "_")
ko_order <- order(factor(ko_group, levels = c("F_WT", "F_KO", "M_WT", "M_KO")))
ko$primary <- ko$primary[, ko_order, drop = FALSE]; ko$standards <- ko$standards[, ko_order, drop = FALSE]
ko$samples <- ko$samples[ko_order]; ko_group <- ko_group[ko_order]
ko_contrasts <- c(pooled_KO_vs_WT = "((M_KO - M_WT) + (F_KO - F_WT))/2",
                  female_KO_vs_WT = "F_KO - F_WT", male_KO_vs_WT = "M_KO - M_WT",
                  interaction_M_minus_F = "(M_KO - M_WT) - (F_KO - F_WT)")
ko_check <- function(tables) {
  published <- utils::read.csv(
    "results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/differential_primary_all.csv",
    stringsAsFactors = FALSE)
  worst <- 0; matched <- 0
  for (ct in intersect(names(tables), unique(published$contrast))) {
    p <- published[published$contrast == ct, ]
    i <- match(p$canonical_lipid, rownames(tables[[ct]]))
    matched <- matched + sum(!is.na(i))
    worst <- max(worst, max(abs(p$logFC[!is.na(i)] - tables[[ct]]$logFC[i[!is.na(i)]])))
  }
  # See cf_check: an empty match set would otherwise be recorded as a perfect reproduction.
  if (!matched) stop("No published Cyp2c38-KO lipid matched this arm; the reproduction check compared nothing.")
  record("Cyp2c38 KO (Figure 4)", "-", "pipeline vs published", "reproduction_max_abs_logfc_difference",
         "all lipids x contrasts", worst, n = matched,
         note = paste("this script's unweighted pipeline arm against the published sex-weighted",
                      "differential_primary_all.csv; any difference is the array weights, not the matrix"))
  say("  comparison with the published Cyp2c38 KO table over ", matched,
      " lipid x contrast values: max |logFC difference| = ", signif(worst, 3))
}
ko_tables <- tis_run_cohort("Cyp2c38 KO (Figure 4)", ko, ko_group, ko_contrasts, reproduction = ko_check)

# The published statistic for this cohort is not a lipid-class ULM but the signed Cyp2c38 network ULM
# (signed_ULM_descriptive_scores.csv). Re-run exactly that under both normalisations.
ko_root <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo"
ko_ledger <- utils::read.csv(file.path(ko_root, "fixed_reference_and_matching_ledger.csv"),
                             stringsAsFactors = FALSE)
ko_ledger <- ko_ledger[ko_ledger$match_status == "unique_exact", , drop = FALSE]
ko_published <- utils::read.csv(file.path(ko_root, "signed_ULM_descriptive_scores.csv"),
                                stringsAsFactors = FALSE)
ko_specs <- data.frame(contrast = c("pooled_KO_vs_WT", "female_KO_vs_WT", "male_KO_vs_WT",
                                    "female_KO_vs_WT", "male_KO_vs_WT"),
                       set = c("pooled", "female", "male", "pooled", "pooled"), stringsAsFactors = FALSE)
ko_arms <- names(ko_tables)
for (i in seq_len(nrow(ko_specs))) {
  label <- paste0(ko_specs$contrast[i], " [", ko_specs$set[i], " network]")
  score <- vapply(ko_arms, function(arm) {
    tt <- ko_tables[[arm]][[ko_specs$contrast[i]]]
    j <- match(ko_ledger$reference_lipid, rownames(tt))
    use <- !is.na(j)
    mat <- matrix(tt$t[j[use]], ncol = 1L,
                  dimnames = list(ko_ledger$reference_lipid[use], ko_specs$contrast[i]))
    net <- data.frame(source = "Cyp2c38", target = ko_ledger$reference_lipid[use],
                      mor = ko_ledger[[paste0("r_", ko_specs$set[i])]][use], stringsAsFactors = FALSE)
    as.data.frame(decoupleR::run_ulm(mat, net, minsize = 10L))$score
  }, numeric(1))
  p <- ko_published[ko_published$condition == ko_specs$contrast[i] &
                      ko_published$reference_set == ko_specs$set[i], "score"]
  record("Cyp2c38 KO (Figure 4)", label, "pipeline vs published", "signed_network_ulm_score", "pipeline",
         score[["pipeline"]], n = sum(!is.na(match(ko_ledger$reference_lipid,
                                                   rownames(ko_tables$pipeline[[ko_specs$contrast[i]]])))),
         note = paste0("published value ", signif(p, 6),
                       "; the published fit adds limma array weights, which change t but not logFC"))
  for (arm in setdiff(ko_arms, "pipeline")) {
    record("Cyp2c38 KO (Figure 4)", label, paste(arm, "vs pipeline"), "signed_network_ulm_score", arm,
           score[[arm]], note = paste0("pipeline value ", signif(score[["pipeline"]], 6)))
    record("Cyp2c38 KO (Figure 4)", label, paste(arm, "vs pipeline"), "signed_network_ulm_sign_kept",
           "network", as.numeric(sign(score[["pipeline"]]) == sign(score[[arm]])),
           note = "the published in vivo concordance statistic keeps its sign")
  }
}
say("  signed Cyp2c38 network ULM, published vs this script's pipeline arm vs the IS arm: see all_statistics.csv")

# ---- 6. GDX vehicle arms (three standards; a sensitivity, not evidence).
gd <- tis_cohort_csv("../misc/data/metabolomics/lipidomics_gdxhr.csv", "^csb177-[0-9]+_[fm]_[gs]_v$")
gd_group <- sub("^csb177-[0-9]+_", "", gd$samples)
gd_order <- order(factor(gd_group, levels = c("f_s_v", "f_g_v", "m_s_v", "m_g_v")))
gd$primary <- gd$primary[, gd_order, drop = FALSE]; gd$standards <- gd$standards[, gd_order, drop = FALSE]
gd$samples <- gd$samples[gd_order]; gd_group <- gd_group[gd_order]
tis_run_cohort("GDX vehicle (3 standards)", gd, gd_group,
               c(sex_sham = "m_s_v - f_s_v", gdx_female = "f_g_v - f_s_v", gdx_male = "m_g_v - m_s_v"))

# ---- 7-10. The facility runs supplied per ion mode.
txt_cohorts <- list(
  list(name = "XX vs XO (Figure S1)", root = "../misc/data/metabolomics/xx_vs_xo_20260619/raw/%s",
       file = "Normalized_TIC/Normalized-TIC_curated.txt",
       bmis = "Normalized_BMIS/Normalized-BMIS_curated.txt", raw = NA_character_,
       levels = c("XX", "XO"), contrasts = c(karyotype = "XO - XX")),
  list(name = "Sorted hepatocytes Exp1",
       root = "../misc/data/metabolomics/sorted_hepatocytes_exp1_20261106/raw",
       file = "Normalized_TIC/Normalized-TIC_curated_TIC.txt",
       bmis = "Normalized_BMIS/Normalized-BMIS_curated_BMIS.txt",
       raw = "RawData/RawData_curated_raw.txt",
       levels = c("female_periportal", "female_pericentral", "male_periportal", "male_pericentral"),
       contrasts = c(zone_female = "female_pericentral - female_periportal",
                     zone_male = "male_pericentral - male_periportal",
                     sex_periportal = "male_periportal - female_periportal",
                     sex_pericentral = "male_pericentral - female_pericentral")),
  list(name = "Enzyme knockdown Exp2 (in vitro)",
       root = "../misc/data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw",
       file = "Normalized_TIC/Normalized-TIC_curated_TIC.txt",
       bmis = "Normalized_BMIS/Normalized-BMIS_curated_BMIS.txt",
       raw = "RawData/RawData_curated_raw.txt",
       levels = c("Control_KD", "Cers6_KD", "Elovl3_KD", "Elovl6_KD", "Scd1_KD", "Sgms1_KD"),
       contrasts = c(Cers6 = "Cers6_KD - Control_KD", Elovl3 = "Elovl3_KD - Control_KD",
                     Elovl6 = "Elovl6_KD - Control_KD", Scd1 = "Scd1_KD - Control_KD",
                     Sgms1 = "Sgms1_KD - Control_KD")),
  list(name = "Lipid treatment Exp3 (in vitro)",
       root = "../misc/data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw",
       file = "Normalized_TIC/Normalized-TIC_curated_TIC.txt",
       bmis = "Normalized_BMIS/Normalized-BMIS_curated_BMIS.txt",
       raw = "RawData/RawData_curated_raw.txt",
       levels = c("VO", "C16.Cer", "C18.Cer", "C22.Cer", "C24.Cer", "LPS", "SM"),
       contrasts = c(C16_Cer = "C16.Cer - VO", C18_Cer = "C18.Cer - VO", C22_Cer = "C22.Cer - VO",
                     C24_Cer = "C24.Cer - VO", LPS = "LPS - VO", SM = "SM - VO")))

for (spec in txt_cohorts) {
  built <- tis_cohort_txt(spec$root, spec$file)
  group <- make.names(built$group)
  order_by <- order(factor(group, levels = spec$levels))
  built$primary <- built$primary[, order_by, drop = FALSE]
  built$standards <- built$standards[, order_by, drop = FALSE]
  built$samples <- built$samples[order_by]; group <- group[order_by]
  if (!setequal(unique(group), spec$levels)) {
    stop("Group labels disagree in ", spec$name, ": ", paste(unique(group), collapse = ", "))
  }
  extras <- list()
  if (!is.na(spec$bmis)) {
    b <- tis_cohort_txt(spec$root, spec$bmis)
    m <- log2(b$primary[, match(built$samples, b$samples), drop = FALSE])
    colnames(m) <- built$samples
    if (all(rownames(built$primary) %in% rownames(m))) {
      extras$facility_BMIS <- m[rownames(built$primary), , drop = FALSE]
    } else {
      say("  facility_BMIS skipped for ", spec$name, ": its retained feature set differs")
    }
  }
  if (!is.na(spec$raw)) {
    r <- tis_cohort_txt(spec$root, spec$raw)
    i <- match(built$samples, r$samples)
    y_raw <- log2(r$primary[, i, drop = FALSE]); colnames(y_raw) <- built$samples
    y <- tis_apply_offsets(y_raw, r$feature_mode,
                           tis_offsets(log2(r$standards[, i, drop = FALSE]), r$standard_mode, "mode"))
    if (all(rownames(built$primary) %in% rownames(y))) {
      extras$IS_from_raw <- y[rownames(built$primary), , drop = FALSE]
    } else {
      say("  IS_from_raw skipped for ", spec$name, ": its retained feature set differs")
    }
  }
  tis_run_cohort(spec$name, built, group, spec$contrasts, extra_variants = extras)
}

# ================================================================== outputs

all_statistics <- do.call(rbind, STAT$rows)
utils::write.csv(all_statistics, file.path(OUT, "all_statistics.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, ULM_SCORES), file.path(OUT, "ulm_class_scores.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, SPECIES), file.path(OUT, "species_level_results.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, OFFSETS), file.path(OUT, "internal_standard_offsets.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, STANDARD_QC), file.path(OUT, "internal_standards.csv"), row.names = FALSE)

# ---- the decision rule, applied exactly as stated. IS_global vs pipeline is the primary arm; the
# same rule is also tabulated for every stated sensitivity arm, with no threshold changed.
rule_rows <- all_statistics[all_statistics$endpoint %in%
                              c("class_ulm_pearson_r", "class_ulm_sign_kept",
                                "class_ulm_opposite_sign_new_significant") &
                              !grepl("class-matched", all_statistics$cohort, fixed = TRUE), ]
verdict <- do.call(rbind, lapply(split(rule_rows, paste(rule_rows$cohort, rule_rows$comparison)), function(d) {
  p1 <- d$estimate[d$endpoint == "class_ulm_pearson_r"]
  p2 <- d$estimate[d$endpoint == "class_ulm_sign_kept"]
  p3 <- d$estimate[d$endpoint == "class_ulm_opposite_sign_new_significant"]
  data.frame(cohort = d$cohort[1L], comparison = d$comparison[1L],
             prespecified_primary = d$comparison[1L] == "IS_global vs pipeline",
             contrasts = length(p1), P1_min_class_ulm_r = min(p1), P1_pass = all(p1 >= .90),
             P2_min_sign_kept = if (all(is.na(p2))) NA_real_ else min(p2, na.rm = TRUE),
             P2_pass = all(is.na(p2) | p2 == 1), P3_max_new_opposite = max(p3), P3_pass = all(p3 == 0),
             stringsAsFactors = FALSE)
}))
verdict$survives <- verdict$P1_pass & verdict$P2_pass & verdict$P3_pass
verdict <- verdict[order(!verdict$prespecified_primary, verdict$cohort), ]
utils::write.csv(verdict, file.path(OUT, "decision_rule.csv"), row.names = FALSE)
say("\n==== decision rule (stated: P1 r >= 0.90, P2 = 1, P3 = 0) ====")
say("Primary arm (IS_global vs pipeline):")
print(verdict[verdict$prespecified_primary, setdiff(names(verdict), "prespecified_primary")],
      row.names = FALSE)
say("\nThe same rule on the stated sensitivity arms:")
print(verdict[!verdict$prespecified_primary, setdiff(names(verdict), "prespecified_primary")],
      row.names = FALSE)

say("\n==== the whole effect of renormalisation, per contrast (log2) ====")
shift <- all_statistics[all_statistics$endpoint == "is_offset_contrast_shift_log2", ]
print(shift[, c("cohort", "contrast", "scope", "estimate", "ci_low", "ci_high", "p_value")], row.names = FALSE)

say("\n==== species-level agreement (IS_global vs pipeline) ====")
sp <- all_statistics[all_statistics$comparison == "IS_global vs pipeline" &
                       all_statistics$endpoint %in% c("species_t_pearson_r", "significant_lipids",
                                                      "still_significant_same_sign"), ]
print(sp[, c("cohort", "contrast", "endpoint", "scope", "estimate", "ci_low", "ci_high", "n")],
      row.names = FALSE)

# ---- panel
scores <- do.call(rbind, ULM_SCORES)
scores <- scores[scores$comparison == "IS_global vs pipeline" &
                   !grepl("class-matched", scores$cohort, fixed = TRUE), ]
panel <- ggplot2::ggplot(scores, ggplot2::aes(score_a, score_b)) +
  ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = .25, colour = "grey55") +
  ggplot2::geom_point(ggplot2::aes(colour = cohort), size = .7, alpha = .85) +
  ggplot2::scale_colour_brewer(palette = "Dark2", name = NULL) +
  ggplot2::labs(x = "Lipid class ULM score, pipeline normalisation",
                y = "Lipid class ULM score,\ninternal-standard normalisation") +
  msp_theme(7) + ggplot2::theme(legend.position = "right")
manuscript_panel_graphics(panel, file.path(OUT, "Task7_internal_standard"), 130, 65)

writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT, "sessionInfo.txt"))
say("\nWritten to ", OUT)
