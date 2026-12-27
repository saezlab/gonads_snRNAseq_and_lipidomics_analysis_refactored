# Workflow 07 --enzyme-kd-only: lipid-structure enzyme knockdowns in primary
# hepatocytes (CSB334). The pages behind Figure S8C and enzyme_knockdown_class_survey and the
# knockdown component of Table S15.
# Source scripts/config/plotting_themes.R, scripts/reports/manuscript_panel_io.R
# and scripts/core/cyp2c38_reference.R (wp1_canonical_lipid) first.

source("scripts/core/lipid_classes.R")
EKD_DELIVERY <- "data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw"
EKD_SAMPLES <- file.path(EKD_DELIVERY, "samples.csv")
EKD_FCG <- "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData"
EKD_SIRNA <- c("Neg2", "Cers6", "Elovl3", "Elovl6", "Scd1", "Sgms1")
# "Elovl3" is the siRNA as ordered. Elovl3 is not expressed in cultured hepatocytes
# (Table S19); the siRNA depletes Elovl1 instead (log2FC -2.0, Table S20a), so the
# manuscript reports this arm as an Elovl1 knockdown. The panels omit it.
EKD_PANEL <- c("Cers6", "Sgms1", "Scd1", "Elovl6")
EKD_EXCLUDED_CLASSES <- c("BA", "DGGA", "HBMP", "LPE-N", "NATau", "PEtOH", "PMeOH", "SL", "CAR", "SPB", "VAE")
EKD_EXCLUDED_ONTOLOGY <- c("ASM", "Cer_EOS", "Cer_EODS")
EKD_SPHINGOLIPIDS <- c("Cer", "HexCer", "Hex2Cer", "Hex3Cer", "SM", "GM3", "SHexCer", "PE-Cer")
# Fixed by the 11 December 2026 delivery; a different input fails loudly.
# kept 744 -> 758 on 24 December 2026: the deduplication no longer merges BMP into the PG
# of the same formula and no longer lets an isomeric pair set the cross-mode shift
# (scripts/core/lipid_feature_dedup.py, ISOMERIC_CLASS_PAIRS and ANCHOR_TOL_MIN), so the
# Workflow 49 table for CSB334 carries 812 rows instead of 798 and 758 survive the excluded
# classes instead of 744. The delivery itself is unchanged.
EKD_EXPECTED <- list(rows = c(neg = 544L, pos = 626L), kept = 758L, qc = 9L,
  experiment = "enzyme_kd_csb334_exp2_20261111")

ekd_inputs <- function() {
  modes <- c("neg", "pos")
  tic <- file.path(EKD_DELIVERY, modes, "Normalized_TIC/Normalized-TIC_curated_TIC.txt")
  names(tic) <- modes
  e <- EKD_EXPECTED$experiment
  paths <- c(samples = EKD_SAMPLES, tic, fcg = EKD_FCG,
    lipids = file.path("data/metabolomics", e, paste0(e, "_lipids.csv")),
    crosswalk = "data/metabolomics/lipid_crosswalk.csv")
  if (!all(file.exists(paths))) stop("Missing enzyme-knockdown input: ", paste(paths[!file.exists(paths)], collapse = ", "))
  paths
}

#' Read one ion mode of the curated MS-DIAL TIC export and check its sample header
#' against samples.csv (classes and injection order). `expected` pins the row and QC
#' counts of the delivery; Workflow 07 --lipid-treatment-only passes its own.
ekd_read_mode <- function(path, mode, samples, expected = EKD_EXPECTED) {
  lines <- sub("\r$", "", readLines(path, warn = FALSE))
  stopifnot(grepl("^\t*Class\t", lines[1L]), startsWith(lines[5L], "Alignment ID\t"))
  header <- lapply(lines[1:4], function(l) strsplit(l, "\t", fixed = TRUE)[[1L]])
  table <- utils::read.delim(text = lines[-(1:4)], check.names = FALSE, quote = "", stringsAsFactors = FALSE,
    colClasses = c("Alignment ID" = "character"))
  table <- table[nzchar(table[["Metabolite name"]]), , drop = FALSE]
  first <- match("MS/MS spectrum", names(table)) + 1L
  columns <- names(table)[first:ncol(table)]
  class <- header[[1L]][first:length(header[[1L]])]
  injection <- as.integer(header[[3L]][first:length(header[[3L]])])
  stopifnot(length(class) == length(columns))
  qc <- columns[class == "QC"]
  measured <- columns[class != "QC"]
  index <- match(samples$sample_id, measured)
  # expected$qc is one number when both modes carry the same QC count, as CSB334 does,
  # or named by mode when they do not: CSB336 was delivered with 9 QC injections in
  # positive mode and 7 in negative.
  qc_expected <- if (length(expected$qc) > 1L) expected$qc[[mode]] else expected$qc
  stopifnot(length(qc) == qc_expected, setequal(measured, samples$sample_id), !anyNA(index),
    identical(class[class != "QC"][index], samples$delivery_class),
    identical(injection[class != "QC"][index], samples$injection_order),
    nrow(table) == expected$rows[[mode]])
  values <- as.matrix(table[c(samples$sample_id, qc)])
  storage.mode(values) <- "double"
  stopifnot(all(is.finite(values)), all(values > 0))
  qc_values <- values[, qc, drop = FALSE]
  ledger <- data.frame(ion_mode = mode, alignment_id = table[["Alignment ID"]],
    metabolite_name = table[["Metabolite name"]], adduct = table[["Adduct type"]], ontology = table$Ontology,
    average_mz = table[["Average Mz"]], average_rt_min = table[["Average Rt(min)"]],
    avg_qc = rowMeans(qc_values), qc_cv_percent = 100 * apply(qc_values, 1L, stats::sd) / rowMeans(qc_values),
    stringsAsFactors = FALSE)
  list(ledger = ledger, values = values[, samples$sample_id, drop = FALSE])
}

#' One experiment's lipids, deduplicated and named as everywhere else in the paper
#' (22 December 2026, task 28/30, option 1). Reads the Workflow 49 table
#' data/metabolomics/<experiment>/<experiment>_lipids.csv - both ion modes, one row per
#' compound (same annotation, or same formula co-eluting, incl. the "LPC 18:0" /
#' "LPC 18:0/0:0" lyso pairs), values from the most intense QC ion; internal standards,
#' isotope-labelled features and non-lipids already removed, every dropped feature in
#' <experiment>_feature_ledger.csv - and names each lipid through the Workflow 50
#' crosswalk (an FCG lipid's name when it is the same peak). The repository-excluded
#' classes and acyl-sphingolipid ontologies are then dropped, as before.
#' `expected$experiment` names the Workflow 49 experiment and `expected$kept` pins the
#' kept count. `paths` is unused here (the callers hash the raw exports for provenance).
ekd_merge <- function(paths, samples, expected = EKD_EXPECTED) {
  exp <- expected$experiment
  stopifnot(is.character(exp), length(exp) == 1L)
  source("scripts/core/lipid_crosswalk.R", local = TRUE)
  lip <- utils::read.csv(file.path("data/metabolomics", exp, paste0(exp, "_lipids.csv")), check.names = FALSE,
    stringsAsFactors = FALSE, colClasses = c(alignment_id = "character"))
  if (!all(samples$sample_id %in% names(lip)))
    stop(exp, ": samples missing from the Workflow 49 table: ",
      paste(utils::head(setdiff(samples$sample_id, names(lip)), 3L), collapse = ", "), call. = FALSE)
  ledger <- data.frame(ion_mode = lip$ion_mode, alignment_id = lip$alignment_id,
    metabolite_name = lip$metabolite_name, workflow49_lipid = lip$lipid, adduct = lip$adduct,
    ontology = lip$ontology, average_mz = lip$mz, average_rt_min = lip$rt_min, avg_qc = lip$avg_qc,
    qc_cv_percent = lip$qc_cv_percent, n_features_merged = lip$n_features_merged,
    canonical_lipid = lipid_crosswalk_names(exp, lip$lipid), stringsAsFactors = FALSE)
  # Class from Workflow 49 (its reviewed class for "Others" annotations, e.g. SPB), harmonised
  ledger$lipid_class <- harmonised_lipid_class(lip$class)
  fate <- rep("kept", nrow(ledger))
  fate[ledger$lipid_class %in% EKD_EXCLUDED_CLASSES] <- "excluded_class"
  fate[fate == "kept" & ledger$ontology %in% EKD_EXCLUDED_ONTOLOGY] <- "excluded_acyl_sphingolipid"
  ledger$fate <- fate
  kept <- fate == "kept"
  x <- as.matrix(lip[kept, samples$sample_id, drop = FALSE])
  storage.mode(x) <- "double"
  rownames(x) <- ledger$canonical_lipid[kept]
  stopifnot(all(is.finite(x)), all(x > 0), !anyDuplicated(rownames(x)))
  if (!is.null(expected$kept) && sum(kept) != expected$kept)
    stop(exp, ": ", sum(kept), " lipids kept, expected ", expected$kept, call. = FALSE)
  list(ledger = ledger, x = x, y = log2(x))
}

#' Chain annotation with the Figure S8A-B rule (scripts/reports/saved_panels_lipids.R):
#' chains are split on "_" or "/", empty 0:0 positions and O-/P- prefixes and
#' modifications removed. A sphingolipid is N-acyl resolved when it has exactly two
#' chains written base/N-acyl; a glycerolipid is resolved with at least two chains
#' (four for CL).
ekd_chains <- function(ids) {
  class <- sub("[(].*", "", ids)
  inner <- ifelse(grepl("[(]", ids), sub("^[^(]*\\((.*)\\)$", "\\1", ids), "")
  chains <- lapply(strsplit(inner, "[_/]"), function(x) sub("^[OP]-", "", sub("[;(].*$", "", x[x != "0:0"])))
  sphingolipid <- class %in% EKD_SPHINGOLIPIDS
  resolved_sl <- sphingolipid & lengths(chains) == 2L & grepl("/", inner, fixed = TRUE)
  resolved_gl <- !sphingolipid & lengths(chains) >= 2L & !(class == "CL" & lengths(chains) < 4L)
  n_acyl <- ifelse(resolved_sl, vapply(chains, function(x) if (length(x)) x[length(x)] else NA_character_, ""), NA_character_)
  data.frame(lipid = ids, lipid_class = class, sphingolipid = sphingolipid,
    chains = vapply(chains, paste, "", collapse = ";"), n_acyl_chain = n_acyl,
    n_acyl_resolved = resolved_sl, glycerolipid_chains_resolved = resolved_gl,
    carries_16_1_or_18_1 = vapply(chains, function(x) any(x %in% c("16:1", "18:1")), TRUE),
    # Carbon number of the N-acyl chain, for the Elovl1 product-range test below.
    # NA wherever the N-acyl chain is not resolved, so it can never widen a set.
    n_acyl_carbons = suppressWarnings(as.integer(sub(":.*$", "", n_acyl))),
    stringsAsFactors = FALSE)
}

#' limma on log2 TIC. Primary model: one coefficient per siRNA plus an additive
#' block for the four replicate sets, as in the paired CSB334 RNA fit (Table S20a).
#' Sensitivity: no block, as in the April 2025 lipid fit. BH within each contrast.
ekd_fit <- function(y, samples) {
  condition <- factor(samples$sirna, levels = EKD_SIRNA)
  block <- factor(samples$replicate_block)
  stopifnot(identical(colnames(y), samples$sample_id), all(table(condition, block) == 1L))
  contrasts <- paste0(EKD_SIRNA[-1L], "-Neg2")
  one <- function(design) {
    colnames(design)[seq_along(EKD_SIRNA)] <- EKD_SIRNA
    fit <- limma::lmFit(y, design)
    limma::eBayes(limma::contrasts.fit(fit, limma::makeContrasts(contrasts = contrasts, levels = design)))
  }
  primary <- one(stats::model.matrix(~ 0 + condition + block))
  unblocked <- one(stats::model.matrix(~ 0 + condition))
  do.call(rbind, lapply(seq_along(contrasts), function(i) {
    a <- limma::topTable(primary, coef = i, number = Inf, sort.by = "none", adjust.method = "BH")
    b <- limma::topTable(unblocked, coef = i, number = Inf, sort.by = "none", adjust.method = "BH")
    data.frame(lipid = rownames(a), sirna = EKD_SIRNA[i + 1L], contrast = paste(EKD_SIRNA[i + 1L], "vs Neg2"),
      logFC = a$logFC, AveExpr = a$AveExpr, t = a$t, P.Value = a$P.Value, adj.P.Val = a$adj.P.Val,
      t_unblocked = b$t, P.Value_unblocked = b$P.Value, adj.P.Val_unblocked = b$adj.P.Val, stringsAsFactors = FALSE)
  }))
}

#' The prespecified chain tests behind the Figure S8 text: two-sided Wilcoxon
#' rank-sum test of the knockdown t of a species set against a reference set.
#' Each test is also applied to every other siRNA (prespecified = FALSE), so that
#' a gene-specific effect can be told apart from a shared transfection response:
#' the "Elovl3" siRNA, whose named target is not expressed, depletes Elovl1 and is
#' reported as an Elovl1 knockdown.
#' Since 20 December 2026 that arm is also tested against its own product range
#' (C24+ N-acyl sphingolipids), which makes the pair of chain tests two-sided: the
#' female-biased enzyme Cers6 and the male-biased elongase Elovl1 each deplete their
#' own end of the Figure 3A N-acyl axis, and neither depletes the other's.
ekd_tests <- function(effects, chains) {
  # Each spec is: named arm, test name, set, reference, and whether the test of the
  # NAMED arm was prespecified. The last field is not cosmetic. Every test here was
  # written down before the lipidomics was looked at EXCEPT the Elovl1 one, which was
  # added on 20 December 2026, after the fact: the "Elovl3" siRNA turned out to deplete
  # Elovl1, and nobody had ever tested that arm against the chains Elovl1 actually makes
  # (it had only been run against Cers6's C16:0 set, where it is null). The direction was
  # still predicted in advance by the enzyme's known product range, and the C16:0 test of
  # the same arm is the matching negative control, but it is post hoc and is labelled so.
  specs <- list(
    list("Cers6", "C16:0 N-acyl sphingolipids vs other N-acyl-resolved sphingolipids",
      function(a) a$n_acyl_resolved & a$n_acyl_chain == "16:0", function(a) a$n_acyl_resolved & a$n_acyl_chain != "16:0", TRUE),
    list("Sgms1", "SM vs all other lipids", function(a) a$lipid_class == "SM", function(a) a$lipid_class != "SM", TRUE),
    list("Sgms1", "C16:0 N-acyl sphingolipids vs other N-acyl-resolved sphingolipids",
      function(a) a$n_acyl_resolved & a$n_acyl_chain == "16:0", function(a) a$n_acyl_resolved & a$n_acyl_chain != "16:0", TRUE),
    list("Scd1", "Chain-resolved glycerolipids carrying 16:1 or 18:1 vs other chain-resolved glycerolipids",
      function(a) a$glycerolipid_chains_resolved & a$carries_16_1_or_18_1,
      function(a) a$glycerolipid_chains_resolved & !a$carries_16_1_or_18_1, TRUE),
    # Elovl1 elongates to C22-C26; C24 is where the mouse liver sphingolipids sit.
    list("Elovl3", "C24+ N-acyl sphingolipids vs other N-acyl-resolved sphingolipids",
      function(a) a$n_acyl_resolved & a$n_acyl_carbons >= 24L,
      function(a) a$n_acyl_resolved & a$n_acyl_carbons < 24L, FALSE))
  do.call(rbind, lapply(specs, function(s) do.call(rbind, lapply(EKD_SIRNA[-1L], function(g) {
    e <- effects[effects$sirna == g, ]
    a <- chains[match(e$lipid, chains$lipid), ]
    in_set <- s[[3L]](a) %in% TRUE
    in_ref <- s[[4L]](a) %in% TRUE
    stopifnot(!any(in_set & in_ref), sum(in_set) >= 3L, sum(in_ref) >= 3L)
    do.call(rbind, lapply(c(primary_blocked = "t", sensitivity_unblocked = "t_unblocked"), function(column) {
      data.frame(sirna = g, test_target = s[[1L]], prespecified = g == s[[1L]] && s[[5L]], test = s[[2L]],
        model = if (column == "t") "primary_blocked" else "sensitivity_unblocked",
        n_set = sum(in_set), n_reference = sum(in_ref),
        median_t_set = stats::median(e[[column]][in_set]), median_t_reference = stats::median(e[[column]][in_ref]),
        p_ranksum = stats::wilcox.test(e[[column]][in_set], e[[column]][in_ref])$p.value,
        set_members = paste(e$lipid[in_set], collapse = "; "), stringsAsFactors = FALSE)
    }))
  }))))
}

#' Load the FCG gonadal (testes - ovaries) lipid fit that Figures 1 and S8A-B use.
ekd_fcg_reference <- function(path) {
  env <- new.env(parent = emptyenv())
  load(path, envir = env)
  fcg <- env$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
  stopifnot(all(c("ID", "t", "adj.P.Val") %in% names(fcg)), !anyDuplicated(fcg$ID))
  fcg[c("ID", "logFC", "t", "adj.P.Val")]
}

#' Spearman correlation of each knockdown's lipid t with the FCG gonadal t over the
#' exactly matched canonical names. A negative rho means the knockdown moves the
#' lipidome towards the gonadal-female state.
ekd_fcg_scores <- function(effects, fcg) {
  do.call(rbind, lapply(EKD_SIRNA[-1L], function(g) {
    e <- effects[effects$sirna == g, ]
    m <- match(e$lipid, fcg$ID)
    keep <- !is.na(m)
    do.call(rbind, lapply(c("t", "t_unblocked"), function(column) {
      s <- suppressWarnings(stats::cor.test(e[[column]][keep], fcg$t[m[keep]], method = "spearman", exact = FALSE))
      data.frame(sirna = g, model = if (column == "t") "primary_blocked" else "sensitivity_unblocked",
        matched_lipids = sum(keep), spearman_rho = unname(s$estimate), p_value = s$p.value)
    }))
  }))
}

ekd_panel_c <- function(effects, fcg, scores) {
  points <- effects[effects$sirna %in% EKD_PANEL, c("lipid", "sirna", "t", "adj.P.Val")]
  m <- match(points$lipid, fcg$ID)
  points <- points[!is.na(m), ]
  m <- m[!is.na(m)]
  points$fcg_t <- fcg$t[m]
  points$fcg_adj.P.Val <- fcg$adj.P.Val[m]
  points$fcg_direction <- ifelse(points$fcg_adj.P.Val < .05, ifelse(points$fcg_t > 0, "Testes", "Ovaries"), "Other")
  points$fcg_t_display <- pmax(-20, pmin(20, points$fcg_t))
  points$sirna <- factor(points$sirna, levels = EKD_PANEL)
  points <- points[order(points$fcg_direction != "Other"), ]
  s <- scores[scores$model == "primary_blocked" & scores$sirna %in% EKD_PANEL, ]
  s$sirna <- factor(s$sirna, levels = EKD_PANEL)
  s$label <- sprintf("ρ = %.2f\np = %s", round(s$spearman_rho, 2) + 0, vapply(s$p_value, function(p) trimws(format(signif(p, 2), scientific = p < 1e-3)), ""))
  plot <- ggplot2::ggplot(points, ggplot2::aes(fcg_t_display, t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = "grey65") +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25, colour = "grey65") +
    ggplot2::geom_point(ggplot2::aes(colour = fcg_direction), size = .7, stroke = 0) +
    ggplot2::geom_text(data = s, ggplot2::aes(x = -Inf, y = Inf, label = label), hjust = -.08, vjust = 1.15,
      size = 6.5, size.unit = "pt", family = manuscript_panel_font, lineheight = .95) +
    ggplot2::facet_wrap(~ sirna, nrow = 1L, labeller = ggplot2::as_labeller(function(x) paste(x, "siRNA"))) +
    ggplot2::scale_colour_manual(values = c(GONADAL_COLORS, Other = "grey75"), breaks = c("Ovaries", "Testes"),
      labels = c("Female-biased in FCG", "Male-biased in FCG"), name = NULL) +
    ggplot2::labs(x = "FCG whole-liver gonadal sex effect (t, testes − ovaries)", y = "Knockdown effect (t, siRNA − Neg2)") +
    msp_theme(7.5) + ggplot2::theme(legend.position = "bottom", strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "italic"))
  msp_panel(plot, list(points = points, stats = s[setdiff(names(s), "label")]), 170, 62)
}

ekd_panel_d <- function(effects, chains) {
  points <- effects[effects$sirna %in% EKD_PANEL, c("lipid", "sirna", "t", "adj.P.Val")]
  a <- chains[match(points$lipid, chains$lipid), ]
  points$lipid_class <- a$lipid_class
  points$highlight <- ifelse(points$sirna %in% c("Cers6", "Sgms1") & a$n_acyl_resolved %in% TRUE & a$n_acyl_chain %in% "16:0",
      "C16:0 N-acyl sphingolipid",
    ifelse(points$sirna == "Sgms1" & a$lipid_class == "SM", "Sphingomyelin",
    ifelse(points$sirna == "Scd1" & a$glycerolipid_chains_resolved & a$carries_16_1_or_18_1, "Glycerolipid with 16:1 or 18:1", "Other")))
  counts <- table(chains$lipid_class)
  shown <- names(counts)[counts >= 5L]
  order_classes <- names(sort(tapply(points$t[points$sirna == "Scd1"], points$lipid_class[points$sirna == "Scd1"], length), decreasing = TRUE))
  points <- points[points$lipid_class %in% shown, ]
  points$lipid_class <- factor(points$lipid_class, levels = intersect(order_classes, shown))
  points$sirna <- factor(points$sirna, levels = EKD_PANEL)
  points <- points[order(points$highlight != "Other"), ]
  colours <- c("C16:0 N-acyl sphingolipid" = "#7b3294", "Sphingomyelin" = "#e08214",
    "Glycerolipid with 16:1 or 18:1" = "#1b7837", Other = "grey70")
  plot <- ggplot2::ggplot(points, ggplot2::aes(lipid_class, t, colour = highlight)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = "grey50") +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .25, height = 0, seed = 1), size = .65, stroke = 0) +
    ggplot2::facet_grid(sirna ~ ., labeller = ggplot2::as_labeller(function(x) paste(x, "siRNA"))) +
    ggplot2::scale_colour_manual(values = colours, breaks = names(colours)[1:3], name = NULL) +
    ggplot2::labs(x = NULL, y = "Knockdown effect (t, siRNA − Neg2)") +
    msp_theme(7.5) + ggplot2::theme(legend.position = "top", strip.background = ggplot2::element_blank(),
      strip.text.y = ggplot2::element_text(face = "italic", angle = 0),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  msp_panel(plot, list(points = points), 170, 150)
}

validation_enzyme_kd_run <- function(output, validate_only = FALSE) {
  paths <- ekd_inputs()
  samples <- utils::read.csv(paths[["samples"]], stringsAsFactors = FALSE, check.names = FALSE)
  stopifnot(nrow(samples) == 24L, identical(samples$csb334_well, 1:24),
    identical(samples$sirna, rep(EKD_SIRNA, 4L)), identical(samples$replicate_block, rep(1:4, each = 6L)))
  merged <- ekd_merge(paths, samples)
  cat("Enzyme knockdown intake:", nrow(merged$y), "lipids x", ncol(merged$y), "wells;",
    paste(names(table(merged$ledger$fate)), table(merged$ledger$fate), sep = " ", collapse = ", "), "\n")
  effects <- ekd_fit(merged$y, samples)
  chains <- ekd_chains(rownames(merged$y))
  fcg <- ekd_fcg_reference(paths[["fcg"]])
  tests <- ekd_tests(effects, chains)
  scores <- ekd_fcg_scores(effects, fcg)
  print(tests[tests$model == "primary_blocked" & tests$prespecified, c("sirna", "test", "n_set", "n_reference", "median_t_set",
    "median_t_reference", "p_ranksum")], row.names = FALSE)
  print(scores[scores$model == "primary_blocked", ], row.names = FALSE)
  if (validate_only) {
    cat("Enzyme-knockdown inputs, roster, merge counts and fits validated; no files written.\n")
    return(invisible(list(merged = merged, effects = effects, tests = tests, scores = scores)))
  }
  if (file.exists(output) && (!dir.exists(output) || length(list.files(output, all.files = TRUE, no.. = TRUE))))
    stop("--enzyme-kd-only requires a fresh --output")
  for (d in c("panels", "source_data", "tables")) dir.create(file.path(output, d), recursive = TRUE, showWarnings = FALSE)
  write <- function(table, path) utils::write.csv(table, file.path(output, path), row.names = FALSE, na = "")

  annotation <- merged$ledger[merged$ledger$fate == "kept",
    c("canonical_lipid", "metabolite_name", "ontology", "ion_mode", "alignment_id", "adduct", "avg_qc", "qc_cv_percent")]
  table_s15 <- cbind(effects, annotation[match(effects$lipid, annotation$canonical_lipid), -1L],
    chains[match(effects$lipid, chains$lipid), c("lipid_class", "chains", "n_acyl_chain")])
  m <- match(table_s15$lipid, fcg$ID)
  table_s15$fcg_gonadal_t <- fcg$t[m]
  table_s15$fcg_gonadal_adj.P.Val <- fcg$adj.P.Val[m]
  write(table_s15, "tables/TableS15_enzyme_knockdown_lipid_effects.csv")
  write(tests, "tables/prespecified_chain_tests.csv")
  write(scores, "tables/fcg_gonadal_effect_spearman.csv")
  write(merged$ledger, "tables/feature_ledger.csv")
  pca <- stats::prcomp(t(merged$y - rowMeans(merged$y)))
  write(cbind(samples, round(pca$x[, 1:4], 6), row.names = NULL), "tables/sample_pca.csv")
  write(data.frame(component = paste0("PC", 1:4), variance_explained = summary(pca)$importance[2L, 1:4]),
    "tables/sample_pca_variance.csv")

  save <- function(panel, name) {
    manuscript_panel_graphics(panel$plot, file.path(output, "panels", name), panel$width, panel$height)
    for (key in names(panel$data)) write(panel$data[[key]], file.path("source_data", paste0(name, "_", key, ".csv")))
  }
  save(ekd_panel_c(effects, fcg, scores), "FigureS8C")
  # The class-by-class survey. scripts/reports/enzyme_knockdown_class_survey.R
  # typesets it as the manuscript's enzyme_knockdown_class_survey, from the Table S15 knockdown
  # component rather than from the source data this page writes, because that
  # source data carries only the four arms drawn here.
  save(ekd_panel_d(effects, chains), "enzyme_knockdown_class_survey")
  write(data.frame(path = unname(paths), bytes = file.size(paths),
    sha256 = vapply(paths, function(p) digest::digest(file = p, algo = "sha256"), character(1L))), "input_provenance.csv")
  writeLines(capture.output(utils::sessionInfo()), file.path(output, "session_info.txt"))
  cat("Wrote", normalizePath(output), "\n")
  invisible(TRUE)
}
