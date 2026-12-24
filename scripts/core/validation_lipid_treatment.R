# Workflow 07 --lipid-treatment-only: lipidomics of the CSB335 lipid-treatment
# experiment in primary hepatocytes (Table S31). The paired RNA-seq is Figure S17A
# and Table S21 (Workflow 19).
# Source scripts/core/cyp2c38_reference.R (wp1_canonical_lipid) and
# scripts/core/validation_enzyme_kd.R first: the reader, the merge rules and the
# chain annotation are the CSB334 ones, so the two hepatocyte lipidomics
# experiments are cleaned and fitted identically.

LTX_ROOT <- "data/metabolomics/lipid_treatment"
LTX_DELIVERY <- file.path(LTX_ROOT, "20261113_Lipidomics_Hepatocytes_Exp3")
LTX_SAMPLES <- file.path(LTX_ROOT, "samples.csv")
LTX_ARMS <- c("VO", "C16-Cer", "C18-Cer", "C22-Cer", "C24-Cer", "SM", "LPS")
# The species each arm applies, as the canonical name the merge gives it. The
# manuscript Methods name Cer(d18:1/24:1(15Z)) for the C24 arm and the
# dihydrosphingomyelin SM(d18:0/16:0) for the SM arm. LPS(18:0) was absent from the
# first two exports; the third (21 December 2026) annotates it in negative mode as
# "LPS 18:0*", matched by retention time and m/z to MS/MS-confirmed LPS 18:0 in other
# runs of the facility but without MS/MS of its own, so its uptake is flagged tentative.
LTX_APPLIED <- c("C16-Cer" = "Cer(18:1;O2/16:0)", "C18-Cer" = "Cer(18:1;O2/18:0)",
  "C22-Cer" = "Cer(18:1;O2/22:0)", "C24-Cer" = "Cer(18:1;O2/24:1)",
  "SM" = "SM(18:0;O2/16:0)", "LPS" = "LPS(18:0*)")
LTX_NOT_DETECTED <- character(0)
LTX_TENTATIVE <- "LPS"
# Fixed by the 21 December 2026 delivery (third export: negative mode re-exported with
# LPS 18:0*; positive mode byte-identical to the 11 December second export).
# kept 688 -> 700 on 24 December 2026, for the reason given in validation_enzyme_kd.R:
# the CSB335 Workflow 49 table carries 722 rows instead of 710 once BMP is no longer
# merged into the PG of the same formula.
LTX_EXPECTED <- list(rows = c(neg = 409L, pos = 704L), kept = 700L, qc = 10L,
  experiment = "lipid_treatment_csb335_exp3_20261113")

ltx_inputs <- function() {
  modes <- c("neg", "pos")
  tic <- file.path(LTX_DELIVERY, modes, "Normalized_TIC/Normalized-TIC_curated_TIC.txt")
  names(tic) <- modes
  paths <- c(samples = LTX_SAMPLES, tic,
    lipids = file.path("data/lipidomics", LTX_EXPECTED$experiment, paste0(LTX_EXPECTED$experiment, "_lipids.csv")),
    crosswalk = "data/lipidomics/lipid_crosswalk.csv")
  if (!all(file.exists(paths))) stop("Missing lipid-treatment input: ", paste(paths[!file.exists(paths)], collapse = ", "))
  paths
}

#' limma on log2 TIC, each lipid arm against vehicle. Primary model: one
#' coefficient per arm plus an additive block for the four replicate sets, as for
#' CSB334. Sensitivity: no block. BH within each contrast.
ltx_fit <- function(y, samples) {
  safe <- function(v) gsub("-", "", v, fixed = TRUE)
  condition <- factor(samples$treatment, levels = LTX_ARMS)
  block <- factor(samples$replicate_block)
  stopifnot(identical(colnames(y), samples$sample_id), all(table(condition, block) == 1L))
  arms <- LTX_ARMS[-1L]
  contrasts <- paste0(safe(arms), "-VO")
  one <- function(design) {
    colnames(design)[seq_along(LTX_ARMS)] <- safe(LTX_ARMS)
    fit <- limma::lmFit(y, design)
    limma::eBayes(limma::contrasts.fit(fit, limma::makeContrasts(contrasts = contrasts, levels = design)))
  }
  primary <- one(stats::model.matrix(~ 0 + condition + block))
  unblocked <- one(stats::model.matrix(~ 0 + condition))
  do.call(rbind, lapply(seq_along(arms), function(i) {
    a <- limma::topTable(primary, coef = i, number = Inf, sort.by = "none", adjust.method = "BH")
    b <- limma::topTable(unblocked, coef = i, number = Inf, sort.by = "none", adjust.method = "BH")
    data.frame(lipid = rownames(a), treatment = arms[i], contrast = paste(arms[i], "vs VO"),
      logFC = a$logFC, AveExpr = a$AveExpr, t = a$t, P.Value = a$P.Value, adj.P.Val = a$adj.P.Val,
      t_unblocked = b$t, P.Value_unblocked = b$P.Value, adj.P.Val_unblocked = b$adj.P.Val, stringsAsFactors = FALSE)
  }))
}

#' Uptake: the applied species of each arm against vehicle, with its rank by
#' |logFC| within its class, so delivery of a specific compound can be told
#' apart from a general class rise.
ltx_uptake <- function(effects, chains) {
  do.call(rbind, lapply(names(LTX_APPLIED), function(arm) {
    species <- LTX_APPLIED[[arm]]
    e <- effects[effects$treatment == arm, ]
    hit <- e[e$lipid == species, ]
    if (arm %in% LTX_NOT_DETECTED) {
      stopifnot(!nrow(hit))
      return(data.frame(treatment = arm, applied_species = species, detected = FALSE, tentative = FALSE, logFC = NA, fold_change = NA,
        t = NA, adj.P.Val = NA, rank_in_class = NA, n_in_class = NA, min_adj.P.Val_all_lipids = min(e$adj.P.Val)))
    }
    stopifnot(nrow(hit) == 1L)
    class <- chains$lipid_class[match(species, chains$lipid)]
    same <- e[chains$lipid_class[match(e$lipid, chains$lipid)] == class, ]
    data.frame(treatment = arm, applied_species = species, detected = TRUE, tentative = arm %in% LTX_TENTATIVE, logFC = hit$logFC,
      fold_change = 2^hit$logFC, t = hit$t, adj.P.Val = hit$adj.P.Val,
      rank_in_class = match(species, same$lipid[order(-abs(same$logFC))]), n_in_class = nrow(same),
      min_adj.P.Val_all_lipids = min(e$adj.P.Val))
  }))
}

#' Lipids changed per arm (BH q <= 0.05), split by direction and by whether they
#' fall in the applied species' class.
ltx_summary <- function(effects, chains) {
  do.call(rbind, lapply(LTX_ARMS[-1L], function(arm) {
    e <- effects[effects$treatment == arm, ]
    class <- sub("[(].*", "", LTX_APPLIED[[arm]])
    in_class <- chains$lipid_class[match(e$lipid, chains$lipid)] == class
    sig <- e$adj.P.Val <= .05
    data.frame(treatment = arm, applied_class = class, n_tested = nrow(e), n_sig = sum(sig),
      n_sig_up = sum(sig & e$logFC > 0), n_sig_down = sum(sig & e$logFC < 0),
      n_sig_applied_class = sum(sig & in_class), n_sig_other_classes = sum(sig & !in_class),
      n_sig_unblocked = sum(e$adj.P.Val_unblocked <= .05), min_adj.P.Val = min(e$adj.P.Val))
  }))
}

validation_lipid_treatment_run <- function(output, validate_only = FALSE) {
  paths <- ltx_inputs()
  samples <- utils::read.csv(paths[["samples"]], stringsAsFactors = FALSE, check.names = FALSE)
  stopifnot(nrow(samples) == 28L, identical(samples$csb335_well, 1:28),
    identical(samples$treatment, rep(LTX_ARMS, 4L)), identical(samples$replicate_block, rep(1:4, each = 7L)))
  merged <- ekd_merge(paths, samples, LTX_EXPECTED)
  cat("Lipid-treatment intake:", nrow(merged$y), "lipids x", ncol(merged$y), "wells;",
    paste(names(table(merged$ledger$fate)), table(merged$ledger$fate), sep = " ", collapse = ", "), "\n")
  effects <- ltx_fit(merged$y, samples)
  chains <- ekd_chains(rownames(merged$y))
  uptake <- ltx_uptake(effects, chains)
  changed <- ltx_summary(effects, chains)
  print(uptake[c("treatment", "applied_species", "detected", "tentative", "fold_change", "adj.P.Val", "rank_in_class", "n_in_class")], row.names = FALSE)
  print(changed, row.names = FALSE)
  if (validate_only) {
    cat("Lipid-treatment inputs, roster, merge counts and fits validated; no files written.\n")
    return(invisible(list(merged = merged, effects = effects, uptake = uptake, changed = changed)))
  }
  if (file.exists(output) && (!dir.exists(output) || length(list.files(output, all.files = TRUE, no.. = TRUE))))
    stop("--lipid-treatment-only requires a fresh --output")
  dir.create(file.path(output, "tables"), recursive = TRUE, showWarnings = FALSE)
  write <- function(table, path) utils::write.csv(table, file.path(output, path), row.names = FALSE, na = "")

  annotation <- merged$ledger[merged$ledger$fate == "kept",
    c("canonical_lipid", "metabolite_name", "ontology", "ion_mode", "alignment_id", "adduct", "avg_qc", "qc_cv_percent")]
  table_s31 <- cbind(effects, annotation[match(effects$lipid, annotation$canonical_lipid), -1L],
    chains[match(effects$lipid, chains$lipid), c("lipid_class", "chains", "n_acyl_chain")])
  table_s31$applied_species <- unname(LTX_APPLIED[table_s31$treatment]) == table_s31$lipid
  table_s31$applied_class <- sub("[(].*", "", unname(LTX_APPLIED[table_s31$treatment])) == table_s31$lipid_class
  write(table_s31, "tables/TableS31_lipid_treatment_lipid_effects.csv")
  write(uptake, "tables/applied_species_uptake.csv")
  write(changed, "tables/lipids_changed_per_treatment.csv")
  write(merged$ledger, "tables/feature_ledger.csv")
  pca <- stats::prcomp(t(merged$y - rowMeans(merged$y)))
  write(cbind(samples, round(pca$x[, 1:4], 6), row.names = NULL), "tables/sample_pca.csv")
  write(data.frame(component = paste0("PC", 1:4), variance_explained = summary(pca)$importance[2L, 1:4]),
    "tables/sample_pca_variance.csv")
  write(data.frame(path = unname(paths), bytes = file.size(paths),
    sha256 = vapply(paths, function(p) digest::digest(file = p, algo = "sha256"), character(1L))), "input_provenance.csv")
  writeLines(capture.output(utils::sessionInfo()), file.path(output, "session_info.txt"))
  cat("Wrote", normalizePath(output), "\n")
  invisible(TRUE)
}
