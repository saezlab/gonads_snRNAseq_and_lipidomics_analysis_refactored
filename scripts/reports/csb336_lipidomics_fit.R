# CSB336 (Exp4) knockdown lipidomics, both ion modes: lipid outcomes per arm.
#
# Fills the "The lipid outcomes of these knockdowns were XYZ (Figure S16A)" placeholder in the
# COSMOS paragraph. Until 21 December this script read the positive half alone and was called
# csb336_positive_mode_fit.R; the negative half arrived that evening in a revised delivery whose
# positive zip is byte-identical to the one already tracked, so nothing positive-mode changed.
#
# Both modes matter and they are not interchangeable: negative mode carries the acidic
# phospholipids - PA, PI, PS, PG - and is the only place the prespecified PA3 panel can be
# measured at all. Each mode is TIC-normalised and fitted separately, because the two
# acquisitions have their own internal standards, QC injections and dynamic range; they are
# never pooled into one matrix. A lipid seen in both modes appears once per mode, labelled.
#
# Design: 24 wells, six arms in four blocks of six (data/metabolomics/enzyme_knockdown/
# samples_csb336.csv). Arms: Control, Cebpb, Rxra (the two transcription-factor designs of the
# COSMOS network), Pla2g4a, Pld1 and Pld1+Pld2 (the phospholipase designs).
#
# Fit follows ekd_fit() in scripts/core/validation_enzyme_kd.R: log2 of the TIC-normalised
# curated table, limma with the replicate block as a fixed effect, each arm contrasted against
# Control, BH across lipids within each contrast; the unblocked fit is reported as a sensitivity.
# BH is applied within mode and contrast, as it was within contrast before.
#
# Usage: Rscript scripts/reports/csb336_lipidomics_fit.R [output_dir]
#   Writes, per mode: csb336_{pos,neg}_lipid_effects.csv, _summary.csv,
#   _interarm_spearman.csv, _arm_specific_effects.csv; plus the combined
#   csb336_lipid_effects.csv over both modes.

suppressPackageStartupMessages({ library(limma) })
source("scripts/core/lipid_classes.R")

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1]] else
  "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/tf_knockdown_csb336"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

delivery <- "data/metabolomics/enzyme_knockdown/20261119_Lipidomics_Hepatocytes_Exp4"
samples <- read.csv("data/metabolomics/enzyme_knockdown/samples_csb336.csv", stringsAsFactors = FALSE)
stopifnot(nrow(samples) == 24L)
MODES <- c("pos", "neg")
stopifnot(all(file.exists(file.path(delivery, MODES, "Normalized_TIC/Normalized-TIC_curated_TIC.txt"))))
ARMS <- c("Control", "Cebpb", "Rxra", "Pla2g4a", "Pld1", "Pld1_Pld2")
stopifnot(setequal(samples$sirna, ARMS), all(table(samples$sirna, samples$replicate_block) == 1L))
condition <- factor(samples$sirna, levels = ARMS)
block <- factor(samples$replicate_block)
contrasts <- paste0(ARMS[-1L], "-Control")
kd <- ARMS[-1L]

# One ion mode, end to end. Everything below was the whole script when only the positive
# half existed; nothing in the statistics changed, only the file it reads and the labels
# it writes. The two modes are fitted separately and never pooled.
fit_mode <- function(mode) {
  tic <- file.path(delivery, mode, "Normalized_TIC/Normalized-TIC_curated_TIC.txt")

  # --- read the curated export ----------------------------------------------------------
  lines <- sub("\r$", "", readLines(tic, warn = FALSE))
  stopifnot(grepl("^\t*Class\t", lines[1L]), startsWith(lines[5L], "Alignment ID\t"))
  header <- strsplit(lines[1L], "\t", fixed = TRUE)[[1L]]
  tab <- utils::read.delim(text = lines[-(1:4)], check.names = FALSE, quote = "",
    stringsAsFactors = FALSE, colClasses = c("Alignment ID" = "character"))
  tab <- tab[nzchar(tab[["Metabolite name"]]), , drop = FALSE]
  first <- match("MS/MS spectrum", names(tab)) + 1L
  cols <- names(tab)[first:ncol(tab)]
  cls <- header[first:length(header)]
  qc <- cols[cls == "QC"]
  stopifnot(all(samples$sample_id %in% cols), length(qc) > 0L)

  # Drop internal standards and isotope-labelled features, as ekd_merge() does.
  keep <- !grepl("^IS[[:space:]|_]|\\(d[0-9]+\\)|^Unknown|^w/o MS2", tab[["Metabolite name"]])
  tab <- tab[keep, , drop = FALSE]

  vals <- as.matrix(tab[c(samples$sample_id, qc)])
  storage.mode(vals) <- "double"
  stopifnot(all(is.finite(vals)), all(vals > 0))
  qc_vals <- vals[, qc, drop = FALSE]
  qc_cv <- 100 * apply(qc_vals, 1L, stats::sd) / rowMeans(qc_vals)

  y <- log2(vals[, samples$sample_id, drop = FALSE])
  rownames(y) <- make.unique(tab[["Metabolite name"]])
  cat(sprintf("%s: features %d, QC injections %d, median QC CV %.1f%%\n",
              mode, nrow(y), length(qc), median(qc_cv)))

  # --- fit ------------------------------------------------------------------------------
  one <- function(design) {
    colnames(design)[seq_along(ARMS)] <- ARMS
    limma::eBayes(limma::contrasts.fit(limma::lmFit(y, design),
      limma::makeContrasts(contrasts = contrasts, levels = design)))
  }
  primary <- one(stats::model.matrix(~ 0 + condition + block))
  unblocked <- one(stats::model.matrix(~ 0 + condition))

  effects <- do.call(rbind, lapply(seq_along(contrasts), function(i) {
    a <- limma::topTable(primary, coef = i, number = Inf, sort.by = "none", adjust.method = "BH")
    b <- limma::topTable(unblocked, coef = i, number = Inf, sort.by = "none", adjust.method = "BH")
    data.frame(lipid = rownames(a), sirna = ARMS[i + 1L],
      contrast = paste(ARMS[i + 1L], "vs Control"), ion_mode = mode,
      lipid_class = harmonised_lipid_class(rownames(a)),
      logFC = a$logFC, AveExpr = a$AveExpr, t = a$t, P.Value = a$P.Value, adj.P.Val = a$adj.P.Val,
      t_unblocked = b$t, adj.P.Val_unblocked = b$adj.P.Val,
      qc_cv_percent = qc_cv[match(rownames(a), rownames(y))],
      stringsAsFactors = FALSE)
  }))

  # --- how much of each arm's response is its own? ---------------------------------------
  # Every arm shifts hundreds of lipids in the same direction, which is the signature of the
  # generic transfection response already documented for the April and round-2 duplexes
  # (TASKS 20 Dec #15), not of five specific effects. Two measures are reported.
  # 1. The shared axis: Spearman between arms' logFC, and the variance on PC1 across arms.
  # 2. The specific component: each arm against the mean of the OTHER knockdown arms, which
  #    cancels anything common to transfection. Counts from this contrast, not the counts
  #    against Control, are what may be called arm-specific.
  wide <- reshape(effects[, c("lipid", "sirna", "logFC")], idvar = "lipid",
                  timevar = "sirna", direction = "wide")
  rownames(wide) <- wide$lipid
  wide <- as.matrix(wide[, -1L, drop = FALSE])
  colnames(wide) <- sub("^logFC\\.", "", colnames(wide))
  shared_rho <- cor(wide, method = "spearman")
  pc <- prcomp(t(scale(wide, scale = FALSE)))
  pc_var <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  cat(sprintf("%s: shared axis: median inter-arm rho %.2f, PC1 %.1f%% of variance across arms\n",
              mode, median(shared_rho[upper.tri(shared_rho)]), pc_var[1]))
  write.csv(data.frame(shared_rho, check.names = FALSE),
            file.path(out_dir, sprintf("csb336_%s_interarm_spearman.csv", mode)))

  design_sp <- stats::model.matrix(~ 0 + condition + block)
  colnames(design_sp)[seq_along(ARMS)] <- ARMS
  spec_contrasts <- vapply(kd, function(g)
    sprintf("%s - (%s)/%d", g, paste(setdiff(kd, g), collapse = " + "), length(kd) - 1L), "")
  spec <- limma::eBayes(limma::contrasts.fit(limma::lmFit(y, design_sp),
    limma::makeContrasts(contrasts = spec_contrasts, levels = design_sp)))
  specific <- do.call(rbind, lapply(seq_along(kd), function(i) {
    a <- limma::topTable(spec, coef = i, number = Inf, sort.by = "none", adjust.method = "BH")
    data.frame(lipid = rownames(a), sirna = kd[i], ion_mode = mode,
               logFC_vs_other_kd = a$logFC,
               adj.P.Val_vs_other_kd = a$adj.P.Val, stringsAsFactors = FALSE)
  }))
  write.csv(specific[order(specific$sirna, specific$adj.P.Val_vs_other_kd), ],
            file.path(out_dir, sprintf("csb336_%s_arm_specific_effects.csv", mode)), row.names = FALSE)

  summary_df <- do.call(rbind, lapply(kd, function(g) {
    e <- effects[effects$sirna == g, ]
    sp <- specific[specific$sirna == g, ]
    sig <- e[e$adj.P.Val < 0.05, ]
    data.frame(ion_mode = mode, sirna = g, n_tested = nrow(e), n_sig = nrow(sig),
      n_sig_up = sum(sig$logFC > 0), n_sig_down = sum(sig$logFC < 0),
      n_sig_unblocked = sum(e$adj.P.Val_unblocked < 0.05),
      n_specific_vs_other_kd = sum(sp$adj.P.Val_vs_other_kd < 0.05),
      min_adj_P = min(e$adj.P.Val), max_abs_logFC = max(abs(e$logFC)),
      top_lipid = e$lipid[which.min(e$adj.P.Val)],
      top_classes = paste(names(sort(table(sig$lipid_class), decreasing = TRUE))[1:2], collapse = ", "),
      stringsAsFactors = FALSE)
  }))
  print(summary_df, row.names = FALSE, digits = 3)

  write.csv(effects[order(effects$sirna, effects$P.Value), ],
            file.path(out_dir, sprintf("csb336_%s_lipid_effects.csv", mode)), row.names = FALSE)
  write.csv(summary_df, file.path(out_dir, sprintf("csb336_%s_summary.csv", mode)), row.names = FALSE)
  list(effects = effects, summary = summary_df)
}

fits <- stats::setNames(lapply(MODES, fit_mode), MODES)

# --- both modes in one table ----------------------------------------------------------
# ion_mode distinguishes the rows; a lipid measured in both modes keeps one row per mode,
# because the two acquisitions are separate measurements of it and were fitted separately.
all_effects <- do.call(rbind, lapply(fits, `[[`, "effects"))
all_summary <- do.call(rbind, lapply(fits, `[[`, "summary"))
write.csv(all_effects[order(all_effects$ion_mode, all_effects$sirna, all_effects$P.Value), ],
          file.path(out_dir, "csb336_lipid_effects.csv"), row.names = FALSE)
write.csv(all_summary, file.path(out_dir, "csb336_summary.csv"), row.names = FALSE)

shared <- intersect(fits$pos$effects$lipid, fits$neg$effects$lipid)
cat(sprintf("features: pos %d, neg %d, named in both %d; rows written %d\n",
            length(unique(fits$pos$effects$lipid)), length(unique(fits$neg$effects$lipid)),
            length(unique(shared)), nrow(all_effects)))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("Wrote ", out_dir, "\n", sep = "")
