#!/usr/bin/env Rscript
# Workflow 29: is the gonadal pericentral shift (Figure 4A) driven by sex-biased
# zonation markers? Rescores every FCG hepatocyte nucleus with marker sets that
# exclude sex-biased markers and repeats the Figure 4A / Table S22 composition
# tests (reviewer response: "22 non-sex-biased markers, 19 after the detection
# filter, 6 pericentral and 13 periportal; 0.43 vs 0.39, p = 0.32; 0.53 vs 0.52,
# p = 0.91").
#
# The score rebuilds the published hepatocyte zonation score
# (scripts/workflows/00c_gdx_zonation_preprocessing.R; replay in
# scripts/reports/cohort_panels_fcg.R::fcg_reduced_marker_scores):
#   * candidates = Zonation_Genes.csv Pericentral/Periportal markers (35 present)
#   * keep markers detected in 5-95% of hepatocyte nuclei
#   * UCell, maxRank = max(1000, median genes detected per nucleus) = 1659
#   * scorable = >= 1 retained PC and >= 1 retained PP marker detected
#   * score = scale(PC_UCell) - scale(PP_UCell) over all nuclei; Pericentral if > 0
# All marker sets are scored in one UCell call per batch, so ranks are shared.
# The rebuilt published30 score is checked against the stored per-nucleus score.
#
# Marker sets
#   published30          the published score (30 of 35 pass the filter)
#   all35_nofilter       all 35 candidates, no detection filter
#   neutralWF02_filtered markers NOT sex-biased in hepatocytes (Workflow 02,
#                        Testes vs Ovaries, BH FDR >= 0.05: 22), filtered -> 19
#                        PRIMARY sensitivity cited in the reviewer response
#   neutral20_filtered   a hand-curated list of 20 markers without known sex bias,
#                        filtered -> 17
#   neutral20_all        the same 20 without the filter
#
# Input: the local hepatocyte object $FCGL_ROOT/fcg_sci/pcppheps_score.rds
# (2.7 GB, not in the repository). Heavy: ~20 min, ~40 GB RAM, serial batches.
# See docs/workflow_plans/29_zonation_sex_neutral_markers.md.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")

ZN_ZONATION_GENES <- "data/RNA/zonation/current/Zonation_Genes.csv"
ZN_WF02 <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv"
ZN_RDS <- file.path(Sys.getenv("FCGL_ROOT", "data/local"), "fcg_sci/pcppheps_score.rds")
ZN_NEUTRAL20 <- c("Cyp1a2", "Cyp27a1", "Cyp7a1", "Gsta3", "Gstm3", "Hsd3b7", "Oat",
  "Acly", "Alb", "Arg1", "Ass1", "Cps1", "G6pc", "Gls2", "Hal", "Hsd17b13", "Igf1", "Pigr", "Sdhd", "Uox")
ZN_BATCH <- 2500L

zn_markers <- function(genes_present) {
  zg <- utils::read.csv(ZN_ZONATION_GENES, check.names = FALSE)
  names(zg)[1:2] <- c("gene", "zone")
  zg <- zg[zg$zone %in% c("Pericentral", "Periportal") & zg$gene %in% genes_present, c("gene", "zone")]
  stopifnot(nrow(zg) == 35L, all(ZN_NEUTRAL20 %in% zg$gene))
  wf02 <- utils::read.csv(ZN_WF02)
  wf02 <- wf02[wf02$contrast == "Testes vs Ovaries" & wf02$cell_type == "Hepatocytes", ]
  zg$wf02_logFC <- wf02$logFC[match(zg$gene, wf02$gene)]
  zg$wf02_fdr <- wf02$adj.P.Val[match(zg$gene, wf02$gene)]
  zg$sex_biased_wf02 <- !is.na(zg$wf02_fdr) & zg$wf02_fdr < 0.05
  zg$in_neutral20 <- zg$gene %in% ZN_NEUTRAL20
  zg
}

zn_composition <- function(mouse, gonad, call) {
  df <- data.frame(mouse, gonad, call)
  pm <- do.call(rbind, lapply(split(df, df$mouse), function(z) data.frame(
    mouse = z$mouse[1], gonadal_type = z$gonad[1], n_nuclei = nrow(z),
    n_pc = sum(z$call %in% "Pericentral"), n_pp = sum(z$call %in% "Periportal"))))
  pm$n_assigned <- pm$n_pc + pm$n_pp
  pm$pc_all <- pm$n_pc / pm$n_nuclei
  pm$pp_all <- pm$n_pp / pm$n_nuclei
  pm$pc_assigned <- pm$n_pc / pm$n_assigned
  pm$assignable <- pm$n_assigned / pm$n_nuclei
  pm
}

zn_summary <- function(pm, label) {
  f <- pm$gonadal_type == "Ovaries"; m <- pm$gonadal_type == "Testes"
  stopifnot(sum(f) == 21L, sum(m) == 22L)
  w <- function(x) stats::wilcox.test(x[f], x[m])$p.value
  data.frame(score = label, n_mice_F = sum(f), n_mice_M = sum(m),
    n_nuclei_F = sum(pm$n_nuclei[f]), n_nuclei_M = sum(pm$n_nuclei[m]),
    assignable_pooled_F = sum(pm$n_assigned[f]) / sum(pm$n_nuclei[f]),
    assignable_pooled_M = sum(pm$n_assigned[m]) / sum(pm$n_nuclei[m]),
    p_assignable = w(pm$assignable),
    pc_all_median_F = stats::median(pm$pc_all[f]), pc_all_median_M = stats::median(pm$pc_all[m]), p_pc_all = w(pm$pc_all),
    pp_all_median_F = stats::median(pm$pp_all[f]), pp_all_median_M = stats::median(pm$pp_all[m]), p_pp_all = w(pm$pp_all),
    pc_assigned_median_F = stats::median(pm$pc_assigned[f]), pc_assigned_median_M = stats::median(pm$pc_assigned[m]),
    p_pc_assigned = w(pm$pc_assigned))
}

run_zonation_sex_neutral <- function(args = commandArgs(TRUE)) {
  usage <- "Usage: Rscript scripts/workflows/29_zonation_sex_neutral_markers.R --validate-only | --output=FRESH_DIR"
  if (identical(args, "--help")) return(cat(usage, "\n"))
  validate <- identical(args, "--validate-only")
  if (!validate && !(length(args) == 1L && startsWith(args, "--output="))) stop(usage, call. = FALSE)
  stopifnot(file.exists(ZN_ZONATION_GENES), file.exists(ZN_WF02))
  if (validate) {
    message("Inputs present; the heavy input ", ZN_RDS, if (file.exists(ZN_RDS)) " is present." else " is NOT present.")
    return(invisible(TRUE))
  }
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  if (!file.exists(ZN_RDS)) stop("Missing local input ", ZN_RDS, " (set FCGL_ROOT).", call. = FALSE)
  suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(UCell) })

  obj <- readRDS(ZN_RDS)
  if (sum(grepl("^counts", SeuratObject::Layers(obj, assay = "RNA"))) > 1) obj <- SeuratObject::JoinLayers(obj, assay = "RNA")
  md <- obj[[]]
  counts <- SeuratObject::GetAssayData(obj, assay = "RNA", layer = "counts")
  rm(obj); invisible(gc())
  keep <- md$group != "XYT-WT"
  md <- md[keep, ]; counts <- counts[, keep]
  md$sample_name <- gsub("_", "-", md$sample_name, fixed = TRUE)
  stopifnot(ncol(counts) == 280620L, length(unique(md$sample_name)) == 43L, inherits(counts, "dgCMatrix"))

  zg <- zn_markers(rownames(counts))
  zg$detection <- Matrix::rowMeans(counts[zg$gene, ] > 0)
  zg$kept_by_filter <- zg$detection >= 0.05 & zg$detection <= 0.95
  kept <- zg$gene[zg$kept_by_filter]
  neutral_wf02 <- zg$gene[!zg$sex_biased_wf02]
  sets <- list(
    published30 = kept,
    all35_nofilter = zg$gene,
    neutralWF02_filtered = intersect(neutral_wf02, kept),
    neutral20_filtered = intersect(ZN_NEUTRAL20, kept),
    neutral20_all = ZN_NEUTRAL20)
  stopifnot(length(kept) == 30L, length(neutral_wf02) == 22L, length(sets$neutralWF02_filtered) == 19L)
  pc <- function(g) intersect(g, zg$gene[zg$zone == "Pericentral"])
  pp <- function(g) intersect(g, zg$gene[zg$zone == "Periportal"])
  features <- unlist(lapply(names(sets), function(s) stats::setNames(list(pc(sets[[s]]), pp(sets[[s]])),
    paste0(s, c("__PC", "__PP")))), recursive = FALSE)
  max_rank <- max(1000L, round(stats::median(diff(counts@p))))
  stopifnot(max_rank == 1659L)

  batches <- split(seq_len(ncol(counts)), ceiling(seq_len(ncol(counts)) / ZN_BATCH))
  sc <- do.call(rbind, lapply(batches, function(idx) {
    s <- UCell::ScoreSignatures_UCell(counts[, idx, drop = FALSE], features = features, maxRank = max_rank,
      name = "_UCell", BPPARAM = BiocParallel::SerialParam())
    s[colnames(counts)[idx], , drop = FALSE]
  }))
  stopifnot(identical(rownames(sc), colnames(counts)))

  calls <- list(); scores <- list(); summ <- list(); per_mouse <- list(); audit <- NULL
  for (s in names(sets)) {
    pcs <- sc[, paste0(s, "__PC_UCell")]; pps <- sc[, paste0(s, "__PP_UCell")]
    npc <- Matrix::colSums(counts[pc(sets[[s]]), , drop = FALSE] > 0)
    npp <- Matrix::colSums(counts[pp(sets[[s]]), , drop = FALSE] > 0)
    scorable <- npc > 0 & npp > 0
    z <- as.numeric(scale(pcs) - scale(pps)); z[!scorable] <- NA
    calls[[s]] <- ifelse(is.na(z), NA_character_, ifelse(z > 0, "Pericentral", "Periportal"))
    scores[[s]] <- z
    pm <- zn_composition(md$sample_name, md$gonadal_type, calls[[s]])
    per_mouse[[s]] <- cbind(score = s, pm)
    summ[[s]] <- cbind(zn_summary(pm, s), n_PC_markers = length(pc(sets[[s]])), n_PP_markers = length(pp(sets[[s]])))
    if (s == "published30") {
      audit <- data.frame(max_abs_diff_PC_UCell = max(abs(pcs - md$PC_UCell)),
        max_abs_diff_PP_UCell = max(abs(pps - md$PP_UCell)),
        call_identical = identical(unname(calls[[s]]), as.character(md$zonation_type_score)),
        max_abs_diff_score = max(abs(z - md$zonation_score), na.rm = TRUE))
      stopifnot(audit$max_abs_diff_PC_UCell < 1e-10, audit$max_abs_diff_PP_UCell < 1e-10,
        audit$call_identical, audit$max_abs_diff_score < 1e-10)
    }
  }
  summary_df <- do.call(rbind, summ)
  summary_df$call_agreement_with_published <- vapply(names(sets), function(s) {
    a <- calls$published30; b <- calls[[s]]; ok <- !is.na(a) & !is.na(b); mean(a[ok] == b[ok]) }, numeric(1))
  summary_df$score_cor_with_published <- vapply(names(sets), function(s)
    stats::cor(scores$published30, scores[[s]], use = "complete.obs"), numeric(1))
  rownames(summary_df) <- NULL

  # Values cited in the manuscript (Figure 4A) and the reviewer response.
  pub <- summary_df[summary_df$score == "published30", ]
  neu <- summary_df[summary_df$score == "neutralWF02_filtered", ]
  stopifnot(signif(pub$p_pc_all, 2) == 1.1e-6,
    neu$n_PC_markers == 6L, neu$n_PP_markers == 13L,
    round(neu$pc_all_median_F, 2) == 0.43, round(neu$pc_all_median_M, 2) == 0.39, round(neu$p_pc_all, 2) == 0.32,
    round(neu$pc_assigned_median_F, 2) == 0.53, round(neu$pc_assigned_median_M, 2) == 0.52,
    round(neu$p_pc_assigned, 2) == 0.91)

  markers_out <- zg
  for (s in names(sets)) markers_out[[paste0("in_", s)]] <- markers_out$gene %in% sets[[s]]

  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(paste0(".", basename(output), "-"), tmpdir = dirname(output))
  dir.create(file.path(staging, "tables"), recursive = TRUE)
  w <- function(x, f) utils::write.csv(x, file.path(staging, "tables", f), row.names = FALSE)
  w(markers_out, "marker_sets.csv")
  w(summary_df, "rescore_summary.csv")
  w(do.call(rbind, per_mouse), "per_mouse_composition.csv")
  w(audit, "published_score_rebuild_audit.csv")
  paths <- c(ZN_ZONATION_GENES, ZN_WF02)
  utils::write.csv(data.frame(path = c(paths, "$FCGL_ROOT/fcg_sci/pcppheps_score.rds"),
    sha256 = c(vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256"), "local input, not hashed (2.7 GB)")),
    file.path(staging, "input_provenance.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "session_info.txt"))
  if (file.exists(output) || !file.rename(staging, output)) stop("Could not publish to fresh directory: ", output)
  message("Wrote the sex-neutral marker rescoring to ", output)
}

if (sys.nframe() == 0L) run_zonation_sex_neutral()
