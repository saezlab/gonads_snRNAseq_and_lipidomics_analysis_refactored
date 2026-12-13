#!/usr/bin/env Rscript
# Workflow 27: reversal of the hepatocyte gonadal sex programme by male
# gonadectomy, at the level of genes, Gene Ontology modules and inferred
# transcription factor activity (manuscript Results section 2; reviewer letter,
# the gonadal-relay paragraph).
#
# Everything here reads tracked Workflow 02 outputs:
#   sex effect       ttop_full_list.RData, "Testes vs Ovaries" / Hepatocytes
#                    (t_Hepatocytes, BH FDR; 4,103 genes at FDR < 0.05)
#   male gonadectomy gdxrh/gdhxr_groups_ttop_list.RData and gdhxr_groups_tval_df.csv
#                    (testes_gonadosectomy t; ova_gonadosectomy for females)
#   GO modules       support/m5.all.v2023.2.Mm.symbols.gmt, Pearson r between
#                    sex t and male-gonadectomy t over the sex-biased genes in
#                    each module with at least 15 of them
#   TF activity      decoupleR ULM (scripts/core/enrichment_analysis.R
#                    run_tf_activity, minsize 20) on support/TF_regulons.RData,
#                    over the genes shared by both fits; BH FDR per condition
# See docs/workflow_plans/27_gonadectomy_reversal.md.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
suppressPackageStartupMessages(source("scripts/core/enrichment_analysis.R"))

GR_DIR <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk"
GR_SEX <- file.path(GR_DIR, "ttop_full_list.RData")
GR_GDX_LIST <- file.path(GR_DIR, "gdxrh/gdhxr_groups_ttop_list.RData")
GR_GDX_T <- file.path(GR_DIR, "gdxrh/gdhxr_groups_tval_df.csv")
GR_GMT <- "support/m5.all.v2023.2.Mm.symbols.gmt"
GR_REGULONS <- "support/TF_regulons.RData"
GR_FDR <- 0.05
GR_MIN_MODULE <- 15L
GR_TFS <- c("Nr1i3", "Ppara", "Dbp", "Stat5a", "Stat5b", "Bcl6", "Cux2")
GR_GENES <- c("Cux2", "Bcl6")

# Values the documents cite that this workflow reproduces.
GR_EXPECTED <- list(
  sex_biased_genes = 4103, opposite_sign_genes = 3486, opposite_sign_pct = 85.0,
  tf_tested = 367, tf_reversal_pearson_r = -0.65,
  tf_Nr1i3_sex_score = -5.43, tf_Ppara_sex_score = -5.81, tf_Dbp_sex_score = -4.72
)
# The letter's GO-module summary (2,391 modules, median -0.78, IQR -0.82 to
# -0.73, 12 above -0.4) does not reproduce from these inputs. The values below
# are this workflow's own, held so that a change is noticed; see the plan.
GR_MODULE_REGRESSION <- list(gobp_modules = 1855, gobp_median_r = -0.769, gobp_above_minus_0.4 = 8)

gr_load <- function(path, name) {
  e <- new.env()
  load(path, envir = e)
  get(name, envir = e)
}

gr_inputs <- function() {
  sex <- gr_load(GR_SEX, "ttop_full_list")[["Testes vs Ovaries"]][["Hepatocytes"]]
  gdx <- gr_load(GR_GDX_LIST, "gdx_ttop_list")[["Hepatocytes"]]
  gt <- utils::read.csv(GR_GDX_T, check.names = FALSE)
  stopifnot(all(c("ID", "t_Hepatocytes", "adj.P.Val") %in% names(sex)),
    identical(names(gt), c("ID", "testes_gonadosectomy", "ova_gonadosectomy")),
    !anyDuplicated(sex$ID), !anyDuplicated(gt$ID))
  m <- merge(sex[, c("ID", "logFC", "t_Hepatocytes", "adj.P.Val")], gt, by = "ID")
  names(m) <- c("gene", "sex_logFC", "sex_t", "sex_FDR", "male_gdx_t", "female_gdx_t")
  mg <- gdx$testes_gonadosectomy
  m$male_gdx_FDR <- mg$adj.P.Val[match(m$gene, mg$ID)]
  # The t matrix and the topTable must be the same fit.
  stopifnot(isTRUE(all.equal(mg$t[match(m$gene, mg$ID)], m$male_gdx_t, tolerance = 1e-8)))
  m
}

gr_genes <- function(m) {
  sb <- m[m$sex_FDR < GR_FDR, ]
  sb$opposite <- sign(sb$sex_t) != sign(sb$male_gdx_t)
  sb[order(sb$sex_FDR), ]
}

gr_modules <- function(sb) {
  gmt <- import_gmt(GR_GMT)
  names(gmt) <- c("target", "source")
  run <- function(prefix) {
    g <- gmt[grepl(prefix, gmt$source), ]
    sets <- split(g$target, g$source)
    rows <- lapply(names(sets), function(s) {
      d <- sb[sb$gene %in% sets[[s]], ]
      if (nrow(d) < GR_MIN_MODULE) return(NULL)
      data.frame(module = s, n_sex_biased = nrow(d), pearson_r = stats::cor(d$sex_t, d$male_gdx_t),
        pct_opposite = 100 * mean(d$opposite))
    })
    out <- do.call(rbind, rows)
    out$collection <- sub("^(GO[A-Z]{0,2})_.*", "\\1", out$module)
    out[order(out$pearson_r), ]
  }
  run("^GO")
}

gr_tf <- function(m) {
  mat <- as.matrix(m[, c("sex_t", "male_gdx_t", "female_gdx_t")])
  rownames(mat) <- m$gene
  tf <- as.data.frame(run_tf_activity(mat, regulon_file = GR_REGULONS, verbose = FALSE))
  tf$fdr <- stats::ave(tf$p_value, tf$condition, FUN = function(p) stats::p.adjust(p, "BH"))
  w <- stats::reshape(tf[, c("source", "condition", "score", "p_value", "fdr")], idvar = "source",
    timevar = "condition", direction = "wide")
  names(w) <- sub("^(score|p_value|fdr)\\.(.*)$", "\\2_\\1", names(w))
  names(w)[1] <- "tf"
  w[order(w$sex_t_score), ]
}

gr_statistics <- function(sb, mods, tf, m) {
  gobp <- mods[mods$collection == "GOBP", ]
  row <- function(id, n, value, p = NA_real_, note = "") data.frame(id = id, n = n, value = value, p = p, note = note)
  ct <- stats::cor.test(tf$sex_t_score, tf$male_gdx_t_score)
  ctf <- stats::cor.test(tf$sex_t_score, tf$female_gdx_t_score)
  gene_r <- stats::cor.test(sb$sex_t, sb$male_gdx_t)
  out <- list(
    row("sex_biased_genes", nrow(m), nrow(sb), note = "Workflow 02 hepatocyte FDR < 0.05"),
    row("opposite_sign_genes", nrow(sb), sum(sb$opposite)),
    row("opposite_sign_pct", nrow(sb), 100 * mean(sb$opposite)),
    row("gene_reversal_pearson_r", nrow(sb), unname(gene_r$estimate), gene_r$p.value, "sex t vs male-gonadectomy t, sex-biased genes"),
    row("female_gdx_opposite_sign_pct", nrow(sb), 100 * mean(sign(sb$sex_t) != sign(sb$female_gdx_t)), note = "female gonadectomy, for contrast"),
    row("gobp_modules", nrow(gobp), nrow(gobp), note = paste0("GOBP sets with >= ", GR_MIN_MODULE, " sex-biased genes")),
    row("gobp_median_r", nrow(gobp), stats::median(gobp$pearson_r)),
    row("gobp_q25_r", nrow(gobp), unname(stats::quantile(gobp$pearson_r, 0.25))),
    row("gobp_q75_r", nrow(gobp), unname(stats::quantile(gobp$pearson_r, 0.75))),
    row("gobp_above_minus_0.4", nrow(gobp), sum(gobp$pearson_r > -0.4)),
    row("gobp_positive", nrow(gobp), sum(gobp$pearson_r > 0)),
    row("all_go_modules", nrow(mods), nrow(mods), note = "GOBP, GOCC and GOMF"),
    row("all_go_median_r", nrow(mods), stats::median(mods$pearson_r)),
    row("all_go_q25_r", nrow(mods), unname(stats::quantile(mods$pearson_r, 0.25))),
    row("all_go_q75_r", nrow(mods), unname(stats::quantile(mods$pearson_r, 0.75))),
    row("all_go_above_minus_0.4", nrow(mods), sum(mods$pearson_r > -0.4)),
    row("tf_tested", nrow(tf), nrow(tf), note = "ULM, regulons with >= 20 targets among shared genes"),
    row("tf_reversal_pearson_r", nrow(tf), unname(ct$estimate), ct$p.value, "TF sex score vs male-gonadectomy score"),
    row("tf_reversal_female_gdx_pearson_r", nrow(tf), unname(ctf$estimate), ctf$p.value, "female gonadectomy, for contrast")
  )
  for (g in GR_TFS) {
    r <- tf[tf$tf == g, ]
    if (nrow(r) == 0L) {
      out[[length(out) + 1L]] <- row(paste0("tf_", g, "_sex_score"), 0, NA_real_, note = "not scored (too few targets)")
      next
    }
    out[[length(out) + 1L]] <- row(paste0("tf_", g, "_sex_score"), nrow(tf), r$sex_t_score, r$sex_t_fdr, "p column is BH FDR")
    out[[length(out) + 1L]] <- row(paste0("tf_", g, "_male_gdx_score"), nrow(tf), r$male_gdx_t_score, r$male_gdx_t_fdr, "p column is BH FDR")
  }
  for (g in GR_GENES) {
    r <- m[m$gene == g, ]
    out[[length(out) + 1L]] <- row(paste0("gene_", g, "_sex_t"), 1, r$sex_t, r$sex_FDR, "p column is BH FDR")
    out[[length(out) + 1L]] <- row(paste0("gene_", g, "_male_gdx_t"), 1, r$male_gdx_t, r$male_gdx_FDR, "p column is BH FDR")
  }
  do.call(rbind, out)
}

gr_check <- function(st) {
  v <- stats::setNames(st$value, st$id)
  digits <- c(opposite_sign_pct = 1, tf_reversal_pearson_r = 2, tf_Nr1i3_sex_score = 2, tf_Ppara_sex_score = 2, tf_Dbp_sex_score = 2)
  rnd <- function(n) round(v[[n]], if (n %in% names(digits)) digits[[n]] else 0)
  got <- vapply(names(GR_EXPECTED), rnd, numeric(1L))
  check <- data.frame(id = names(GR_EXPECTED), cited = unlist(GR_EXPECTED), reproduced = got,
    matches = got == unlist(GR_EXPECTED), row.names = NULL)
  fdr <- stats::setNames(st$p, st$id)
  check <- rbind(check, data.frame(
    id = c("tf_Nr1i3_sex_fdr", "tf_Ppara_sex_fdr", "tf_Dbp_sex_fdr", "gene_Cux2_sex_t", "gene_Cux2_male_gdx_t", "gene_Bcl6_sex_t", "gene_Bcl6_male_gdx_t"),
    cited = c(1.0e-5, 2.3e-6, 2.9e-4, -5.85, 3.62, 3.92, -1.53),
    reproduced = c(signif(fdr[["tf_Nr1i3_sex_score"]], 2), signif(fdr[["tf_Ppara_sex_score"]], 2), signif(fdr[["tf_Dbp_sex_score"]], 2),
      round(v[["gene_Cux2_sex_t"]], 2), round(v[["gene_Cux2_male_gdx_t"]], 2), round(v[["gene_Bcl6_sex_t"]], 2), round(v[["gene_Bcl6_male_gdx_t"]], 2)),
    matches = NA))
  check$matches <- check$cited == check$reproduced
  print(check, row.names = FALSE)
  reg <- vapply(names(GR_MODULE_REGRESSION), function(n) round(v[[n]], if (grepl("_r$", n)) 3 else 0), numeric(1L))
  if (!all(reg == unlist(GR_MODULE_REGRESSION))) stop("GO-module summary moved: ", paste(names(reg)[reg != unlist(GR_MODULE_REGRESSION)], collapse = ", "), call. = FALSE)
  if (!is.na(v[["tf_Cux2_sex_score"]])) stop("Cux2 is now scored; the letter says it has too few targets", call. = FALSE)
  if (!all(check$matches)) stop("Cited gonadectomy-reversal values no longer reproduce: ", paste(check$id[!check$matches], collapse = ", "), call. = FALSE)
  check
}

run_gonadectomy_reversal <- function(args = commandArgs(TRUE)) {
  usage <- "Rscript scripts/workflows/27_gonadectomy_reversal.R --validate-only | --output=FRESH_DIR"
  if (identical(args, "--help")) return(cat(usage, "\n"))
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args))) stop(usage, call. = FALSE)
  if (!validate) {
    output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
    if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  }
  m <- gr_inputs()
  sb <- gr_genes(m)
  invisible(utils::capture.output(mods <- gr_modules(sb)))
  tf <- gr_tf(m)
  st <- gr_statistics(sb, mods, tf, m)
  print(st, row.names = FALSE, digits = 4)
  check <- gr_check(st)
  if (validate) return(invisible(st))

  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(paste0(".", basename(output), "-"), tmpdir = dirname(output))
  dir.create(file.path(staging, "tables"), recursive = TRUE)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  w <- function(x, f) utils::write.csv(x, file.path(staging, "tables", f), row.names = FALSE, na = "")
  w(sb, "sex_biased_genes_gonadectomy.csv")
  w(mods, "go_module_reversal.csv")
  w(tf, "tf_activity_reversal.csv")
  w(st, "gonadectomy_reversal_statistics.csv")
  w(check, "gonadectomy_reversal_cited_values.csv")
  paths <- c(GR_SEX, GR_GDX_LIST, GR_GDX_T, GR_GMT, GR_REGULONS)
  utils::write.csv(data.frame(path = paths, sha256 = vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    file.path(staging, "input_provenance.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "session_info.txt"))
  if (file.exists(output) || !file.rename(staging, output)) stop("Could not publish to fresh directory: ", output)
  message("Wrote the gonadectomy reversal tables to ", output)
}

if (sys.nframe() == 0L) run_gonadectomy_reversal()
