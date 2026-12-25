#!/usr/bin/env Rscript
# Workflow 29: is the gonadal pericentral shift (Figure 4A) driven by sex-biased
# zonation markers? Rescores every FCG hepatocyte nucleus with marker sets that
# exclude sex-biased markers and repeats the Figure 4A / Table S22 composition
# tests (reviewer response: "22 non-sex-biased markers, 19 after the detection
# filter, 6 pericentral and 13 periportal; 0.43 vs 0.39, p = 0.32; 0.53 vs 0.52,
# p = 0.91").
#
# The score rebuilds the published hepatocyte zonation score
# (scripts/workflows/00b_fcg_zonation_preprocessing.R; replay in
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
#
# Second step: --chromosomal-sex (Figure S19D)
#   Figure 4A reports the pericentral shift against gonadal sex only. In a Four Core
#   Genotypes cohort the same composition can be read against chromosomal sex, and until
#   24 December 2026 no such test was saved anywhere in the repository. This step tests it,
#   from the tracked per-mouse composition this workflow writes plus the allosome column of
#   data/cohorts/fcg/sci_metadata.csv, so it is light: no local object, seconds to run.
#
#     Rscript scripts/workflows/29_zonation_sex_neutral_markers.R --chromosomal-sex --output=FRESH_DIR
#
#   The model is the house Four Core Genotypes design of Workflow 18
#   (scripts/workflows/18_fcg_gonad_chromosome.R): ~ gonad * chromosome with sum contrasts,
#   read out as contrasts over the four cell means so that each factor is weighted equally
#   across the other despite the unequal cells (XXO 10, XYO 11, XXT 11, XYT 11). Workflow 18
#   fits it with limma because it has 20,000 features; one composition measure per mouse needs
#   no moderation, so the same design is fitted by lm and the same five contrasts are reported,
#   with the two chromosome simple effects added because chromosome is the term in question.
#   Every score and every normalisation is tested (pc_all, pp_all, pc_assigned, assignable),
#   and the marginal Wilcoxon of each main effect is reported beside the model, because
#   Figure 4A quotes a Wilcoxon; the gonadal ones must reproduce rescore_summary.csv exactly
#   and the run stops if they do not.
#   The cells hold 10-11 mice, so a null here is a weak null: detectable_effect_80pct gives
#   the effect each contrast could have found at 80% power, and the confidence interval says
#   what the data exclude. Rerun this step after any rerun of the heavy step above.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")

ZN_ZONATION_GENES <- "data/RNA/zonation/current/Zonation_Genes.csv"
ZN_WF02 <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv"
ZN_RDS <- file.path(Sys.getenv("FCGL_ROOT", "data/local"), "fcg_sci/pcppheps_score.rds")
ZN_NEUTRAL20 <- c("Cyp1a2", "Cyp27a1", "Cyp7a1", "Gsta3", "Gstm3", "Hsd3b7", "Oat",
  "Acly", "Alb", "Arg1", "Ass1", "Cps1", "G6pc", "Gls2", "Hal", "Hsd17b13", "Igf1", "Pigr", "Sdhd", "Uox")
ZN_BATCH <- 2500L

# --chromosomal-sex reads only tracked files.
ZN_METADATA <- "data/cohorts/fcg/sci_metadata.csv"
ZN_PUBLISHED <- "results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_sex_neutral_markers"
ZN_COMPOSITION <- file.path(ZN_PUBLISHED, "tables/per_mouse_composition.csv")
ZN_RESCORE <- file.path(ZN_PUBLISHED, "tables/rescore_summary.csv")
ZN_CELLS <- c("XXO", "XXT", "XYO", "XYT")   # drawn grouped by chromosome, gonad inside
ZN_METRICS <- c(pc_all = "Pericentral fraction of all hepatocyte nuclei",
  pp_all = "Periportal fraction of all hepatocyte nuclei",
  pc_assigned = "Pericentral fraction of assigned nuclei",
  assignable = "Assignable fraction of hepatocyte nuclei")
# Drawn in Figure S19D: the measure Figure 4A leads with, under the published score and
# under the primary sex-neutral score. The rest stay in the table.
ZN_PANEL_METRIC <- "pc_all"
ZN_PANEL_SCORES <- c(published30 = "Published markers (Figure 4A)",
  neutralWF02_filtered = "Sex-neutral markers")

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

# ---------------------------------------------------------------- chromosomal sex (S19D)

# The per-mouse composition with the allosome of each mouse, as the factorial fit needs it.
zn_allosome <- function(pm) {
  md <- utils::read.csv(ZN_METADATA)
  md$mouse <- gsub("_", "-", md$sequencing_name, fixed = TRUE)
  index <- match(pm$mouse, md$mouse)
  stopifnot(!anyNA(index), !anyNA(md$allosome_type))
  pm$allosome_type <- md$allosome_type[index]
  pm$group <- md$group[index]
  # The metadata must agree with the gonad this workflow already carries, and the group label
  # must be the two factors it claims to be; 48 mice are listed and the 5 XYT-WT are not scored.
  stopifnot(all(pm$group == paste0(pm$allosome_type, substr(pm$gonadal_type, 1L, 1L))),
    setequal(unique(pm$group), ZN_CELLS))
  pm$gonad <- factor(pm$gonadal_type, levels = c("Ovaries", "Testes"))
  pm$chromosome <- factor(pm$allosome_type, levels = c("XX", "XY"))
  pm$group <- factor(pm$group, levels = ZN_CELLS)
  pm
}

# One composition measure of one score, as the Workflow 18 design: ~ gonad * chromosome with
# sum contrasts, read out over the four cell means so that neither factor is weighted by the
# other's cell sizes. Returns one row per contrast.
zn_factorial_fit <- function(d, metric) {
  y <- d[[metric]]
  stopifnot(is.numeric(y), !anyNA(y), nrow(d) == 43L, !anyDuplicated(d$mouse))
  fit <- stats::lm(y ~ gonad * chromosome, data = d,
    contrasts = list(gonad = stats::contr.sum, chromosome = stats::contr.sum))
  stopifnot(identical(names(stats::coef(fit)),
    c("(Intercept)", "gonad1", "chromosome1", "gonad1:chromosome1")))
  means <- tapply(y, d$group, mean)[ZN_CELLS]
  sizes <- tapply(y, d$group, length)[ZN_CELLS]
  sigma <- summary(fit)$sigma
  df <- fit$df.residual
  # Signs: gonad is testes minus ovaries, chromosome is XY minus XX, as Workflow 18 defines them.
  contrasts <- list(
    gonad = c(XXO = -.5, XXT = .5, XYO = -.5, XYT = .5),
    chromosome = c(XXO = -.5, XXT = -.5, XYO = .5, XYT = .5),
    interaction = c(XXO = 1, XXT = -1, XYO = -1, XYT = 1),
    gonad_within_XX = c(XXO = -1, XXT = 1, XYO = 0, XYT = 0),
    gonad_within_XY = c(XXO = 0, XXT = 0, XYO = -1, XYT = 1),
    chromosome_within_ovaries = c(XXO = -1, XXT = 0, XYO = 1, XYT = 0),
    chromosome_within_testes = c(XXO = 0, XXT = -1, XYO = 0, XYT = 1))
  critical <- stats::qt(.975, df)
  # The effect each contrast could have found at 80% power, two-sided, at this residual spread.
  power_multiple <- critical + stats::qt(.80, df)
  rows <- do.call(rbind, lapply(names(contrasts), function(term) {
    weights <- contrasts[[term]][ZN_CELLS]
    estimate <- sum(weights * means)
    se <- sigma * sqrt(sum(weights^2 / sizes))
    t <- estimate / se
    marginal <- switch(term,
      gonad = stats::wilcox.test(y[d$gonad == "Testes"], y[d$gonad == "Ovaries"])$p.value,
      chromosome = stats::wilcox.test(y[d$chromosome == "XY"], y[d$chromosome == "XX"])$p.value,
      NA_real_)
    data.frame(term = term, estimate = estimate, se = se,
      ci_low = estimate - critical * se, ci_high = estimate + critical * se,
      t = t, df = df, p = 2 * stats::pt(-abs(t), df), p_wilcoxon_marginal = marginal,
      residual_sd = sigma, detectable_effect_80pct = power_multiple * se)
  }))
  # The cell-mean contrasts must reproduce the sum-coded fit exactly, as in Workflow 18.
  index <- match(c("gonad", "chromosome", "interaction"), rows$term)
  stopifnot(all.equal(rows$estimate[index], unname(stats::coef(fit)[2:4] * c(-2, -2, 4)), tolerance = 1e-10),
    all.equal(rows$p[index], unname(summary(fit)$coefficients[2:4, 4]), tolerance = 1e-10))
  cbind(metric = metric, n_mice = nrow(d), n_XXO = sizes[["XXO"]], n_XXT = sizes[["XXT"]],
    n_XYO = sizes[["XYO"]], n_XYT = sizes[["XYT"]], mean_XXO = means[["XXO"]], mean_XXT = means[["XXT"]],
    mean_XYO = means[["XYO"]], mean_XYT = means[["XYT"]], rows)
}

zn_chromosome_tests <- function(pm) {
  scores <- unique(pm$score)
  tests <- do.call(rbind, lapply(scores, function(score) {
    d <- pm[pm$score == score, ]
    do.call(rbind, lapply(names(ZN_METRICS), function(metric)
      cbind(score = score, zn_factorial_fit(d, metric))))
  }))
  rownames(tests) <- NULL
  # Tie the new table to the saved one: the marginal gonadal Wilcoxon of each score and metric
  # is the test rescore_summary.csv already reports, so a stale input fails here.
  saved <- utils::read.csv(ZN_RESCORE)
  for (score in scores) {
    row <- saved[saved$score == score, ]
    stopifnot(nrow(row) == 1L)
    for (pair in list(c("pc_all", "p_pc_all"), c("pp_all", "p_pp_all"),
      c("pc_assigned", "p_pc_assigned"), c("assignable", "p_assignable"))) {
      got <- tests$p_wilcoxon_marginal[tests$score == score & tests$metric == pair[1] & tests$term == "gonad"]
      stopifnot(length(got) == 1L, all.equal(got, row[[pair[2]]], tolerance = 1e-10))
    }
  }
  tests
}

zn_cell_means <- function(pm) {
  rows <- lapply(names(ZN_METRICS), function(metric) {
    split_by <- list(score = pm$score, group = pm$group)
    aggregated <- stats::aggregate(pm[[metric]], split_by, function(x)
      c(n = length(x), mean = mean(x), sd = stats::sd(x), median = stats::median(x)))
    out <- data.frame(aggregated[, c("score", "group")], metric = metric, aggregated$x)
    out[order(out$score, out$group), ]
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out[order(out$score, out$metric, out$group), ]
}

# Plain, plotmath-free p for an in-panel bracket, as the repository writes it elsewhere.
zn_p_label <- function(p) if (p < .001) "p < 0.001" else sprintf("p = %.3f", p)

# Figure S19D. Four Core Genotypes on the x axis, grouped by chromosome so that the two
# contiguous pairs are the gonadal comparison and the two halves are the chromosomal one;
# every mouse is a point, the bar is the group mean the model compares, and each bracket spans
# exactly the contrast whose p it carries. Gonadal colour only: position carries chromosome.
zn_chromosome_panel <- function(pm, tests) {
  colours <- get_color_palette("gonadal")
  d <- pm[pm$score %in% names(ZN_PANEL_SCORES), ]
  d$facet <- factor(ZN_PANEL_SCORES[d$score], levels = unname(ZN_PANEL_SCORES))
  d$x <- as.integer(d$group)
  d$value <- d[[ZN_PANEL_METRIC]]
  means <- stats::aggregate(list(value = d$value), list(facet = d$facet, x = d$x), mean)
  statistic <- function(score, term) {
    row <- tests[tests$score == score & tests$metric == ZN_PANEL_METRIC & tests$term == term, ]
    stopifnot(nrow(row) == 1L)
    row
  }
  top <- max(d$value)
  step <- .055
  brackets <- do.call(rbind, lapply(names(ZN_PANEL_SCORES), function(score) {
    rows <- list(
      list(term = "gonad_within_XX", from = 1, to = 2, level = 1),
      list(term = "gonad_within_XY", from = 3, to = 4, level = 1),
      list(term = "chromosome", from = 1.5, to = 3.5, level = 2))
    do.call(rbind, lapply(rows, function(r) {
      row <- statistic(score, r$term)
      data.frame(facet = ZN_PANEL_SCORES[[score]], from = r$from, to = r$to,
        y = top + r$level * step, label = zn_p_label(row$p))
    }))
  }))
  brackets$facet <- factor(brackets$facet, levels = unname(ZN_PANEL_SCORES))
  arms <- data.frame(facet = rep(brackets$facet, each = 4L),
    id = rep(seq_len(nrow(brackets)), each = 4L),
    x = as.vector(rbind(brackets$from, brackets$from, brackets$to, brackets$to)),
    y = as.vector(rbind(brackets$y - .012, brackets$y, brackets$y, brackets$y - .012)))
  # Colour key as two coloured words in the empty bottom-left corner, not a legend box.
  key <- data.frame(facet = factor(unname(ZN_PANEL_SCORES)[1], levels = unname(ZN_PANEL_SCORES)),
    label = c("Ovaries", "Testes"), vjust = c(-2.0, -.7),
    colour = unname(colours[c("Ovaries", "Testes")]))
  plot <- ggplot2::ggplot(d, ggplot2::aes(x, value)) +
    ggplot2::geom_hline(yintercept = .5, linetype = "dashed", linewidth = msp_linewidth(.2), colour = "grey60") +
    ggplot2::geom_point(ggplot2::aes(colour = gonadal_type), size = .9, stroke = 0,
      position = ggplot2::position_jitter(width = .17, height = 0, seed = 1L)) +
    ggplot2::geom_segment(data = means, ggplot2::aes(x = x - .3, xend = x + .3, y = value, yend = value),
      inherit.aes = FALSE, linewidth = msp_linewidth(.8), colour = "black") +
    ggplot2::geom_path(data = arms, ggplot2::aes(x, y, group = id), inherit.aes = FALSE,
      linewidth = msp_linewidth(.5), colour = "black") +
    ggplot2::geom_text(data = brackets, ggplot2::aes((from + to) / 2, y, label = label),
      inherit.aes = FALSE, vjust = -.45, size = 7, size.unit = "pt", family = "Arial") +
    ggplot2::geom_text(data = key, ggplot2::aes(x = -Inf, y = -Inf, label = label, vjust = vjust),
      inherit.aes = FALSE, colour = key$colour, hjust = -.3, size = 7, size.unit = "pt",
      family = "Arial") +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq_along(ZN_CELLS), labels = ZN_CELLS,
      limits = c(.45, 4.55), expand = ggplot2::expansion(mult = 0)) +
    ggplot2::scale_y_continuous(labels = msp_minus,
      expand = ggplot2::expansion(mult = c(.06, .14))) +
    ggplot2::facet_wrap(~facet, nrow = 1L) +
    ggplot2::labs(x = msp_axis_title("Four Core Genotypes", "(XX or XY, ovaries or testes)"),
      y = msp_axis_title("Pericentral", "fraction of hepatocyte nuclei")) +
    msp_theme(8) +
    ggplot2::theme(axis.text = ggplot2::element_text(size = 7, colour = "black"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 7),
      panel.spacing.x = grid::unit(4, "mm"))
  # The bracket a reader sees must be the number in the saved table, the drawn points must stay
  # inside the axis the brackets sit above, and the corner the colour key occupies must be empty:
  # the two left-hand genotypes of the published facet keep clear of the bottom tenth of the range.
  span <- diff(range(d$value))
  corner <- d$facet == ZN_PANEL_SCORES[["published30"]] & d$x <= 2L
  stopifnot(nrow(brackets) == 6L, max(arms$y) < max(d$value) + 3 * step,
    min(d$value[corner]) > min(d$value) + .10 * span,
    identical(brackets$label[brackets$facet == ZN_PANEL_SCORES[["published30"]]],
      c(zn_p_label(statistic("published30", "gonad_within_XX")$p),
        zn_p_label(statistic("published30", "gonad_within_XY")$p),
        zn_p_label(statistic("published30", "chromosome")$p))))
  plot
}

run_zonation_chromosomal_sex <- function(args) {
  usage <- paste("Usage: Rscript scripts/workflows/29_zonation_sex_neutral_markers.R",
    "--chromosomal-sex [--validate-only | --output=FRESH_DIR]")
  args <- setdiff(args, "--chromosomal-sex")
  validate <- identical(args, "--validate-only")
  if (!validate && !(length(args) == 1L && startsWith(args, "--output="))) stop(usage, call. = FALSE)
  stopifnot(file.exists(ZN_COMPOSITION), file.exists(ZN_RESCORE), file.exists(ZN_METADATA))
  source("scripts/config/plotting_themes.R")
  source("scripts/reports/manuscript_panel_io.R")
  pm <- zn_allosome(utils::read.csv(ZN_COMPOSITION))
  tests <- zn_chromosome_tests(pm)
  means <- zn_cell_means(pm)
  headline <- tests[tests$score == "published30" & tests$metric == ZN_PANEL_METRIC &
    tests$term %in% c("gonad", "chromosome", "interaction"), ]
  print(headline[, c("term", "estimate", "ci_low", "ci_high", "t", "p", "detectable_effect_80pct")],
    row.names = FALSE, digits = 3)
  panel <- zn_chromosome_panel(pm, tests)
  if (validate) {
    message("Inputs present; ", nrow(tests), " contrasts over ", length(unique(pm$score)),
      " scores. Nothing written.")
    return(invisible(TRUE))
  }
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(paste0(".", basename(output), "-"), tmpdir = dirname(output))
  dir.create(file.path(staging, "tables"), recursive = TRUE)
  dir.create(file.path(staging, "panels"))
  w <- function(x, f) utils::write.csv(x, file.path(staging, "tables", f), row.names = FALSE)
  w(tests, "chromosomal_sex_tests.csv")
  w(means, "chromosomal_sex_cell_means.csv")
  w(pm[, c("score", "mouse", "group", "gonadal_type", "allosome_type", "n_nuclei", "n_pc", "n_pp",
    "n_assigned", names(ZN_METRICS))], "chromosomal_sex_per_mouse.csv")
  # 148 x 54 mm: the width Figure S19's other panels use, and the least height that still reads,
  # because this panel is the fourth on a page that is already the tallest in the supplement.
  manuscript_panel_graphics(panel, file.path(staging, "panels", "FigureS19D"), 148, 54)
  paths <- c(ZN_COMPOSITION, ZN_RESCORE, ZN_METADATA)
  utils::write.csv(data.frame(path = paths,
    sha256 = vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    file.path(staging, "input_provenance.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "session_info.txt"))
  if (file.exists(output) || !file.rename(staging, output)) stop("Could not publish to fresh directory: ", output)
  message("Wrote the chromosomal-sex composition tests and Figure S19D to ", output)
}

run_zonation_sex_neutral <- function(args = commandArgs(TRUE)) {
  usage <- paste("Usage: Rscript scripts/workflows/29_zonation_sex_neutral_markers.R",
    "[--chromosomal-sex] --validate-only | --output=FRESH_DIR")
  if (identical(args, "--help")) return(cat(usage, "\n"))
  if ("--chromosomal-sex" %in% args) return(run_zonation_chromosomal_sex(args))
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
