#!/usr/bin/env Rscript
# Workflow 29: is the gonadal pericentral shift (Figure 5A) driven by sex-biased
# zonation markers? Rescores every FCG hepatocyte nucleus with marker sets that
# exclude sex-biased markers and repeats the Figure 5A / Table S22 composition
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
# Second step: --chromosomal-sex (chromosomal_sex_zone_share)
#   Figure 5A reports the pericentral shift against gonadal sex only. In a Four Core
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
#   Figure 5A quotes a Wilcoxon; the gonadal ones must reproduce rescore_summary.csv exactly
#   and the run stops if they do not.
#   The cells hold 10-11 mice, so a null here is a weak null: detectable_effect_80pct gives
#   the effect each contrast could have found at 80% power, and the confidence interval says
#   what the data exclude. Rerun this step after any rerun of the heavy step above.
#
# Third step: --nuclear-ploidy (Figure S14D)
#   Figure 5A counts nuclei. Goldfarb et al. 2022 point out that binucleated hepatocytes are
#   more common in female liver and would be counted twice, so a female excess of pericentral
#   nuclei could reflect ploidy rather than zonation. That needs 2n nuclei to be the more
#   pericentral ones. This step tests it in nuclei sorted by DNA content into 2n and 4n
#   fractions from eight livers (Workflow 00g), paired within animal, and reads the same eight
#   animals' unsorted nuclei from the standard-diet arm of the chronic Western diet cohort.
#   Reads only tracked per-nucleus calls; seconds to run.
#
#   The main measure, and the one drawn, is the pericentral and the periportal share of the
#   zone-assigned nuclei, which add up to 100%. Of ALL hepatocyte nuclei, 2n nuclei are left
#   without a zone far more often than 4n nuclei, and most of the pericentral difference on that
#   denominator is this difference in assignment; the periportal and unassigned shares are in the
#   tests table beside it.
#
#     Rscript scripts/workflows/29_zonation_sex_neutral_markers.R --nuclear-ploidy --output=FRESH_DIR
#
#   Sorting measures nuclear ploidy, not binucleation: a binucleated hepatocyte gives two 2n
#   nuclei, but so do two mononucleated ones. Sorting was stopped per sample, so the total number
#   of nuclei (2n + 4n) differs between mice for technical reasons and is not compared; within a
#   sample the 2n:4n proportion is unbiased at the sorter (James, 25 December 2026). It is not
#   kept in the sequenced nuclei: 8 wells per mouse were loaded with 2n and 4 with 4n nuclei, by
#   design (plan of Workflow 00g), so no 2n:4n share is reported here.
#
#   One part of the pericentral zone runs the other way. Nuclei with high Glul, the marker of the
#   hepatocytes next to the central vein, are more frequent among 2n nuclei; they are counted at
#   equal depth in nuclear_ploidy_glul.csv. The unsorted nuclei were scored in
#   their own cohort (28 mice), so their fractions are compared between the sexes only, never
#   with the sorted ones. With four animals per sex, the sex tests are descriptive.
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
# Drawn in chromosomal_sex_zone_share: the measure Figure 5A leads with, under the published score and
# under the primary sex-neutral score. The rest stay in the table.
ZN_PANEL_METRIC <- "pc_all"
ZN_PANEL_SCORES <- c(published30 = "Published markers (Figure 5A)",
  neutralWF02_filtered = "Sex-neutral markers")

# --nuclear-ploidy reads only tracked files.
ZN_SORTED <- "data/cohorts/ploidy_sorted/zonation_score_per_nucleus.csv.gz"
ZN_SORTED_SPACES <- "data/cohorts/ploidy_sorted/per_mouse_zonation.csv"
ZN_SORTED_GLUL <- "data/cohorts/ploidy_sorted/glul_counts_per_nucleus.csv.gz"
ZN_GLUL_DEPTH <- 1000L      # UMIs every nucleus is brought down to
ZN_GLUL_HIGH <- 2L          # Glul counts at that depth
ZN_UNSORTED <- "data/cohorts/cf453/reprocessed/zonation_score_per_nucleus.csv.gz"
ZN_CHROMOSOME_TESTS <- file.path("results/current/04_pericentral_and_periportal_hepatocyte_bias",
  "zonation_chromosomal_sex/tables/chromosomal_sex_tests.csv")
# UMI strata in which both fractions of every animal hold at least 50 nuclei.
ZN_DEPTH_BREAKS <- c(500, 1000, 1500, 2000, 3000, 5000)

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

# ---------------------------------------------------------------- chromosomal sex (chromosomal_sex_zone_share)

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

# chromosomal_sex_zone_share. Four Core Genotypes on the x axis, grouped by chromosome so that the two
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
      y = msp_axis_title("Pericentral", "fraction of nuclei")) +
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
  # 148 x 54 mm: the width the figure's other panels use, and the least height that still reads,
  # because this panel is the fourth on a page that is already the tallest in the supplement.
  manuscript_panel_graphics(panel, file.path(staging, "panels", "chromosomal_sex_zone_share"), 148, 54)
  paths <- c(ZN_COMPOSITION, ZN_RESCORE, ZN_METADATA)
  utils::write.csv(data.frame(path = paths,
    sha256 = vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    file.path(staging, "input_provenance.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "session_info.txt"))
  if (file.exists(output) || !file.rename(staging, output)) stop("Could not publish to fresh directory: ", output)
  message("Wrote the chromosomal-sex composition tests and chromosomal_sex_zone_share to ", output)
}

# ---------------------------------------------------------------- nuclear ploidy (S14D)

# Per-animal composition from per-nucleus calls, in the columns zn_composition() uses.
zn_ploidy_composition <- function(mouse, sex, fraction, call) {
  stopifnot(all(call %in% c("Pericentral", "Periportal", NA)), !anyNA(mouse), !anyNA(sex))
  keys <- data.frame(mouse, sex, fraction)
  counts <- stats::aggregate(list(n_nuclei = rep(1L, nrow(keys)), n_pc = call %in% "Pericentral",
    n_pp = call %in% "Periportal"), keys, sum)
  counts$n_assigned <- counts$n_pc + counts$n_pp
  counts <- zn_ploidy_shares(counts)
  counts[order(counts$fraction, counts$mouse), ]
}

# Shares of the assigned nuclei (pc + pp = 1) and of all hepatocyte nuclei (pc + pp + unassigned = 1).
zn_ploidy_shares <- function(d) {
  d$pc_assigned <- d$n_pc / d$n_assigned
  d$pp_assigned <- d$n_pp / d$n_assigned
  d$pc_all <- d$n_pc / d$n_nuclei
  d$pp_all <- d$n_pp / d$n_nuclei
  d$unassigned <- 1 - d$n_assigned / d$n_nuclei
  d
}

zn_sorted_nuclei <- function() {
  d <- utils::read.csv(gzfile(ZN_SORTED))
  d$zonation_type_score[d$zonation_type_score == ""] <- NA
  stopifnot(nrow(d) == 115800L, setequal(d$ploidy_group, c("2n", "4n")),
    identical(d$sex, d$recorded_sex), length(unique(d$mouse)) == 8L,
    identical(is.na(d$zonation_type_score), !d$scorable))
  d
}

# The standard-diet arm. The sorted animal mouseN is cf453-N (James, 25 December 2026); the
# recorded sex of all eight must agree, and all eight must be standard diet.
zn_unsorted_composition <- function(sorted) {
  d <- utils::read.csv(gzfile(ZN_UNSORTED))
  d <- d[d$group %in% c("female_sd", "male_sd"), ]
  d$zonation_type_score[d$zonation_type_score == ""] <- NA
  out <- zn_ploidy_composition(sub("cf453-", "mouse", d$cf453_id, fixed = TRUE),
    sub("_sd$", "", d$group), "unsorted", d$zonation_type_score)
  animals <- unique(sorted[c("mouse", "sex")])
  out$sorted_too <- out$mouse %in% animals$mouse
  stopifnot(nrow(out) == 14L, sum(out$sorted_too) == 8L,
    identical(out$sex[match(animals$mouse, out$mouse)], animals$sex))
  out
}

zn_test_row <- function(comparison, metric, scoring, test, group_1, group_2, x, y, n_greater = NA_integer_) {
  data.frame(comparison = comparison, metric = metric, scoring = scoring,
    test = if (is.na(n_greater)) "Welch t-test" else "paired t-test", group_1 = group_1, group_2 = group_2,
    n_1 = length(x), n_2 = length(y), mean_1 = mean(x), mean_2 = mean(y), difference = mean(x) - mean(y),
    ci_low = test$conf.int[1], ci_high = test$conf.int[2], t = unname(test$statistic),
    df = unname(test$parameter), p = test$p.value, n_animals_group_1_higher = n_greater)
}

# 4n against 2n within animal, for all eight and for each sex.
zn_ploidy_paired <- function(d, metric, scoring) {
  do.call(rbind, lapply(list(c("female", "male"), "female", "male"), function(sexes) {
    two <- d[d$fraction == "2n" & d$sex %in% sexes, ]
    four <- d[d$fraction == "4n" & d$sex %in% sexes, ]
    four <- four[match(two$mouse, four$mouse), ]
    stopifnot(!anyNA(four$mouse), nrow(two) == 4L * length(sexes))
    zn_test_row(paste("4n versus 2n,", if (length(sexes) == 2L) "all animals" else sexes), metric, scoring,
      stats::t.test(four[[metric]], two[[metric]], paired = TRUE), "4n", "2n", four[[metric]], two[[metric]],
      sum(four[[metric]] > two[[metric]]))
  }))
}

zn_ploidy_sex <- function(d, label, metric, scoring) {
  f <- d[[metric]][d$sex == "female"]; m <- d[[metric]][d$sex == "male"]
  zn_test_row(paste("female versus male,", label), metric, scoring, stats::t.test(f, m), "female", "male", f, m)
}

# Each animal's 4n share minus its 2n share, to ask whether the sexes differ in it.
zn_ploidy_change <- function(d, metric) {
  two <- d[d$fraction == "2n", ]; four <- d[d$fraction == "4n", ]
  four <- four[match(two$mouse, four$mouse), ]
  stopifnot(nrow(two) == 8L, !anyNA(four$mouse), identical(two$sex, four$sex))
  two[[metric]] <- four[[metric]] - two[[metric]]
  two
}

zn_ploidy_tests <- function(sorted, unsorted, spaces) {
  metrics <- c("pc_assigned", "pp_assigned", "pc_all", "pp_all", "unassigned")
  do.call(rbind, lapply(metrics, function(metric) rbind(
    do.call(rbind, lapply(c("primary", "depth_matched", "within_fraction"), function(space) {
      d <- if (space == "primary") sorted else spaces[spaces$score_space == space, ]
      rbind(zn_ploidy_paired(d, metric, space),
        zn_ploidy_sex(d[d$fraction == "2n", ], "2n nuclei", metric, space),
        zn_ploidy_sex(d[d$fraction == "4n", ], "4n nuclei", metric, space),
        zn_ploidy_sex(zn_ploidy_change(d, metric), "4n minus 2n", metric, space))
    })),
    zn_ploidy_sex(unsorted[unsorted$sorted_too, ], "unsorted nuclei of the sorted animals", metric, "cohort"),
    zn_ploidy_sex(unsorted, "unsorted nuclei, all standard-diet animals", metric, "cohort"))))
}

# 4n nuclei carry more UMIs, so the contrast is repeated between nuclei of the same depth.
zn_ploidy_by_depth <- function(nuclei) {
  labels <- paste0(utils::head(ZN_DEPTH_BREAKS, -1L), "-", ZN_DEPTH_BREAKS[-1L] - 1)
  nuclei$stratum <- cut(nuclei$nCount_RNA, ZN_DEPTH_BREAKS, labels = labels, right = FALSE)
  do.call(rbind, lapply(labels, function(stratum) {
    n <- nuclei[nuclei$stratum %in% stratum, ]
    d <- zn_ploidy_composition(n$mouse, n$sex, n$ploidy_group, n$zonation_type_score)
    stopifnot(min(d$n_nuclei) >= 50L)
    do.call(rbind, lapply(c("pc_assigned", "pc_all", "pp_all", "unassigned"), function(metric)
      cbind(umi = stratum, smallest_library = min(d$n_nuclei), zn_ploidy_paired(d, metric, "primary")[1L, ])))
  }))
}

# Glul-high nuclei at equal depth. The chance that a nucleus keeps at least ZN_GLUL_HIGH of its
# Glul counts when it is brought down to ZN_GLUL_DEPTH UMIs without replacement is hypergeometric,
# so the share is an exact expectation and needs no random draw. Shallower nuclei are left out.
zn_ploidy_glul <- function(nuclei) {
  counts <- utils::read.csv(gzfile(ZN_SORTED_GLUL))
  stopifnot(!anyDuplicated(counts$cell), all(counts$cell %in% nuclei$X), all(counts$glul > 0))
  nuclei$glul <- 0L
  nuclei$glul[match(counts$cell, nuclei$X)] <- counts$glul
  n <- nuclei[nuclei$nCount_RNA >= ZN_GLUL_DEPTH, ]
  n$high <- stats::phyper(ZN_GLUL_HIGH - 1L, n$glul, n$nCount_RNA - n$glul, ZN_GLUL_DEPTH, lower.tail = FALSE)
  pc <- n$zonation_type_score %in% "Pericentral"
  share <- function(rows) stats::aggregate(list(value = n$high[rows], n = rep(1, sum(rows))),
    list(mouse = n$mouse[rows], sex = n$sex[rows], fraction = n$ploidy_group[rows]), sum)
  all <- share(rep(TRUE, nrow(n))); zone <- share(pc)
  stopifnot(nrow(all) == 16L, identical(all[1:3], zone[1:3]), min(zone$n) >= 100L)
  data.frame(all[1:3], n_nuclei = all$n, n_pc = zone$n, glul_high_all = all$value / all$n,
    glul_high_pc = zone$value / zone$n)
}

# How many points more 4n nuclei the female livers would need for ploidy alone to give the
# gonadal difference in pericentral share of the Four Core Genotypes cohort (Workflow 29
# --chromosomal-sex, published score), if the 4n-2n difference measured here held in that cohort.
# One row per measure, each set against the sex difference on the same denominator, so the 4n share
# meant is that of the assigned nuclei or of all hepatocyte nuclei. The interval carries the
# uncertainty of the 4n-2n difference only, and is open where that difference could be zero.
zn_composition_needed <- function(tests) {
  saved <- utils::read.csv(ZN_CHROMOSOME_TESTS)
  do.call(rbind, lapply(c("pc_assigned", "pc_all"), function(metric) {
    gonad <- saved[saved$score == "published30" & saved$metric == metric & saved$term == "gonad", ]
    stopifnot(nrow(gonad) == 1L, gonad$ci_high < 0)
    d <- tests[tests$comparison == "4n versus 2n, all animals" & tests$metric == metric, ]
    needed <- function(change) ifelse(change > 0, -gonad$estimate / change, Inf)
    data.frame(metric = metric, scoring = d$scoring, sex_difference = -gonad$estimate,
      sex_difference_ci_low = -gonad$ci_high, sex_difference_ci_high = -gonad$ci_low,
      difference_4n_2n = d$difference, ci_low_4n_2n = d$ci_low, ci_high_4n_2n = d$ci_high,
      female_4n_excess_needed = needed(d$difference), needed_at_ci_high = needed(d$ci_high),
      needed_at_ci_low = needed(d$ci_low))
  }))
}

# Figure S14D. Pericentral and periportal share of the zone-assigned nuclei, each animal's 2n and
# 4n nuclei joined by a line. Points are animals, bars the means the paired test compares. The two
# halves mirror each other because the shares add up to 100%, so they carry the same p.
zn_ploidy_panel <- function(sorted, tests) {
  colours <- stats::setNames(unname(get_color_palette("gonadal")[c("Ovaries", "Testes")]), c("female", "male"))
  metrics <- c(pc_assigned = "Pericentral", pp_assigned = "Periportal")
  # The sexes stand side by side within each fraction, so every animal can be seen.
  d <- do.call(rbind, lapply(names(metrics), function(metric)
    data.frame(sorted[c("mouse", "sex")], facet = metrics[[metric]], value = 100 * sorted[[metric]],
      x = ifelse(sorted$fraction == "2n", 1, 2) + ifelse(sorted$sex == "female", -.07, .07))))
  d$facet <- factor(d$facet, levels = unname(metrics))
  means <- stats::aggregate(list(value = d$value), list(facet = d$facet, x = round(d$x)), mean)
  p <- vapply(names(metrics), function(metric) {
    value <- tests$p[tests$comparison == "4n versus 2n, all animals" & tests$metric == metric &
      tests$scoring == "primary"]
    stopifnot(length(value) == 1L)
    value
  }, numeric(1L))
  stopifnot(nrow(d) == 32L, isTRUE(all.equal(p[[1L]], p[[2L]])))
  brackets <- data.frame(facet = factor(unname(metrics), levels = unname(metrics)), y = max(d$value) + 5,
    label = vapply(p, zn_p_label, character(1L)))
  arms <- data.frame(facet = rep(brackets$facet, each = 4L), x = c(1, 1, 2, 2),
    y = rep(brackets$y, each = 4L) + c(-1.4, 0, 0, -1.4))
  key <- data.frame(facet = brackets$facet[1L], label = c("Female", "Male"), y = c(33, 26.5),
    colour = unname(colours[c("female", "male")]))
  # The corner that holds the colour key is empty, and every point is inside the axis.
  stopifnot("A point of Figure S14D is outside its axis" = min(d$value) > 20 && max(d$value) < 80,
    "A point of Figure S14D is under the colour key" =
      min(d$value[d$facet == "Pericentral" & d$x > 1.5]) > 45)
  ggplot2::ggplot(d, ggplot2::aes(x, value)) +
    ggplot2::geom_hline(yintercept = 50, linetype = "dashed", linewidth = msp_linewidth(.2), colour = "grey60") +
    ggplot2::geom_line(ggplot2::aes(group = mouse, colour = sex), linewidth = msp_linewidth(.4)) +
    ggplot2::geom_point(ggplot2::aes(colour = sex), size = .9, stroke = 0) +
    ggplot2::geom_segment(data = means, ggplot2::aes(x = x - .25, xend = x + .25, y = value, yend = value),
      inherit.aes = FALSE, linewidth = msp_linewidth(.8), colour = "black") +
    ggplot2::geom_path(data = arms, ggplot2::aes(x, y, group = facet), inherit.aes = FALSE,
      linewidth = msp_linewidth(.5), colour = "black") +
    ggplot2::geom_text(data = brackets, ggplot2::aes(1.5, y, label = label), inherit.aes = FALSE,
      vjust = -.45, size = 7, size.unit = "pt", family = "Arial") +
    ggplot2::geom_text(data = key, ggplot2::aes(2.45, y, label = label), inherit.aes = FALSE,
      colour = key$colour, hjust = 1, size = 7, size.unit = "pt", family = "Arial") +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_x_continuous(breaks = 1:2, labels = c("2n", "4n"), limits = c(.5, 2.5),
      expand = ggplot2::expansion(mult = 0)) +
    ggplot2::scale_y_continuous(breaks = seq(20, 80, 20), limits = c(20, NA),
      expand = ggplot2::expansion(mult = c(0, .14))) +
    ggplot2::facet_wrap(~facet, nrow = 1L) +
    ggplot2::labs(x = msp_axis_title("Nuclear ploidy", "(8 livers)"),
      y = msp_axis_title("Zone-assigned", "nuclei (%)")) +
    msp_theme(8) +
    ggplot2::theme(axis.text = ggplot2::element_text(size = 7, colour = "black"),
      strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 7),
      panel.spacing.x = grid::unit(2, "mm"))
}

run_zonation_nuclear_ploidy <- function(args) {
  usage <- paste("Usage: Rscript scripts/workflows/29_zonation_sex_neutral_markers.R",
    "--nuclear-ploidy [--validate-only | --output=FRESH_DIR]")
  args <- setdiff(args, "--nuclear-ploidy")
  validate <- identical(args, "--validate-only")
  if (!validate && !(length(args) == 1L && startsWith(args, "--output="))) stop(usage, call. = FALSE)
  paths <- c(ZN_SORTED, ZN_SORTED_SPACES, ZN_SORTED_GLUL, ZN_UNSORTED, ZN_CHROMOSOME_TESTS)
  stopifnot(all(file.exists(paths)))
  source("scripts/config/plotting_themes.R")
  source("scripts/reports/manuscript_panel_io.R")
  nuclei <- zn_sorted_nuclei()
  sorted <- zn_ploidy_composition(nuclei$mouse, nuclei$sex, nuclei$ploidy_group, nuclei$zonation_type_score)
  unsorted <- zn_unsorted_composition(sorted)
  # Workflow 00g's own per-animal table supplies the two rescored spaces; its primary space must
  # be the composition counted here from the nuclei.
  spaces <- utils::read.csv(ZN_SORTED_SPACES)
  spaces$fraction <- spaces$ploidy_group
  spaces <- zn_ploidy_shares(spaces)
  primary <- spaces[spaces$score_space == "primary", ]
  index <- match(paste(sorted$mouse, sorted$fraction), paste(primary$mouse, primary$fraction))
  stopifnot(nrow(sorted) == 16L, !anyNA(index), all.equal(sorted$pc_all, primary$pc_all[index], tolerance = 1e-12),
    all.equal(sorted$pc_assigned, primary$pc_assigned[index], tolerance = 1e-12))
  tests <- zn_ploidy_tests(sorted, unsorted, spaces)
  depth <- zn_ploidy_by_depth(nuclei)
  needed <- zn_composition_needed(tests)
  glul <- zn_ploidy_glul(nuclei)
  glul_tests <- do.call(rbind, lapply(c("glul_high_all", "glul_high_pc"), function(metric)
    zn_ploidy_paired(glul, metric, "equal_depth")))
  print(glul_tests[c("metric", "comparison", "mean_1", "mean_2", "difference", "ci_low", "ci_high", "p",
    "n_animals_group_1_higher")], row.names = FALSE, digits = 3)
  print(tests[tests$test == "paired t-test" & tests$scoring == "primary", c("metric", "comparison", "mean_1", "mean_2", "difference", "ci_low",
    "ci_high", "p", "n_animals_group_1_higher")], row.names = FALSE, digits = 3)
  print(needed, row.names = FALSE, digits = 3)
  panel <- zn_ploidy_panel(sorted, tests)
  if (validate) {
    message("Inputs present; ", nrow(tests), " tests. Nothing written.")
    return(invisible(TRUE))
  }
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(paste0(".", basename(output), "-"), tmpdir = dirname(output))
  dir.create(file.path(staging, "tables"), recursive = TRUE)
  dir.create(file.path(staging, "panels"))
  w <- function(x, f) utils::write.csv(x, file.path(staging, "tables", f), row.names = FALSE)
  w(rbind(cbind(sorted, sorted_too = TRUE), unsorted), "nuclear_ploidy_per_mouse.csv")
  w(tests, "nuclear_ploidy_tests.csv")
  w(depth, "nuclear_ploidy_by_depth.csv")
  w(needed, "nuclear_ploidy_composition_needed.csv")
  w(glul, "nuclear_ploidy_glul_per_mouse.csv")
  w(glul_tests, "nuclear_ploidy_glul.csv")
  # 50 x 54 mm: fills the row that S14C leaves open, so the page keeps its height.
  manuscript_panel_graphics(panel, file.path(staging, "panels", "FigureS14D"), 50, 54)
  utils::write.csv(data.frame(path = paths,
    sha256 = vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    file.path(staging, "input_provenance.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "session_info.txt"))
  if (file.exists(output) || !file.rename(staging, output)) stop("Could not publish to fresh directory: ", output)
  message("Wrote the nuclear ploidy tests and Figure S14D to ", output)
}

run_zonation_sex_neutral <- function(args = commandArgs(TRUE)) {
  usage <- paste("Usage: Rscript scripts/workflows/29_zonation_sex_neutral_markers.R",
    "[--chromosomal-sex | --nuclear-ploidy] --validate-only | --output=FRESH_DIR")
  if (identical(args, "--help")) return(cat(usage, "\n"))
  if ("--chromosomal-sex" %in% args) return(run_zonation_chromosomal_sex(args))
  if ("--nuclear-ploidy" %in% args) return(run_zonation_nuclear_ploidy(args))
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

  # Values cited in the manuscript (Figure 5A) and the reviewer response.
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
