### Rxra lowers two phosphatidic acids without touching the Pld1 transcript ###
#
# Candidate main-figure panel, drafted 25 December 2026. What it is for.
#
# The COSMOS network draws the route Rxra -> Pld1 -> PA: Rxra raises the Pld1
# transcript, phospholipase D1 cuts phosphatidylcholine to phosphatidic acid, and
# the phosphatidic acids are the measured output. The CSB336 knockdown round tests
# every link of that route in primary hepatocytes, and it splits in two:
#
#   The output moves.      Knocking Rxra down lowers both measured phosphatidic
#                          acids further than any of the other four arms, and
#                          further than the shared transfection response
#                          (csb336_prespecified_readouts.csv, panel PA3).
#   The intermediate does  The Pld1 transcript is unchanged in the Rxra arm
#   not.                   (+0.12, BH 0.20), while the two Pld1 siRNA arms cut it
#                          by more than fourfold. The readout can see a change in
#                          Pld1; there is none to see here.
#
# So the modelled edge Rxra -> Pld1 is not supported as drawn, and the repository
# already says so: FigureS15B_edges.csv carries Gene__Rxra -> Gene__Pld1 with
# style "unsupported" and knockdown_supported FALSE. The panel has to make both
# halves visible at once, because a reader shown only the lipid half would take
# the chain to be validated. That is why all five arms and both transcripts are
# drawn rather than the Rxra arm alone: the specificity and the broken link are
# things to be seen, not asserted.
#
# What the panel claims, exactly. Of the five arms, only the Rxra arm lowers BOTH
# phosphatidic acids beyond the response shared with the other knockdowns. It is
# not the only arm with an arm-specific PA response -- there are 21 of those at
# BH < 0.05 across the five arms, six of them in the Rxra arm and four in the
# Pla2g4a arm, and the Pla2g4a arm lowers PA(16:0_18:2) specifically too. The
# script asserts that count so the wording cannot drift away from the table.
#
# Columns 3 and 4 are the two controls a null result needs. Column 3 shows the
# Rxra siRNA worked (Rxra transcript -3.27, BH 3.1e-18; its regulon scores ULM
# -8.01, BH 7.9e-14 over 103 targets, rank 4 of 267 in Table S20d). Column 4
# shows the Pld1 readout works (both Pld1 arms, BH < 1e-12). Neither control is
# decoration: without them the unchanged Pld1 transcript in the Rxra arm would be
# uninterpretable.
#
# Everything is recomputed here from tracked repository inputs and asserted
# against the tracked tables to 1e-6, so a change to either fit fails the build
# instead of redrawing the panel quietly:
#   lipids      data/lipidomics/enzyme_kd_csb336_exp4_20261119/*_lipids.csv
#               + data/metabolomics/enzyme_knockdown/samples_csb336.csv, merged
#               and fitted exactly as scripts/reports/csb336_lipidomics_fit.R
#               does, checked against csb336_prespecified_readouts.csv and
#               csb336_arm_specific_effects.csv
#   transcripts data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_
#               length_scaled_csb336.tsv, fitted by assay_csb_counts/assay_csb_fit
#               (the Workflow 19 code that writes Table S20b), checked against
#               TableS20b row by row
#   regulon     TableS20d_knockdown_tf_regulon_activity.csv, read for the legend
#               numbers and asserted
#
# Style. First submission (docs/handoffs/2026-12-18_revision_panels_first_
# submission_style.md): msp_theme, Arial, 7 pt in-panel type, 0.2 pt axes, no
# boxed strips, the dashed zero line above the data, no legend box. The siRNA
# arms are named down the left in italic as the genes they target, with Rxra in
# the one colour the panel uses -- a coloured word, not a key. Red and blue are
# the paper's animal-sex colours and are not used here.
#
# The panel has no letter yet: it is written to results/figure_panels/_candidates/
# because Figure 3 already runs A-L and where it goes is James's call. When it is
# taken up it needs an entry in docs/manuscript_index.json, a row in
# panel_manifest.csv and a row in main_figure_layout.csv; see
# fcgl_paper/misc/rxra_pa_panel_20261225/REPORT.md for the three rows ready to paste.
#
# Run from the repository root:
#   Rscript scripts/reports/rxra_pa_pld1_panel.R [output_dir]

if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
suppressPackageStartupMessages({ library(limma); library(ggplot2) })
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/core/cyp2c38_reference.R")        # wp1_canonical_lipid
source("scripts/core/validation_enzyme_kd.R")     # ekd_merge, harmonised_lipid_class
source("scripts/reports/cohort_panel_io.R")       # cohort_csv
source("scripts/reports/cohort_panels_assay_transcripts.R")  # assay_csb_counts, assay_csb_fit

args <- commandArgs(trailingOnly = TRUE)
panel_dir <- if (length(args)) args[[1L]] else "results/figure_panels/_candidates"
table_dir <- if (length(args) > 1L) args[[2L]] else
  "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/tf_knockdown_csb336"
dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

SECTION <- "results/current/03_gonadal_sex_biased_regulatory_circuitry"
READOUTS <- file.path(SECTION, "in_vitro_validation/tf_knockdown_csb336/csb336_prespecified_readouts.csv")
SPECIFIC <- file.path(SECTION, "in_vitro_validation/tf_knockdown_csb336/csb336_arm_specific_effects.csv")
S20B <- file.path(SECTION, "supplementary_tables",
                  "TableS20b_csb336_Pld_Rxra_Cebpb_Pla2g4a_knockdowns_limma_vs_Neg2.csv")
S20D <- file.path(SECTION, "supplementary_tables", "TableS20d_knockdown_tf_regulon_activity.csv")
EDGES <- file.path(SECTION, "cosmos_manuscript_panels", "FigureS15B_edges.csv")
COUNTS <- "data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb336.tsv"
stopifnot("A tracked input of the Rxra/PA panel is missing" =
            all(file.exists(c(READOUTS, SPECIFIC, S20B, S20D, EDGES, COUNTS))))

TOL <- 1e-6
PA <- c("PA(16:0_18:2)", "PA(18:1_18:2)")
GENES <- c("Rxra", "Pld1")
# Rows top to bottom. Rxra first: it is the arm the panel is about.
ARM_ORDER <- c("Rxra", "Cebpb", "Pla2g4a", "Pld1", "Pld1_Pld2")
# The lipid fit names the arms with an underscore and the RNA fit with a plus.
ARM_RNA <- c(Rxra = "Rxra", Cebpb = "Cebpb", Pla2g4a = "Pla2g4a", Pld1 = "Pld1",
             Pld1_Pld2 = "Pld1 + Pld2")
# Okabe-Ito bluish green, the colour the CSB336 panels already give the Rxra arm
# (scripts/reports/cohort_panels_assay_transcripts.R). Red and blue are the
# paper's animal-sex colours and cannot be used for an siRNA arm.
RXRA <- "#009E73"
OTHER <- "black"
WELL <- "grey68"

## ---- 1. the lipid fit, rebuilt and checked ---------------------------------
CSB336_EXPECTED <- list(rows = c(neg = 538L, pos = 757L), kept = 803L, qc = c(neg = 7L, pos = 9L),
                        experiment = "enzyme_kd_csb336_exp4_20261119")
LIPID_ARMS <- c("Control", "Cebpb", "Rxra", "Pla2g4a", "Pld1", "Pld1_Pld2")
samples <- utils::read.csv("data/metabolomics/enzyme_knockdown/samples_csb336.csv", stringsAsFactors = FALSE)
stopifnot(nrow(samples) == 24L, setequal(samples$sirna, LIPID_ARMS),
          all(table(samples$sirna, samples$replicate_block) == 1L))
y <- ekd_merge(NULL, samples, CSB336_EXPECTED)$y
stopifnot(all(PA %in% rownames(y)), ncol(y) == 24L)

kd <- LIPID_ARMS[-1L]
design <- stats::model.matrix(~ 0 + factor(samples$sirna, levels = LIPID_ARMS) + factor(samples$replicate_block))
colnames(design) <- c(LIPID_ARMS, paste0("block", 2:4))
lipid_lm <- limma::lmFit(y, design)
lipid_fit <- limma::eBayes(limma::contrasts.fit(lipid_lm,
  limma::makeContrasts(contrasts = paste0(kd, "-Control"), levels = design)))
spec_fit <- limma::eBayes(limma::contrasts.fit(lipid_lm, limma::makeContrasts(
  contrasts = vapply(kd, function(g) sprintf("%s - (%s)/%d", g,
    paste(setdiff(kd, g), collapse = " + "), length(kd) - 1L), ""), levels = design)))

lipid_estimates <- do.call(rbind, lapply(seq_along(kd), function(i) {
  vs <- limma::topTable(lipid_fit, coef = i, number = Inf, sort.by = "none", adjust.method = "BH")
  sp <- limma::topTable(spec_fit, coef = i, number = Inf, sort.by = "none", adjust.method = "BH")
  j <- match(PA, rownames(y))
  data.frame(measure = PA, kind = "lipid", arm = kd[i], logFC = vs$logFC[j],
             se = vs$logFC[j] / vs$t[j], df = lipid_fit$df.total[j], adj.P.Val = vs$adj.P.Val[j],
             logFC_vs_other_kd = sp$logFC[j], adj.P.Val_vs_other_kd = sp$adj.P.Val[j],
             stringsAsFactors = FALSE)
}))

readouts <- utils::read.csv(READOUTS, stringsAsFactors = FALSE)
readouts <- readouts[readouts$panel == "PA3" & !is.na(readouts$sirna), ]
check <- merge(lipid_estimates, readouts, by.x = c("measure", "arm"), by.y = c("feature", "sirna"))
stopifnot("The rebuilt CSB336 lipid fit no longer matches csb336_prespecified_readouts.csv" =
            nrow(check) == 10L &&
            max(abs(check$logFC.x - check$logFC.y)) < TOL &&
            max(abs(check$adj.P.Val.x - check$adj.P.Val.y)) < TOL &&
            max(abs(check$logFC_vs_other_kd.x - check$logFC_vs_other_kd.y)) < TOL &&
            max(abs(check$adj.P.Val_vs_other_kd.x - check$adj.P.Val_vs_other_kd.y)) < TOL)

# The two numbers the panel exists for, pinned to the digits the manuscript will carry.
pin <- function(measure, arm, logFC, adjP, vs_other, adjP_vs_other) {
  r <- lipid_estimates[lipid_estimates$measure == measure & lipid_estimates$arm == arm, ]
  stopifnot(nrow(r) == 1L, abs(r$logFC - logFC) < TOL, abs(r$adj.P.Val - adjP) < TOL,
            abs(r$logFC_vs_other_kd - vs_other) < TOL, abs(r$adj.P.Val_vs_other_kd - adjP_vs_other) < TOL)
}
pin("PA(16:0_18:2)", "Rxra", -0.902526, 2.41176e-06, -0.546706, 6.49494e-05)
pin("PA(18:1_18:2)", "Rxra", -0.760648, 7.30081e-05, -0.342779, 0.0101785)

# The specificity claim, in the only form the table supports: of the five arms only
# Rxra lowers BOTH species beyond the shared response. Pla2g4a does it for one of them.
both <- vapply(kd, function(a) {
  r <- lipid_estimates[lipid_estimates$arm == a, ]
  all(r$logFC_vs_other_kd < 0 & r$adj.P.Val_vs_other_kd < 0.05)
}, logical(1L))
stopifnot("Only the Rxra arm lowers both phosphatidic acids beyond the shared response" =
            identical(names(both)[both], "Rxra"))
specific <- utils::read.csv(SPECIFIC, stringsAsFactors = FALSE)
pa_specific <- specific[startsWith(specific$lipid, "PA(") & specific$adj.P.Val_vs_other_kd < 0.05, ]
n_pa_specific <- nrow(pa_specific)
n_pa_specific_rxra <- sum(pa_specific$sirna == "Rxra")
stopifnot("The count of arm-specific PA responses has moved; the wording of the legend must follow" =
            n_pa_specific == 21L && n_pa_specific_rxra == 6L)

# Per-well values for the two species: the block effect removed with the fitted block
# coefficients and the control mean subtracted, so each arm's four wells average exactly
# to the logFC the panel draws for it.
blocks <- grep("^block", colnames(design))
adjusted <- y[PA, , drop = FALSE] -
  lipid_lm$coefficients[PA, blocks, drop = FALSE] %*% t(design[, blocks, drop = FALSE])
adjusted <- adjusted - rowMeans(adjusted[, samples$sirna == "Control", drop = FALSE])
lipid_points <- do.call(rbind, lapply(PA, function(p) data.frame(
  measure = p, kind = "lipid", arm = samples$sirna, block = samples$replicate_block,
  sample = samples$sample_id, value = as.numeric(adjusted[p, ]), stringsAsFactors = FALSE)))
lipid_points <- lipid_points[lipid_points$arm != "Control", ]
armwise <- tapply(lipid_points$value, list(lipid_points$measure, lipid_points$arm), mean)
stopifnot("The drawn wells no longer average to the fitted lipid effect" =
            max(abs(armwise[cbind(lipid_estimates$measure, lipid_estimates$arm)] -
                      lipid_estimates$logFC)) < 1e-9)

## ---- 2. the transcript fit, rebuilt and checked ----------------------------
rna <- assay_csb_counts(COUNTS, "CSB336", c("Neg2", "Pld1", "Pld1 + Pld2", "Rxra", "Cebpb", "Pla2g4a"))
rna_fit <- assay_csb_fit(rna, "Neg2", c("Pld1", "Pld2", "Rxra", "Cebpb", "Pla2g4a", "Ptgs2"))
tracked <- utils::read.csv(S20B, stringsAsFactors = FALSE)
both_tables <- merge(rna_fit$table, tracked, by = c("contrast", "gene_id"), suffixes = c("", ".tracked"))
stopifnot("The rebuilt CSB336 transcript fit no longer matches Table S20b" =
            nrow(both_tables) == nrow(tracked) &&
            max(abs(both_tables$logFC - both_tables$logFC.tracked)) < TOL &&
            max(abs(both_tables$P.Value - both_tables$P.Value.tracked)) < TOL)

rows <- rna_fit$table[rna_fit$table$gene_name %in% GENES, ]
rna_estimates <- data.frame(measure = rows$gene_name, kind = "transcript",
  arm = names(ARM_RNA)[match(rows$contrast, ARM_RNA)], logFC = rows$logFC,
  se = rows$logFC / rows$t, adj.P.Val = rows$adj.P.Val,
  logFC_vs_other_kd = NA_real_, adj.P.Val_vs_other_kd = NA_real_, stringsAsFactors = FALSE)
# limma's moderated t shares one df across genes; recover it from t and P rather than
# reaching into the fit, and check it is the single value it should be.
rna_df <- vapply(seq_len(nrow(rows)), function(i)
  stats::uniroot(function(d) 2 * stats::pt(-abs(rows$t[i]), d) - rows$P.Value[i], c(1, 1e4))$root, 0)
stopifnot("The transcript fit no longer has one moderated df" = diff(range(rna_df)) < 1e-4)
rna_estimates$df <- mean(rna_df)

pin_rna <- function(measure, arm, logFC, adjP) {
  r <- rna_estimates[rna_estimates$measure == measure & rna_estimates$arm == arm, ]
  stopifnot(nrow(r) == 1L, abs(r$logFC - logFC) < TOL, abs(r$adj.P.Val - adjP) < TOL)
}
pin_rna("Pld1", "Rxra", 0.121375, 0.200009)          # the link that is not there
pin_rna("Pld1", "Pld1", -2.819112, 4.70994e-13)      # the readout can see a change
pin_rna("Pld1", "Pld1_Pld2", -2.451680, 7.61982e-13)
pin_rna("Pld1", "Cebpb", 0.410059, 2.23063e-04)
pin_rna("Pld1", "Pla2g4a", -0.214655, 0.0372828)
pin_rna("Rxra", "Rxra", -3.269465, 3.08299e-18)      # the siRNA worked

# Per-sample values, block-adjusted and centred on Neg2, as for the lipids.
rna_meta <- rna_fit$metadata
rna_design <- stats::model.matrix(~ 0 + factor(rna_meta$condition, levels = unique(rna_meta$condition)) +
                                    factor(rna_meta$block))
colnames(rna_design) <- c(unique(rna_meta$condition), paste0("block", 2:4))
E <- rna_fit$log2cpm[match(GENES, rna_fit$gene), , drop = FALSE]
rownames(E) <- GENES
rna_lm <- limma::lmFit(E, rna_design)
rna_blocks <- grep("^block", colnames(rna_design))
rna_adjusted <- E - rna_lm$coefficients[, rna_blocks, drop = FALSE] %*% t(rna_design[, rna_blocks, drop = FALSE])
rna_adjusted <- rna_adjusted - rowMeans(rna_adjusted[, rna_meta$condition == "Neg2", drop = FALSE])
rna_points <- do.call(rbind, lapply(GENES, function(g) data.frame(
  measure = g, kind = "transcript", arm = names(ARM_RNA)[match(rna_meta$condition, ARM_RNA)],
  block = as.integer(as.character(rna_meta$block)), sample = rna_meta$sample,
  value = as.numeric(rna_adjusted[g, ]), stringsAsFactors = FALSE)))
rna_points <- rna_points[!is.na(rna_points$arm), ]
# The lipidome and the transcriptome of this round come from the same 24 wells, which is
# what lets one panel put a lipid and a transcript beside each other without a caveat.
well_arm <- stats::setNames(c(Control = "Neg2", ARM_RNA)[samples$sirna], sub("_.*$", "", sub("^CSB336_", "", samples$sample_id)))
stopifnot("The CSB336 lipid and RNA wells are no longer the same wells" =
            identical(unname(well_arm[sub("^CSB336_", "", rna_meta$sample)]), rna_meta$condition))
# voom weights the fit and these well means do not, so they agree to about a hundredth
# rather than exactly; anything larger means the two have parted company.
rna_armwise <- tapply(rna_points$value, list(rna_points$measure, rna_points$arm), mean)
stopifnot("The drawn samples no longer track the fitted transcript effect" =
            max(abs(rna_armwise[cbind(rna_estimates$measure, rna_estimates$arm)] -
                      rna_estimates$logFC)) < 0.02)

## ---- 3. the regulon numbers quoted in the legend ---------------------------
regulon <- utils::read.csv(S20D, stringsAsFactors = FALSE)
rxra_arm <- regulon[regulon$sirna_arm == "Rxra", ]
rxra_regulon <- rxra_arm[rxra_arm$tf == "Rxra", ]
rxra_rank <- rank(rxra_arm$score)[rxra_arm$tf == "Rxra"]
stopifnot("The Rxra regulon score of the Rxra arm has moved" =
            nrow(rxra_regulon) == 1L && abs(rxra_regulon$score - (-8.01454383245102)) < TOL &&
            abs(rxra_regulon$p_adj_BH - 7.92653414607605e-14) < 1e-20 &&
            rxra_regulon$regulon_targets == 103L && rxra_rank == 4L && nrow(rxra_arm) == 267L)
edges <- utils::read.csv(EDGES, stringsAsFactors = FALSE)
rxra_pld1 <- edges[edges$source == "Gene__Rxra" & edges$target == "Gene__Pld1", ]
stopifnot("The modelled Rxra -> Pld1 edge is no longer the unsupported one this panel is about" =
            nrow(rxra_pld1) == 1L && rxra_pld1$interaction == 1L &&
            rxra_pld1$style == "unsupported" && !rxra_pld1$knockdown_supported)

## ---- 4. the panel ----------------------------------------------------------
estimates <- rbind(lipid_estimates[, c("measure", "kind", "arm", "logFC", "se", "df", "adj.P.Val",
                                       "logFC_vs_other_kd", "adj.P.Val_vs_other_kd")],
                   rna_estimates[, c("measure", "kind", "arm", "logFC", "se", "df", "adj.P.Val",
                                     "logFC_vs_other_kd", "adj.P.Val_vs_other_kd")])
estimates$ci_low <- estimates$logFC - stats::qt(.975, estimates$df) * estimates$se
estimates$ci_high <- estimates$logFC + stats::qt(.975, estimates$df) * estimates$se
points <- rbind(lipid_points, rna_points)

# Column headings: lipids in roman, genes in italic, as the paper sets them.
COLUMNS <- c("PA(16:0_18:2)", "PA(18:1_18:2)", "Rxra", "Pld1")
HEADINGS <- c("PA(16:0_18:2)" = "PA(16:0_18:2)", "PA(18:1_18:2)" = "PA(18:1_18:2)",
              Rxra = "*Rxra* transcript", Pld1 = "*Pld1* transcript")
# The siRNA arms named down the left as the genes they target, Rxra in its colour.
# This is the panel's colour key, written as a coloured word rather than a legend box.
LABELS <- c(Rxra = sprintf("<span style='color:%s'>*Rxra*</span>", RXRA), Cebpb = "*Cebpb*",
            Pla2g4a = "*Pla2g4a*", Pld1 = "*Pld1*", Pld1_Pld2 = "*Pld1* + *Pld2*")

prepare <- function(d) {
  d$measure <- factor(d$measure, levels = COLUMNS, labels = HEADINGS[COLUMNS])
  d$arm <- factor(d$arm, levels = rev(ARM_ORDER), labels = LABELS[rev(ARM_ORDER)])
  d$colour <- ifelse(grepl("Rxra", as.character(d$arm)), RXRA, OTHER)
  stopifnot(!anyNA(d$measure), !anyNA(d$arm))
  d
}
estimates <- prepare(estimates)
points <- prepare(points)
# Four wells on a short deterministic ladder, so no two hide each other and no run differs.
points$offset <- c(.14, .05, -.05, -.14)[points$block]
points$y <- as.integer(points$arm) + points$offset

# Paired axes: the two lipid columns share one scale and the two transcripts another,
# forced with blank data so a facet's range cannot be set by the data that happen to
# fall in it. The limits are checked against the drawn values below.
LIPID_RANGE <- c(-1.28, .34)
RNA_RANGE <- c(-3.62, .78)
limits <- data.frame(
  measure = factor(rep(HEADINGS[COLUMNS], each = 2L), levels = HEADINGS[COLUMNS]),
  value = c(rep(LIPID_RANGE, 2L), rep(RNA_RANGE, 2L)),
  arm = factor(LABELS[[ARM_ORDER[1L]]], levels = LABELS[rev(ARM_ORDER)]))
drawn <- c(points$value, estimates$ci_low, estimates$ci_high)
stopifnot("A value of the Rxra/PA panel runs outside the axis drawn for it" =
            all(drawn[points$kind == "lipid" | estimates$kind == "lipid"] > -Inf) &&
            min(c(points$value[points$kind == "lipid"], estimates$ci_low[estimates$kind == "lipid"])) > LIPID_RANGE[1L] &&
            max(c(points$value[points$kind == "lipid"], estimates$ci_high[estimates$kind == "lipid"])) < LIPID_RANGE[2L] &&
            min(c(points$value[points$kind == "transcript"], estimates$ci_low[estimates$kind == "transcript"])) > RNA_RANGE[1L] &&
            max(c(points$value[points$kind == "transcript"], estimates$ci_high[estimates$kind == "transcript"])) < RNA_RANGE[2L])

breaks_for <- function(limit) if (diff(limit) > 2.5) c(-3, -1.5, 0) else c(-1, -.5, 0)
plot <- ggplot2::ggplot(estimates, ggplot2::aes(logFC, as.integer(arm))) +
  ggplot2::geom_blank(data = limits, ggplot2::aes(value, as.integer(arm))) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60",
                      linewidth = msp_pt_to_linewidth(.3)) +
  ggplot2::geom_point(data = points, ggplot2::aes(value, y), colour = WELL, shape = 16, size = .5) +
  ggplot2::geom_segment(ggplot2::aes(x = ci_low, xend = ci_high, yend = as.integer(arm), colour = colour),
                        linewidth = msp_pt_to_linewidth(.55), lineend = "butt") +
  ggplot2::geom_point(ggplot2::aes(colour = colour), shape = 16, size = 1.25) +
  ggplot2::scale_colour_identity() +
  ggplot2::scale_y_continuous(breaks = seq_along(ARM_ORDER), labels = LABELS[rev(ARM_ORDER)],
                              limits = c(.45, length(ARM_ORDER) + .55), expand = ggplot2::expansion()) +
  ggplot2::scale_x_continuous(breaks = breaks_for, labels = msp_sparse_labels(c(-3, -1, 0)),
                              expand = ggplot2::expansion(mult = .02)) +
  ggplot2::facet_grid(cols = ggplot2::vars(measure), scales = "free_x") +
  ggplot2::labs(x = msp_axis_title("log2 fold change", "versus control"), y = NULL) +
  msp_theme() +
  ggplot2::theme(
    axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
    axis.text.y = ggtext::element_markdown(colour = "black", hjust = 1),
    strip.background = ggplot2::element_blank(), strip.clip = "off",
    strip.text = ggtext::element_markdown(colour = "black", margin = ggplot2::margin(0, 0, .8, 0, "mm")),
    panel.spacing.x = grid::unit(3.4, "mm"),
    plot.margin = ggplot2::margin(1, 1.6, 1, 1, "mm"))

PAGE_PT <- c(560, 84)   # whole points, as cairo_pdf writes the page
stem <- file.path(panel_dir, "rxra_pa_pld1_specificity")
manuscript_panel_graphics(plot, stem, PAGE_PT[1L] * 25.4 / 72, PAGE_PT[2L] * 25.4 / 72)

## ---- 5. source data and the numbers the legend quotes ----------------------
out <- function(d) { d$measure <- as.character(d$measure); d$arm <- names(LABELS)[match(as.character(d$arm), LABELS)]; d }
utils::write.csv(out(estimates), file.path(table_dir, "csb336_rxra_pa_pld1_panel_estimates.csv"), row.names = FALSE)
utils::write.csv(out(points[, setdiff(names(points), c("colour", "y"))]),
                 file.path(table_dir, "csb336_rxra_pa_pld1_panel_points.csv"), row.names = FALSE)

value <- function(measure, arm, column) {
  e <- estimates[as.character(estimates$measure) == HEADINGS[[measure]] &
                   as.character(estimates$arm) == LABELS[[arm]], ]
  stopifnot(nrow(e) == 1L)
  e[[column]]
}
lines <- c(
  sprintf("PA(16:0_18:2), Rxra arm: log2FC %+.2f (BH %.2g); versus the other knockdowns %+.2f (BH %.2g).",
          value("PA(16:0_18:2)", "Rxra", "logFC"), value("PA(16:0_18:2)", "Rxra", "adj.P.Val"),
          value("PA(16:0_18:2)", "Rxra", "logFC_vs_other_kd"), value("PA(16:0_18:2)", "Rxra", "adj.P.Val_vs_other_kd")),
  sprintf("PA(18:1_18:2), Rxra arm: log2FC %+.2f (BH %.2g); versus the other knockdowns %+.2f (BH %.2g).",
          value("PA(18:1_18:2)", "Rxra", "logFC"), value("PA(18:1_18:2)", "Rxra", "adj.P.Val"),
          value("PA(18:1_18:2)", "Rxra", "logFC_vs_other_kd"), value("PA(18:1_18:2)", "Rxra", "adj.P.Val_vs_other_kd")),
  sprintf("Pld1 transcript, Rxra arm: log2FC %+.2f (BH %.2g) -- unchanged.",
          value("Pld1", "Rxra", "logFC"), value("Pld1", "Rxra", "adj.P.Val")),
  sprintf("Pld1 transcript, Pld1 arm %+.2f (BH %.2g) and Pld1+Pld2 arm %+.2f (BH %.2g): the readout can see a change.",
          value("Pld1", "Pld1", "logFC"), value("Pld1", "Pld1", "adj.P.Val"),
          value("Pld1", "Pld1_Pld2", "logFC"), value("Pld1", "Pld1_Pld2", "adj.P.Val")),
  sprintf("Pld1 transcript, Cebpb arm %+.2f (BH %.2g) and Pla2g4a arm %+.2f (BH %.2g).",
          value("Pld1", "Cebpb", "logFC"), value("Pld1", "Cebpb", "adj.P.Val"),
          value("Pld1", "Pla2g4a", "logFC"), value("Pld1", "Pla2g4a", "adj.P.Val")),
  sprintf("Rxra transcript, Rxra arm: log2FC %+.2f (BH %.2g); the Rxra regulon scores ULM %.2f (BH %.2g) over %d targets, rank %d of %d regulons in that arm.",
          value("Rxra", "Rxra", "logFC"), value("Rxra", "Rxra", "adj.P.Val"),
          rxra_regulon$score, rxra_regulon$p_adj_BH, rxra_regulon$regulon_targets, rxra_rank, nrow(rxra_arm)),
  sprintf("Arm-specific PA responses at BH < 0.05 across the five arms: %d, of which %d in the Rxra arm. Only the Rxra arm lowers BOTH drawn species beyond the shared response; the Pla2g4a arm does so for PA(16:0_18:2) alone (%+.2f, BH %.2g) but not PA(18:1_18:2) (%+.2f, BH %.2g).",
          n_pa_specific, n_pa_specific_rxra,
          value("PA(16:0_18:2)", "Pla2g4a", "logFC_vs_other_kd"), value("PA(16:0_18:2)", "Pla2g4a", "adj.P.Val_vs_other_kd"),
          value("PA(18:1_18:2)", "Pla2g4a", "logFC_vs_other_kd"), value("PA(18:1_18:2)", "Pla2g4a", "adj.P.Val_vs_other_kd")),
  sprintf("Modelled edge Gene__Rxra -> Gene__Pld1 in FigureS15B_edges.csv: interaction %+d, style \"%s\", knockdown_supported %s.",
          rxra_pld1$interaction, rxra_pld1$style, rxra_pld1$knockdown_supported))
writeLines(lines, file.path(table_dir, "csb336_rxra_pa_pld1_panel_numbers.txt"))
cat(lines, sep = "\n")
cat("\nWrote ", stem, ".pdf (", PAGE_PT[1L], " x ", PAGE_PT[2L], " pt)\n", sep = "")
writeLines(utils::capture.output(utils::sessionInfo()),
           file.path(table_dir, "csb336_rxra_pa_pld1_panel_sessionInfo.txt"))
