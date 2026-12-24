#!/usr/bin/env Rscript
# Figure S17B: the lipid outcome of the five TF/enzyme knockdowns (CSB336, Exp4).
#
# BOTH ION MODES, MERGED AND DEDUPLICATED (21 Dec 2026, evening). The negative half
# brings the acidic phospholipids - PA, PI, PS, PG - and cardiolipin into the figure.
#
# The modes are merged, not shown side by side: Workflow 49 keeps one row per lipid, the ion
# with the higher mean QC intensity (James, 21 December 2026). One row per lipid class,
# over 803 lipids.
#
# Per class and knockdown arm: the median log2 fold change against Control (blocked
# limma, scripts/reports/csb336_lipidomics_fit.R), the interquartile range, and the
# number of lipids reaching FDR < 0.05. Greyscale throughout: in this paper red/blue
# carry sex and nothing else.
#
# What this panel does NOT show, deliberately: whether any move is the arm's own. Every
# arm carries a large shared transfection response, so these medians are dominated by it.
# The prespecified directional test is csb336_prespecified_readouts.R.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
suppressPackageStartupMessages({library(ggplot2); library(dplyr)})

FIT <- file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
  "in_vitro_validation/tf_knockdown_csb336/csb336_lipid_effects.csv")
MIN_FEATURES <- 8L   # classes with fewer features are not summarised by a median
OUT_DIR <- "results/figure_panels/FigureS17"

effects <- utils::read.csv(FIT, check.names = FALSE)
msp_require(effects, c("lipid", "sirna", "ion_mode", "lipid_class", "logFC", "adj.P.Val"))
stopifnot(setequal(unique(effects$ion_mode), c("pos", "neg")), !anyDuplicated(effects[, c("lipid", "sirna")]))

arm_order <- c("Cebpb", "Rxra", "Pla2g4a", "Pld1", "Pld1_Pld2")
stopifnot(setequal(unique(effects$sirna), arm_order))
arm_label <- c(Cebpb = "Cebpb", Rxra = "Rxra", Pla2g4a = "Pla2g4a",
  Pld1 = "Pld1", Pld1_Pld2 = "Pld1 + Pld2")

kept <- effects |>
  group_by(lipid_class) |>
  filter(n_distinct(lipid) >= MIN_FEATURES) |>
  ungroup()

summary_tbl <- kept |>
  group_by(lipid_class, sirna) |>
  summarise(n_lipids = n_distinct(lipid), median_logFC = median(logFC),
    lower = quantile(logFC, .25), upper = quantile(logFC, .75),
    n_sig = sum(adj.P.Val < .05), .groups = "drop") |>
  mutate(sirna = factor(sirna, arm_order, arm_label[arm_order]))

class_order <- summary_tbl |>
  group_by(lipid_class) |>
  summarise(m = median(median_logFC), .groups = "drop") |>
  arrange(m) |>
  pull(lipid_class)
summary_tbl$lipid_class <- factor(summary_tbl$lipid_class, class_order)

plot <- ggplot(summary_tbl, aes(x = median_logFC, y = lipid_class)) +
  geom_vline(xintercept = 0, linewidth = msp_pt_to_linewidth(.2), colour = "grey55") +
  geom_linerange(aes(xmin = lower, xmax = upper),
    linewidth = msp_pt_to_linewidth(.6), colour = "grey45") +
  geom_point(aes(size = n_sig), shape = 21, fill = "grey20", colour = "black",
    stroke = msp_pt_to_linewidth(.2)) +
  scale_size_area(name = "Lipids at FDR < 0.05", max_size = 2.4,
    breaks = c(0, 10, 50, 150)) +
  # Five facets share 107 mm so that S17B and S17C stand in one row and Figure S17 reaches the
  # reader on a single page. Each facet is then about 17 mm wide, which carries two x labels, not
  # five: the first-submission idiom ticks every 0.5 and writes only the whole numbers.
  scale_x_continuous(breaks = seq(-1.5, .5, .5), labels = msp_sparse_labels(c(-1, 0))) +
  facet_grid(cols = vars(sirna)) +
  labs(x = msp_axis_title("Lipid", "change vs Control (log2)"), y = NULL) +
  msp_theme() +
  msp_plain_strips(face = "italic") +   # strip labels are gene symbols
  theme(panel.spacing.x = grid::unit(1.6, "mm"),
    legend.position = "bottom", legend.box.spacing = grid::unit(1, "mm"),
    axis.text.y = element_text(face = "plain"))

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
files <- manuscript_panel_graphics(plot, file.path(OUT_DIR, "FigureS17B"),
  width = 107, height = 68)
utils::write.csv(summary_tbl, file.path(dirname(FIT), "FigureS17B_source_data.csv"), row.names = FALSE)
message("wrote ", paste(files, collapse = ", "))
message(sprintf("%d classes x %d arms; %d of %d merged lipids summarised",
  nlevels(summary_tbl$lipid_class), length(arm_order),
  n_distinct(kept$lipid), n_distinct(effects$lipid)))
