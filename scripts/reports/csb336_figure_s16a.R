#!/usr/bin/env Rscript
# Figure S16A: the lipid outcome of the five TF/enzyme knockdowns (CSB336, Exp4).
#
# BOTH ION MODES (21 Dec 2026, evening): 747 positive-mode and 528 negative-mode
# features. The revised delivery's positive zip is byte-identical to the one already
# tracked, so nothing positive-mode changed; negative mode is new, and it is what
# brings the acidic phospholipids - PA, PI, PS, PG - and cardiolipin into the figure.
#
# Each row is a lipid class WITHIN one ion mode, and the mode is printed, because the
# two acquisitions are fitted separately and never pooled: they have their own internal
# standards, QC injections and dynamic range. A class measured in both modes therefore
# gets two rows, which is the honest display - they are two measurements, not one.
#
# Per class, mode and knockdown arm: the median log2 fold change against Control
# (blocked limma, scripts/reports/csb336_lipidomics_fit.R), the interquartile range,
# and the number of lipids reaching FDR < 0.05. Greyscale throughout: in this paper
# red/blue carry sex and nothing else.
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
OUT_DIR <- "results/figure_panels/FigureS16"

effects <- utils::read.csv(FIT, check.names = FALSE)
msp_require(effects, c("lipid", "sirna", "ion_mode", "lipid_class", "logFC", "adj.P.Val"))
stopifnot(setequal(unique(effects$ion_mode), c("pos", "neg")))

arm_order <- c("Cebpb", "Rxra", "Pla2g4a", "Pld1", "Pld1_Pld2")
stopifnot(setequal(unique(effects$sirna), arm_order))
arm_label <- c(Cebpb = "Cebpb", Rxra = "Rxra", Pla2g4a = "Pla2g4a",
  Pld1 = "Pld1", Pld1_Pld2 = "Pld1 + Pld2")

# The class is a class-within-mode throughout, so the feature-count floor is applied
# per mode too: a class with eight features in positive mode and two in negative is
# summarised for positive only.
kept <- effects |>
  group_by(ion_mode, lipid_class) |>
  filter(n_distinct(lipid) >= MIN_FEATURES) |>
  ungroup() |>
  mutate(class_mode = paste0(lipid_class, ", ", ion_mode))

summary_tbl <- kept |>
  group_by(class_mode, lipid_class, ion_mode, sirna) |>
  summarise(n_lipids = n_distinct(lipid), median_logFC = median(logFC),
    lower = quantile(logFC, .25), upper = quantile(logFC, .75),
    n_sig = sum(adj.P.Val < .05), .groups = "drop") |>
  mutate(sirna = factor(sirna, arm_order, arm_label[arm_order]))

class_order <- summary_tbl |>
  group_by(class_mode) |>
  summarise(m = median(median_logFC), .groups = "drop") |>
  arrange(m) |>
  pull(class_mode)
summary_tbl$class_mode <- factor(summary_tbl$class_mode, class_order)

plot <- ggplot(summary_tbl, aes(x = median_logFC, y = class_mode)) +
  geom_vline(xintercept = 0, linewidth = msp_pt_to_linewidth(.2), colour = "grey55") +
  geom_linerange(aes(xmin = lower, xmax = upper),
    linewidth = msp_pt_to_linewidth(.6), colour = "grey45") +
  geom_point(aes(size = n_sig), shape = 21, fill = "grey20", colour = "black",
    stroke = msp_pt_to_linewidth(.2)) +
  scale_size_area(name = "Lipids at FDR < 0.05", max_size = 2.4,
    breaks = c(0, 10, 50, 150)) +
  facet_grid(cols = vars(sirna)) +
  labs(x = msp_axis_title("Lipid", "change vs Control (log2)"), y = NULL) +
  msp_theme() +
  msp_plain_strips(face = "italic") +   # strip labels are gene symbols
  theme(panel.spacing.x = grid::unit(1.6, "mm"),
    legend.position = "bottom", legend.box.spacing = grid::unit(1, "mm"),
    axis.text.y = element_text(face = "plain"))

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
files <- manuscript_panel_graphics(plot, file.path(OUT_DIR, "FigureS16A"),
  width = 180, height = 104)
utils::write.csv(summary_tbl, file.path(OUT_DIR, "FigureS16A_source_data.csv"), row.names = FALSE)
message("wrote ", paste(files, collapse = ", "))
message(sprintf("%d class-by-mode rows x %d arms; %d of %d class-by-mode features summarised",
  nlevels(summary_tbl$class_mode), length(arm_order),
  nrow(dplyr::distinct(kept, ion_mode, lipid)),
  nrow(dplyr::distinct(effects, ion_mode, lipid))))
