# Figure S11E: the tentative LPS 18:0* in each replicate, vehicle versus LPS(18:0)-treated
# primary hepatocytes (CSB335, 21 December 2026 third export).
#
# Every value is read from tracked files: the TIC-normalized negative-mode MS-DIAL table of
# the delivery, the sample sheet (treatment and replicate block per well) and the saved
# Workflow 07 uptake table (limma fold change and FDR, blocked on replicate set). Wells of
# one replicate set are joined by a line, so the within-set comparison the model makes is
# visible. Greyscale: red and blue are reserved for sex.
#
# Usage: Rscript scripts/reports/lps_uptake_panel.R

suppressPackageStartupMessages(library(ggplot2))
source("scripts/reports/manuscript_panel_io.R")

# The Workflow 49 table, as everywhere else in the paper, rather than the raw export this
# panel read until 22 December 2026. LPS 18:0* is kept by Workflow 49 (neg, alignment 3333,
# n_features_merged = 1), so every plotted value is unchanged; reading the deduplicated table
# is what keeps it that way if the feature is ever folded into a co-eluting partner.
source("scripts/core/lipid_intake_wf49.R")
lipids <- lipid_intake_wf49("lipid_treatment_csb335_exp3_20261113")
row <- lipids[lipids[["Metabolite name"]] == "LPS 18:0*", , drop = FALSE]
stopifnot(nrow(row) == 1L, row$ion_mode == "neg", row$n_features_merged == 1L)

samples <- read.csv("../misc/data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/samples.csv", stringsAsFactors = FALSE)
d <- samples[samples$treatment %in% c("VO", "LPS"), c("sample_id", "treatment", "replicate_block")]
stopifnot(all(d$sample_id %in% attr(lipids, "samples")))
d$value <- as.numeric(row[1L, d$sample_id]) * 1e6   # parts per million of TIC
stopifnot(nrow(d) == 8L, !anyNA(d$value), all(table(d$treatment) == 4L))
d$arm <- factor(ifelse(d$treatment == "VO", "Vehicle", "LPS(18:0)"), levels = c("Vehicle", "LPS(18:0)"))

uptake <- read.csv("results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/lipid_treatment/tables/applied_species_uptake.csv")
u <- uptake[uptake$treatment == "LPS", ]
stopifnot(nrow(u) == 1L, isTRUE(u$tentative))
label <- sprintf("%.2f-fold\nFDR = %.2f", u$fold_change, u$adj.P.Val)

means <- aggregate(value ~ arm, d, mean)
ymax <- max(d$value) * 1.25
p <- ggplot(d, aes(arm, value)) +
  geom_line(aes(group = replicate_block), colour = "grey60", linewidth = msp_pt_to_linewidth(0.5)) +
  geom_errorbar(data = means, aes(ymin = value, ymax = value), width = .45, colour = "black",
    linewidth = msp_pt_to_linewidth(0.75)) +
  geom_point(size = 1.4, shape = 21, fill = "white", colour = "black", stroke = .35) +
  annotate("text", x = 1.5, y = ymax, label = label, size = 7, size.unit = "pt",
    family = manuscript_panel_font, lineheight = .9, vjust = 1) +
  scale_y_continuous(limits = c(0, ymax), expand = expansion(mult = c(0, .02))) +
  labs(x = NULL, y = msp_axis_title("LPS 18:0*", "(ppm of TIC)")) +
  msp_theme()

out <- "results/figure_panels/FigureS11"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
manuscript_panel_graphics(p, file.path(out, "FigureS11E"), 38, 45)
src <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/lipid_treatment/tables"
write.csv(d[c("sample_id", "arm", "replicate_block", "value")], file.path(src, "FigureS11E_lps_per_replicate.csv"), row.names = FALSE)
cat("Wrote", file.path(out, "FigureS11E.pdf"), "\n")
