# Figure S17C: the tentative LPS 18:0* in each replicate, vehicle versus LPS(18:0)-treated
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

delivery <- "data/metabolomics/lipid_treatment/20261113_Lipidomics_Hepatocytes_Exp3/neg/Normalized_TIC/Normalized-TIC_curated_TIC.txt"
lines <- readLines(delivery)
classes <- strsplit(lines[1], "\t", fixed = TRUE)[[1]]
header <- strsplit(lines[5], "\t", fixed = TRUE)[[1]]
body <- strsplit(lines[-(1:5)], "\t", fixed = TRUE)
row <- Filter(function(r) length(r) >= 4L && r[4] == "LPS 18:0*", body)
stopifnot(length(row) == 1L)
row <- row[[1]]

samples <- read.csv("data/metabolomics/lipid_treatment/samples.csv", stringsAsFactors = FALSE)
d <- samples[samples$treatment %in% c("VO", "LPS"), c("sample_id", "treatment", "replicate_block")]
d$value <- as.numeric(row[match(d$sample_id, header)]) * 1e6   # parts per million of TIC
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

out <- "results/figure_panels/FigureS17"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
manuscript_panel_graphics(p, file.path(out, "FigureS17C"), 38, 45)
src <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/lipid_treatment/tables"
write.csv(d[c("sample_id", "arm", "replicate_block", "value")], file.path(src, "FigureS17C_lps_per_replicate.csv"), row.names = FALSE)
cat("Wrote", file.path(out, "FigureS17C.pdf"), "\n")
