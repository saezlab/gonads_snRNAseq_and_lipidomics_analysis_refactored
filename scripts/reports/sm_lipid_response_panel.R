# Figure S11F: every lipid that the applied SM(18:0;O2/16:0) changed in primary hepatocytes
# (CSB335), one point per treated well.
#
# The lipids, their fold changes and their FDRs are those of Table S31 (Workflow 07, limma on
# log2 TIC-normalized abundance with the replicate-set block, SM against vehicle, 700 lipids); the
# wells come from the deduplicated intake of the same run. Each point is a treated well as
# log2 fold change over the mean log2 abundance of the four vehicle wells. The design is balanced, so the
# mean of the four points is the fitted fold change, and the script stops where it is not.
# Nothing is refitted. Greyscale: red and blue are reserved for sex.
#
# Usage: Rscript scripts/reports/sm_lipid_response_panel.R

suppressPackageStartupMessages(library(ggplot2))
source("scripts/reports/manuscript_panel_io.R")
source("scripts/core/lipid_intake_wf49.R")

TABLES <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/lipid_treatment/tables"
APPLIED <- "SM(18:0;O2/16:0)"
FDR <- .05

fit <- read.csv(file.path(TABLES, "TableS31_lipid_treatment_lipid_effects.csv"), stringsAsFactors = FALSE)
fit <- fit[fit$treatment == "SM", ]
stopifnot("Table S31 no longer tests 700 lipids in the SM arm" = nrow(fit) == 700L, !anyDuplicated(fit$lipid))
changed <- fit[fit$adj.P.Val < FDR, c("lipid", "lipid_class", "ion_mode", "logFC", "t", "P.Value", "adj.P.Val")]
changed <- changed[order(-changed$logFC), ]
stopifnot("The SM arm no longer changes eight lipids, five up and three down" =
  nrow(changed) == 8L && sum(changed$logFC > 0) == 5L, APPLIED %in% changed$lipid)

lipids <- lipid_intake_wf49("lipid_treatment_csb335_exp3_20261113")
rows <- match(changed$lipid, lipids$canonical_lipid)
stopifnot("A changed lipid is not one row of the deduplicated intake" =
  !anyNA(rows) && !any(duplicated(lipids$canonical_lipid[lipids$canonical_lipid %in% changed$lipid])),
  identical(lipids$ion_mode[rows], changed$ion_mode))
samples <- read.csv("../misc/data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/samples.csv", stringsAsFactors = FALSE)
samples <- samples[samples$treatment %in% c("VO", "SM"), c("sample_id", "treatment", "replicate_block")]
stopifnot(all(samples$sample_id %in% attr(lipids, "samples")), all(table(samples$treatment, samples$replicate_block) == 1L),
  nrow(samples) == 8L)

points <- do.call(rbind, lapply(seq_along(rows), function(i) {
  tic <- as.numeric(lipids[rows[i], samples$sample_id])
  stopifnot("A well has no value for a changed lipid" = !anyNA(tic) && all(tic > 0))
  vehicle <- mean(log2(tic[samples$treatment == "VO"]))
  data.frame(lipid = changed$lipid[i], samples, tic_fraction = tic, log2FC = log2(tic) - vehicle,
    fitted_log2FC = changed$logFC[i], adj.P.Val = changed$adj.P.Val[i])[samples$treatment == "SM", ]
}))
from_wells <- tapply(points$log2FC, points$lipid, mean)[changed$lipid]
off <- max(abs(from_wells - changed$logFC))
if (off > 1e-6) stop("The wells and Table S31 disagree by up to ", signif(off, 3), " log2 units", call. = FALSE)

points$lipid <- factor(points$lipid, rev(changed$lipid))
limits <- c(-1.4, 10)
stopifnot("A well of Figure S11F lies outside its axis" = min(points$log2FC) > limits[1L] && max(points$log2FC) < limits[2L])
changed$stars <- ifelse(changed$adj.P.Val < .001, "***", ifelse(changed$adj.P.Val < .01, "**", "*"))
changed$at <- as.numeric(tapply(points$log2FC, points$lipid, max)[changed$lipid]) + .35
changed$lipid <- factor(changed$lipid, levels(points$lipid))
bold <- function(x) ifelse(x == APPLIED, paste0("**", x, "**"), gsub("*", "\\*", x, fixed = TRUE))

p <- ggplot(points, aes(log2FC, lipid)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32", linewidth = .24) +
  geom_errorbar(data = changed, aes(x = logFC, xmin = logFC, xmax = logFC), width = .6, colour = "black",
    linewidth = msp_pt_to_linewidth(0.75)) +
  geom_point(position = position_jitter(width = 0, height = .16, seed = 1L), size = 1.1, shape = 21, fill = "white",
    colour = "black", stroke = .3) +
  geom_text(data = changed, aes(x = pmax(at, .4), label = stars), hjust = 0, vjust = .75, size = 9, size.unit = "pt",
    family = manuscript_panel_font) +
  scale_x_continuous(breaks = c(0, 4, 8), expand = expansion(0)) +
  scale_y_discrete(labels = bold) +
  coord_cartesian(xlim = limits, clip = "off") +
  labs(x = msp_axis_title("SM treatment", "(log2FC vs vehicle)"), y = NULL) +
  msp_theme() + theme(axis.text.y = ggtext::element_markdown(colour = "black"))

out <- "results/figure_panels/FigureS11"
manuscript_panel_graphics(p, file.path(out, "FigureS11F"), 74, 45)
write.csv(points[c("lipid", "sample_id", "treatment", "replicate_block", "tic_fraction", "log2FC", "fitted_log2FC", "adj.P.Val")],
  file.path(TABLES, "FigureS11F_sm_lipid_response_wells.csv"), row.names = FALSE)
cat("Largest difference between the wells and Table S31:", signif(off, 3), "log2 units\nWrote", file.path(out, "FigureS11F.pdf"), "\n")
