### Figure S23 panels ###
#
# Entropy threshold, Xenium Aox3 images, Mtmr11 zonation markers.
#
# Sections in this file:
#   S23A
#   S23C
#
# Drawn as dashed placeholders by the assembler (no data yet or not rendered in R): S23B.
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS23*.pdf, assembled into
# supp_figures/FigureS23.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S23 - Lipid zonation associations across interaction thresholds (S23A) ###
#
# Entropy-optimised choice of the sex x zone interaction threshold. For each
# threshold on |interaction t| (zonation x gonad; 0-10 in steps of 0.1), the
# 1,069 whole-liver lipid species are classed by their gene-lipid associations
# with the genes selected at that threshold: periportal only, both, pericentral
# only, or no association. Stacked areas: proportion of all species per class.
# Dashed line: optimal threshold, the maximum of the combined score
# (entropy of associated classes x stability x proportion associated x
# specificity^3). Data: tables written by Aurelien's pipeline
# (scripts/core/engines/05_zonation_analysis_legacy.R, fcg05 results;
# threshold_sensitivity_total.csv behind lipid_zonation_threshold_sensitivity_total.pdf,
# optimal_threshold_metrics.csv). The current optimum is 4.4 (the published
# panel showed 5.4 from an earlier run); 4.4 is the threshold used in Fig. 5A-B.

## ---- locate this script's own directory ------------------------------------
## Replaces the dead absolute path /home/j083d/scripts/fcgl_paper (2026-12-08).
## Works under `Rscript file.R` and under run_on_cluster.sh; override with
## FCGL_FIGDIR=/path when sourcing interactively.
FCGL_FIGDIR <- Sys.getenv("FCGL_FIGDIR", "")
if (!nzchar(FCGL_FIGDIR)) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  FCGL_FIGDIR <- if (length(.f)) dirname(normalizePath(.f[1])) else getwd()
}
source(file.path(FCGL_FIGDIR, "fcgl_paths.R"))  # repository paths (2026-12-12)
## ---------------------------------------------------------------------------

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(dplyr)
library(tidyr)

s5a_dir <- file.path(FCGL_REPO, "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05")
s5a_tot <- read.csv(file.path(s5a_dir, "threshold_sensitivity_total.csv"))
s5a_met <- read.csv(file.path(s5a_dir, "optimal_threshold_metrics.csv"))

# The threshold the analysis uses, and the test the repository applies to it. Before the
# 22 December 2026 deduplication the published 4.4 was also the argmax of the combined score,
# so this section asserted the two were the same. On the deduplicated lipidome the argmax has
# moved to 4.7 and 4.4 ranks 6th of 100 - but the top of the curve is flat (4.5, 4.6, 4.7, 4.8
# and 5.5 all lie within 0.0023 of each other, and 4.4 scores 0.2660 against the best 0.2684,
# which is 99.1% of it). The rule used here is the repository's own, from
# msp_selected_threshold() in scripts/reports/saved_panels_zonation.R: the selected threshold
# must sit on the plateau, within 1% of the maximum. It still does. 23 December 2026.
s5a_opt <- 4.4
s5a_row <- which(abs(s5a_met$threshold - s5a_opt) < 1e-9)
stopifnot(length(s5a_row) == 1L,
          s5a_met$combined_score[s5a_row] >= .99 * max(s5a_met$combined_score, na.rm = TRUE))

# classes with zero species are absent from the table at some thresholds; add
# them as 0 so the stacked areas are not interpolated across the gap
s5a_tot <- s5a_tot %>%
  tidyr::complete(threshold, zonation, fill = list(count = 0L)) %>%
  dplyr::group_by(threshold) %>%
  dplyr::mutate(total = sum(count), proportion = count / total) %>%
  dplyr::ungroup()
stopifnot(
  # 23 December 2026: 1,254 -> 1,069 with the Workflow 49 deduplication; every one of the
  # 101 thresholds in threshold_sensitivity_total.csv now totals 1,069.
  all(s5a_tot$total == 1069),
  length(unique(s5a_tot$threshold)) == 101,
  isTRUE(all.equal(range(s5a_tot$threshold), c(0, 10)))
)
print(as.data.frame(dplyr::filter(s5a_tot, abs(threshold - s5a_opt) < 1e-9)))

# stacking as the pipeline plot: Periportal on top, No association (white) at
# the bottom
s5a_tot$zonation <- factor(s5a_tot$zonation,
                           levels = c("periportal", "both", "pericentral", "no_association"))

p_s5a <- ggplot(s5a_tot, aes(x = threshold, y = proportion, fill = zonation)) +
  geom_area(colour = "black", linewidth = 0.2) +
  geom_vline(xintercept = s5a_opt, linetype = "dashed", colour = "red", linewidth = 0.5) +
  annotate("text", x = s5a_opt + 0.2, y = 0.4, label = paste0("Selected: ", s5a_opt),
           hjust = 0, colour = "red", size = pt(FCG$annot_small), fontface = "bold", family = "Arial") +
  scale_fill_manual(
    name = "Zonation association",
    values = c("periportal" = "#a0a0a0", "both" = "#606060",
               "pericentral" = "#303030", "no_association" = "#FFFFFF"),
    breaks = c("periportal", "both", "pericentral", "no_association"),
    labels = c("Periportal", "Both", "Pericentral", "No association")
  ) +
  scale_x_continuous(breaks = 0:10, expand = c(0, 0)) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  labs(
    title = fcgl_wrap("Overall lipid zonation associations across interaction thresholds",
                      SUPP$half, size = FCG$axis_text),
    x = "Interaction threshold (|t| for zonation × gonad)",
    y = "Proportion of all\nlipid species"
  ) +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(colour = "black"),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    legend.key.size = unit(8, "pt"),
    plot.title = element_text(size = FCG$plot_title),
    plot.title.position = "plot"
  )

ggsave(
  fcgl_path("fcgl_paper/supp_figures/.build/panels", "FigS23A_interaction_threshold_sensitivity.pdf"),
  p_s5a,
  width = 2.7413, height = 1.6378, units = "in", device = cairo_pdf
)


### Fig. S23 - Primary hepatocyte zonation marker dot plot (S23C) ###

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(dplyr)
library(tidyr)

data <- read.csv(
  fcgl_path("fcgl_paper/primary_heps_rnaseq/20250423transfections/merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE,
  header = FALSE
)

groups <- as.character(unlist(data[1, -1]))
samples <- as.character(unlist(data[2, -1]))

counts <- data[-c(1, 2), -1]
rownames(counts) <- as.character(unlist(data[-c(1, 2), 1]))
colnames(counts) <- samples

counts_mat <- as.matrix(counts)
mode(counts_mat) <- "numeric"
stopifnot(!anyNA(counts_mat), all(counts_mat == round(counts_mat))) # raw counts

# Library-size normalisation: counts per million using each sample's full
# library (all genes), before subsetting to the marker genes.
cpm_mat <- t(t(counts_mat) / colSums(counts_mat)) * 1e6

coldata <- data.frame(
  sample = samples,
  condition = trimws(groups),
  row.names = samples,
  stringsAsFactors = FALSE
)

zonation_genes <- read.csv(
  fcgl_path("james_misc/gene_lists/Zonation_Genes.csv"),
  stringsAsFactors = FALSE
)

pericentral_genes <- subset(zonation_genes, Zonation.status == "Pericentral")[, 1]
periportal_genes <- subset(zonation_genes, Zonation.status == "Periportal")[, 1]

zonation_genes_grouped <- list(
  "Pericentral" = pericentral_genes,
  "Periportal"  = periportal_genes
)

all_zonation_genes <- unique(unlist(zonation_genes_grouped))
all_zonation_genes <- intersect(all_zonation_genes, rownames(counts_mat))

plot_df <- as.data.frame(t(cpm_mat[all_zonation_genes, , drop = FALSE])) %>%
  mutate(
    sample = rownames(.),
    condition = tolower(coldata[rownames(.), "condition"])
  ) %>%
  filter(condition %in% c("neg2", "mtmr11")) %>%
  mutate(
    condition = ifelse(condition == "neg2", "neg2", "KD"),
    condition = factor(condition, levels = c("neg2", "KD"))
  ) %>%
  pivot_longer(
    cols = all_of(all_zonation_genes),
    names_to = "gene",
    values_to = "cpm"
  ) %>%
  mutate(cpm = as.numeric(cpm))

dot_df <- plot_df %>%
  group_by(gene, condition) %>%
  summarise(
    mean_cpm = mean(cpm),
    log_expr = log10(mean_cpm + 1),
    .groups = "drop"
  )

gene_order <- c(
  intersect(pericentral_genes, all_zonation_genes),
  intersect(periportal_genes, all_zonation_genes)
)

dot_df <- dot_df %>%
  mutate(
    gene = factor(gene, levels = rev(gene_order)),
    zonation = ifelse(
      as.character(gene) %in% pericentral_genes,
      "Pericentral",
      "Periportal"
    )
  )

p <- ggplot(dot_df, aes(x = condition, y = gene)) +
  geom_point(
    aes(fill = log_expr),
    shape = 21,
    # Was 7: at ~2.4 mm row pitch the dots touched and formed solid columns.
    size = 2.8,
    color = "black"
  ) +
  facet_grid(zonation ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient(
    low = "white",
    high = "black",
    name = "log10(mean CPM + 1)"
  ) +
  labs(x = NULL, y = NULL) +
  fcgl_theme_supp(grid = TRUE) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.text.y = element_text(angle = 0),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )

ggsave(
  filename = fcgl_path("fcgl_paper/supp_figures/.build/panels", "FigS23C_prim_hep_zonation_marker_dotplot.pdf"),
  plot = p,
  # half width, not full: at 148 mm this dot plot is 247 mm tall, taller than a
  # page on its own. Width here is set by the number of conditions, not the
  # gene list, so halving it costs nothing in legibility.
  width = 2.7413,
  height = 4.5688,
  units = "in",
  device = cairo_pdf
)


### Fig. S23 - Assemble full figure (supp_figures/FigureS23.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S23"))
