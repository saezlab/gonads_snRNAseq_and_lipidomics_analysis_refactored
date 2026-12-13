### Figure S17 panels ###
#
# Xenium zonation images and UCell zonation score assignment.
#
# Sections in this file:
#   S17B
#
# Drawn as dashed placeholders by the assembler (no data yet or not rendered in R): S17A.
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS17*.pdf, assembled into
# supp_figures/FigureS17.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S17 - UCell zonation score assignment (S17B) ###
#
# How hepatocyte nuclei were assigned to the pericentral (PC) or periportal
# (PP) zone (replaces the earlier Cyp2e1/Cyp2f2 threshold scatter). Score as in
# preprocessing_01_fcg_snrnaseq.R (score-based section): UCell signature scores over the
# expanded PC and PP marker sets (PC_UCell, PP_UCell) are each standardised
# over all hepatocyte nuclei (PC_z, PP_z) and zonation_score = PC_z - PP_z.
# Nuclei with no detected marker at one pole are not scorable (score NA).
# Scorable nuclei are called Pericentral if zonation_score > 0, otherwise
# Periportal (single global cut, identical for all animals).
# Histogram of zonation_score for scorable nuclei, one row per gonadal sex,
# bars coloured by the zone call (dark = PC, light = PP); dashed line = cut.
# 43 FCG mice; 280,620 hepatocyte nuclei: 123,726 PC, 114,577 PP, 42,317 not
# scorable.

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
library(data.table)

s4b <- data.table::fread(
  fcgl_path("fcgl_paper/fcg_sci/zonation_score_per_nucleus.csv.gz"),
  select = c("sample_name", "gonadal_type", "group", "zonation_score", "scorable", "zonation_type_score")
) %>%
  as.data.frame() %>%
  dplyr::filter(group != "XYT-WT") # FCG animals only

# checks: cohort, counts and the assignment rule
stopifnot(
  length(unique(s4b$sample_name)) == 43,
  nrow(s4b) == 280620,
  all(is.na(s4b$zonation_score) == !s4b$scorable),
  identical(is.na(s4b$zonation_type_score), is.na(s4b$zonation_score)),
  all((s4b$zonation_score > 0) == (s4b$zonation_type_score == "Pericentral"), na.rm = TRUE),
  sum(s4b$zonation_type_score == "Pericentral", na.rm = TRUE) == 123726,
  sum(s4b$zonation_type_score == "Periportal", na.rm = TRUE) == 114577,
  sum(!s4b$scorable) == 42317
)

s4b$gonad <- factor(s4b$gonadal_type, levels = c("Ovaries", "Testes"))
s4b$fill <- paste0(
  ifelse(s4b$gonad == "Ovaries", "F", "M"),
  ifelse(is.na(s4b$zonation_score), "NA", ifelse(s4b$zonation_score > 0, "PC", "PP"))
)
sex_zone_cols_s4b <- c(
  "FPP" = "#ff6969", # light red
  "FPC" = "#bf2e2e", # dark red
  "MPC" = "#205cbc", # dark blue
  "MPP" = "#7ba7ff" # light blue
)

# per-gonad counts for the annotation
fmt <- function(x) format(x, big.mark = ",")
s4b_n <- s4b %>%
  dplyr::group_by(gonad) %>%
  dplyr::summarise(
    n_pc = sum(zonation_type_score == "Pericentral", na.rm = TRUE),
    n_pp = sum(zonation_type_score == "Periportal", na.rm = TRUE),
    n_na = sum(!scorable),
    n_mice = dplyr::n_distinct(sample_name),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    lab_pc = paste0("PC\nn = ", fmt(n_pc)),
    lab_pp = paste0("PP\nn = ", fmt(n_pp)),
    lab_na = paste0("Not scorable\nn = ", fmt(n_na)),
    strip = paste0(ifelse(gonad == "Ovaries", "Gonadal female", "Gonadal male"), " (", n_mice, " mice)")
  )
print(s4b_n)
stopifnot(sum(s4b_n$n_mice) == 43)
strip_lab <- setNames(s4b_n$strip, as.character(s4b_n$gonad))

s4b_sc <- dplyr::filter(s4b, scorable)
# bins of width 0.2 with an edge at 0 (the rank-based score is discretised,
# narrower bins look spiky), so no bar straddles the cut
y_top <- max(table(cut(s4b_sc$zonation_score, seq(-4.6, 7.6, 0.2)), s4b_sc$gonad))

p_s4b <- ggplot(s4b_sc, aes(x = zonation_score, fill = fill)) +
  geom_histogram(aes(colour = fill), binwidth = 0.2, boundary = 0, linewidth = 0.1) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "black") +
  geom_text(data = s4b_n, aes(x = 0.25, y = y_top * 1.32, label = lab_pc), inherit.aes = FALSE,
            hjust = 0, vjust = 1, size = pt(FCG$annot_small), family = "Arial", lineheight = 0.9) +
  geom_text(data = s4b_n, aes(x = -0.25, y = y_top * 1.32, label = lab_pp), inherit.aes = FALSE,
            hjust = 1, vjust = 1, size = pt(FCG$annot_small), family = "Arial", lineheight = 0.9) +
  geom_text(data = s4b_n, aes(x = 6.9, y = y_top * 1.32, label = lab_na), inherit.aes = FALSE,
            hjust = 1, vjust = 1, size = pt(FCG$annot_small), family = "Arial", lineheight = 0.9, colour = "grey40") +
  facet_wrap(~gonad, ncol = 1, labeller = as_labeller(strip_lab)) +
  scale_fill_manual(values = sex_zone_cols_s4b, guide = "none") +
  scale_colour_manual(values = sex_zone_cols_s4b, guide = "none") +
  scale_x_continuous(breaks = seq(-4, 6, 2), labels = function(x) sub("-", "−", x)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02)), limits = c(0, y_top * 1.33),
                     labels = function(x) format(x, big.mark = ",")) +
  labs(
    # Wrapped: the single-line title was cut at "42,317 not sc".
    title = paste0("All 43 mice: ", fmt(sum(s4b_n$n_pc)), " PC, ", fmt(sum(s4b_n$n_pp)), " PP\n",
                   fmt(sum(s4b_n$n_na)), " not scorable"),
    x = "Zonation score (PC − PP, standardised UCell)",
    y = "Hepatocyte nuclei"
  ) +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(colour = "black"),
    strip.background = element_blank(),
    strip.text = element_text(size = FCG$strip_text, hjust = 0),
    plot.title = element_text(size = FCG$plot_title, hjust = 0),
    plot.title.position = "plot",
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black")
  )

ggsave(
  fcgl_path("fcgl_paper/supp_figures/.build/panels", "FigS17B_zonation_score_assignment.pdf"),
  p_s4b,
  width = 2.7413, height = 2.7413, units = "in", device = cairo_pdf
)


### Fig. S17 - Assemble full figure (supp_figures/FigureS17.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S17"))
