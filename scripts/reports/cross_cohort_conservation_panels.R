# Cross-cohort conservation of the Four Core Genotypes (FCG) results: four panels, drawn from the
# tables of Workflow 55. They have no letter yet, so they are written to results/figure_panels/_candidates.
#
#   lipids    each lipid's sex effect in seven cohorts against its FCG gonadal effect
#   genes     share of FCG-biased genes and transcription factors with the FCG direction, by cohort
#   enzymes   sex bias of the lipid-metabolic enzyme panel in six transcriptomes and two proteomes
#   zonation  the same share for zonation in each sex and for the sex x zone interaction
#
# In genes and zonation the grey bar is the central 95% of the shares that relabelled samples give.
#
# Usage: Rscript scripts/reports/cross_cohort_conservation_panels.R [--output=DIR] [--results=results/current]
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
suppressPackageStartupMessages(library(ggplot2))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
args <- commandArgs(TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub("^--[a-z]+=", "", hit[[1L]]) else default
}
OUT <- opt("output", "results/figure_panels/_candidates")
RESULTS <- opt("results", "results/current")
read <- function(section, name) utils::read.csv(Sys.glob(file.path(RESULTS, paste0(section, "_*"), "cross_cohort_conservation", name)))
FEMALE <- unname(GONADAL_COLORS[["Ovaries"]]); MALE <- unname(GONADAL_COLORS[["Testes"]])
save_panel <- function(plot, name, width = 280, height = 190) {
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
  manuscript_panel_graphics(plot, file.path(OUT, paste0("cross_cohort_", name)), width * 25.4 / 72, height * 25.4 / 72)
}
LABELS <- c("B6 38 wk" = "B6 38 weeks", "Cyp2c38 WT" = "*Cyp2c38* controls", "Pnpla3 WT" = "*Pnpla3* controls",
  "GDX sham" = "Gonadectomy shams", "Sorted hepatocytes" = "Sorted hepatocytes",
  "CF453 SD" = "CF453 standard diet", "CF453 WD" = "CF453 Western diet", "TMT proteome" = "TMT proteome",
  "Cyp2c38 WT proteome" = "Astral proteome", "FCG" = "FCG", "Sorted hepatocytes vs MALDI-MSI" = "Lipids, sorted *vs* imaging")
sexes <- function(title) sub("\u2640", sprintf("<b style='color:%s;font-size:9.5pt'>\u2640</b>", FEMALE),
  sub("\u2642", sprintf("<b style='color:%s;font-size:9.5pt'>\u2642</b>", MALE), title))
small <- theme(axis.text = element_text(size = 6.4), strip.background = element_blank(), strip.clip = "off")

## ---- lipids ----
points <- read("01", "lipid_points.csv"); stats <- read("01", "lipid_summary.csv")
stopifnot("a lipid cohort is missing" = setequal(points$cohort, names(LABELS)[1:7]))
points$cohort <- factor(points$cohort, names(LABELS)[1:7]); stats$cohort <- factor(stats$cohort, names(LABELS)[1:7])
X <- 3; Y <- 4
stopifnot("too many lipids are held at the axis limits" = mean(abs(points$fcg_log2fc) > X | abs(points$cohort_log2fc) > Y) < .03)
message(sprintf("lipids: %d of %d points held at the limits", sum(abs(points$fcg_log2fc) > X | abs(points$cohort_log2fc) > Y), nrow(points)))
clip <- function(v, limit) pmax(pmin(v, limit), -limit)
points$bias <- ifelse(points$fcg_fdr > .05, "none", ifelse(points$fcg_log2fc > 0, "male", "female"))
points <- points[order(points$bias != "none"), ]
short <- replace(LABELS, c("CF453 SD", "CF453 WD"), c("CF453 SD", "CF453 WD"))
strip <- stats::setNames(sprintf("%s<br>r = %.2f, %.0f%%", short[as.character(stats$cohort)], stats$r_all, stats$pct_same), stats$cohort)
save_panel(ggplot(points, aes(clip(fcg_log2fc, X), clip(cohort_log2fc, Y), colour = bias)) +
  geom_point(size = .45, stroke = 0, alpha = .8) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey32", linewidth = .2) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32", linewidth = .2) +
  facet_wrap(~cohort, nrow = 2, labeller = as_labeller(strip)) +
  scale_colour_manual(values = c(none = "grey75", male = MALE, female = FEMALE), guide = "none") +
  scale_x_continuous(breaks = c(-2, 0, 2), limits = c(-X, X), labels = msp_minus) +
  scale_y_continuous(breaks = c(-4, -2, 0, 2, 4), limits = c(-Y, Y), labels = msp_minus) +
  labs(x = sexes("**Gonadal sex effect in FCG** (log<sub>2</sub> fold change, \u2642 \u2212 \u2640)"),
    y = sexes("**Sex effect in cohort**<br>(log<sub>2</sub> fold change, \u2642 \u2212 \u2640)")) +
  msp_theme(8) + msp_markdown_titles(c("x", "y")) + small +
  theme(strip.text = ggtext::element_markdown(size = 6.4, lineheight = 1.1, margin = margin(0, 0, 2, 0)),
    panel.spacing.x = grid::unit(2, "mm"), panel.spacing.y = grid::unit(1.6, "mm")), "lipids")

## ---- genes and zonation: share with the FCG direction ----
share_plot <- function(d, facets, headings, x_title) {
  d <- d[d$measure %in% facets, ]
  d$measure <- factor(d$measure, facets)
  d$row <- factor(LABELS[d$cohort], rev(unique(LABELS[names(LABELS) %in% d$cohort])))
  # Black, the agreement exceeds chance (p < 0.05); white, it does not; grey, no per-mouse data to permute.
  d$fill <- ifelse(is.na(d$p_permutation), "grey60", ifelse(d$p_permutation < .05, "black", "white"))
  d$shape <- ifelse(grepl("proteome", d$cohort), 24, ifelse(grepl("MALDI", d$cohort), 23, 21))
  ggplot(d, aes(pct_same, row)) +
    geom_segment(aes(x = chance_low_pct, xend = chance_high_pct, yend = row), colour = "grey84", linewidth = msp_pt_to_linewidth(5), na.rm = TRUE) +
    geom_vline(xintercept = 50, linetype = "dashed", colour = "grey32", linewidth = .2) +
    geom_point(aes(fill = I(fill), shape = I(shape)), size = 1.6, stroke = .35) +
    facet_wrap(~measure, nrow = 1) +
    lapply(seq_along(facets), function(i) msp_sex_heading(headings[i], data.frame(measure = factor(facets[i], facets)),
      grid::unit(.5, "npc"), grid::unit(1, "npc") + grid::unit(5, "bigpts"), size = 7)) +
    scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = expansion(add = 3)) +
    labs(x = x_title, y = NULL) + coord_cartesian(clip = "off") + msp_theme(8) + msp_markdown_titles("x") + small +
    theme(strip.text = element_blank(), axis.text.y = ggtext::element_markdown(size = 7, colour = "black"),
      axis.ticks.y = element_blank(), panel.spacing.x = grid::unit(3, "mm"), plot.margin = margin(16, 6, 4, 4, "pt"))
}
genes <- read("02", "gene_and_tf_summary.csv")
save_panel(share_plot(genes[genes$set == "FCG FDR < 0.05", ], c("gene", "TF activity"),
  c("Sex-biased genes", "Transcription factor activity"), "**Same direction as in FCG** (%)"), "genes", height = 170)

zones <- read("04", "gene_zonation_summary.csv"); lipid_zones <- read("04", "lipid_zonation_summary.csv")
zones <- rbind(zones[zones$set == "FCG FDR < 0.05", intersect(names(zones), names(lipid_zones))],
  lipid_zones[lipid_zones$set == "imaging FDR < 0.05", intersect(names(zones), names(lipid_zones))])
save_panel(share_plot(zones, c("zonation in females", "zonation in males", "sex x zone interaction"),
  c("Zonation, \u2640", "Zonation, \u2642", "Sex \u00d7 zone"), "**Same direction as in reference** (%)"), "zonation", width = 270, height = 170)

## ---- enzymes ----
enzymes <- read("03", "enzyme_enrichment.csv")
enzymes <- enzymes[enzymes$universe == "shared", ]
stopifnot("an enzyme layer is missing" = nrow(enzymes) == 8L)
order <- c("FCG", "GDX sham", "Pnpla3 WT", "Sorted hepatocytes", "CF453 SD", "CF453 WD", "TMT proteome", "Cyp2c38 WT proteome")
measures <- c("Enzymes among sex-biased<br>features (odds ratio)", "Probability of larger |t|<br>than another gene")
long <- rbind(data.frame(cohort = enzymes$cohort, measure = measures[1L], value = log2(enzymes$odds_ratio),
    low = log2(enzymes$ci_low), high = log2(enzymes$ci_high), fill = ifelse(enzymes$ci_low > 1, "black", "white")),
  data.frame(cohort = enzymes$cohort, measure = measures[2L], value = enzymes$larger_t_probability, low = NA, high = NA,
    fill = ifelse(is.na(enzymes$p_larger_t_permutation), "grey60", ifelse(enzymes$p_larger_t_permutation < .05, "black", "white"))))
long$measure <- factor(long$measure, measures)
long$row <- factor(LABELS[long$cohort], rev(LABELS[order]))
long$layer <- factor(ifelse(grepl("proteome", long$cohort), "Protein", "RNA"), c("RNA", "Protein"))
stopifnot(all(range(long$low, long$high, na.rm = TRUE) > -.6 & range(long$low, long$high, na.rm = TRUE) < 1.8),
  all(enzymes$larger_t_probability > .49 & enzymes$larger_t_probability < .61))
frame <- data.frame(measure = factor(rep(measures, each = 2L), measures), value = c(-.6, 1.8, .48, .6),
  row = factor("FCG", levels(long$row)), layer = factor("RNA", levels(long$layer)))
save_panel(ggplot(long, aes(value, row)) + geom_blank(data = frame) +
  geom_vline(data = data.frame(measure = factor(measures, measures), at = c(0, .5)), aes(xintercept = at),
    linetype = "dashed", colour = "grey32", linewidth = .2) +
  geom_segment(aes(x = low, xend = high, yend = row), linewidth = msp_pt_to_linewidth(.5), na.rm = TRUE) +
  geom_point(aes(fill = I(fill), shape = I(ifelse(layer == "RNA", 21, 24))), size = 1.6, stroke = .35) +
  facet_grid(layer ~ measure, scales = "free", space = "free_y") +
  scale_x_continuous(breaks = function(x) if (max(x) > 1) c(0, 1) else c(.5, .55, .6),
    labels = function(x) if (any(x == 1, na.rm = TRUE)) 2^x else x) +
  scale_y_discrete(limits = function(rows) intersect(levels(long$row), rows)) +
  labs(x = NULL, y = NULL) + coord_cartesian(clip = "off") + msp_theme(8) + small +
  theme(strip.text.x = ggtext::element_markdown(size = 7, lineheight = 1.1), strip.text.y = element_text(size = 7),
    axis.text.y = ggtext::element_markdown(size = 7, colour = "black"), axis.ticks.y = element_blank(),
    panel.spacing.x = grid::unit(4, "mm"), panel.spacing.y = grid::unit(2.5, "mm")), "enzymes")
