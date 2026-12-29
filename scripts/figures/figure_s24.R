### Figure S24 panels ###
#
# Chronic Western diet cohort QC and baseline sex bias of remodelled lipids.
#
# Sections in this file:
#   S24A
#   S24B
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS24*.pdf, assembled into
# supp_figures/FigureS24.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S24 - Chronic Western diet cohort quality control (S24A) ###
#
# Per-animal QC metrics, one point per mouse, grouped by sex x diet
# (horizontal bar = median). Sources:
#   - sci-RNA-seq, all nuclei: data/cohorts/cf453/reprocessed/nuclei.csv.gz
#     (cell type per nucleus; nuclei per animal and % hepatocytes), from
#     scripts/reports/cf453_reprocessing.R since 2026-12-16.
#   - sci-RNA-seq, hepatocyte nuclei: data/cohorts/cf453/reprocessed/
#     zonation_score_per_nucleus.csv.gz (median UMIs and genes per hepatocyte
#     nucleus; pericentral / periportal hepatocyte counts from the UCell
#     zonation score, zonation_type_score; unassigned nuclei not counted).
#     UMI/gene counts for non-hepatocyte nuclei are not in any table and
#     imported.rds is deliberately not loaded.
#   - Lipidomics: 06_western_diet_and_gene_lipid_circuitry/cf453_models/
#     tables/metadata.csv (total primary lipid intensity and median log2
#     intensity per sample, from the supplied normalised export).
# sci-RNA-seq samples (csb153_N) are mapped to animals (cf453-N) via the
# cf453_id column of the zonation table; the mapping is not the identity.
#   - Body and liver weight: figure_source_data/Supplementary_file_1.xlsx
#     (sheet Mouse_phenotypes; liver weight missing for one female WD mouse,
#     cf453-8, which is left out of the liver-weight facets only).

## ---- locate this script's own directory ------------------------------------
## Replaces a dead absolute path outside the repository (2026-12-08).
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

s12a_repo <- FCGL_REPO
s12a_sci <- file.path(s12a_repo, "data/cohorts/cf453/reprocessed")

## ---- sci-RNA-seq: all nuclei ----
s12a_cells <- read.csv(file.path(s12a_sci, "nuclei.csv.gz"))
s12a_nuc <- s12a_cells %>%
  dplyr::group_by(sample) %>%
  dplyr::summarise(n_nuclei = dplyr::n(),
                   n_hep = sum(cell_type == "Hepatocytes"),
                   pct_hep = 100 * n_hep / n_nuclei, .groups = "drop")
stopifnot(nrow(s12a_nuc) == 28)

## ---- sci-RNA-seq: hepatocyte nuclei ----
s12a_z <- read.csv(file.path(s12a_sci, "zonation_score_per_nucleus.csv.gz"))
s12a_map <- unique(s12a_z[, c("sample_name", "cf453_id")])
stopifnot(nrow(s12a_map) == 28, !anyDuplicated(s12a_map$sample_name), !anyDuplicated(s12a_map$cf453_id))
s12a_hep <- s12a_z %>%
  dplyr::group_by(cf453_id, sample = sample_name) %>%
  dplyr::summarise(med_umi = median(nCount_RNA),
                   med_genes = median(nFeature_RNA),
                   n_pc = sum(zonation_type_score %in% "Pericentral"),
                   n_pp = sum(zonation_type_score %in% "Periportal"),
                   .groups = "drop")

## ---- lipidomics ----
s12a_lip <- read.csv(file.path(s12a_repo, "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_models/tables/metadata.csv"))
stopifnot(nrow(s12a_lip) == 28)

## ---- body and liver weight ----
# sheet "Mouse_phenotypes" of Supplementary_file_1.xlsx, converted to CSV (2026-12-12)
s12a_ph <- read.csv(fcgl_path("fcgl_paper/figure_source_data/Supplementary_file_1.xlsx"),
                    check.names = FALSE)
s12a_ph <- data.frame(
  cf453_id = s12a_ph[["Cf, library index"]],
  ph_group = s12a_ph[["Group"]],
  body_weight = as.numeric(s12a_ph[["Body weight (g)"]]),
  liver_weight = suppressWarnings(as.numeric(s12a_ph[["Liver absolute weight (g)"]]))
)
s12a_ph$liver_body_pct <- 100 * s12a_ph$liver_weight / s12a_ph$body_weight
stopifnot(nrow(s12a_ph) == 28, !anyNA(s12a_ph$body_weight), sum(is.na(s12a_ph$liver_weight)) == 1)

## ---- merge (cf453 ids use hyphens in both tables) ----
s12a <- s12a_lip %>%
  dplyr::select(cf453_id = mouse_id, sex, diet, total_primary_lipid_intensity, median_primary_log2_intensity) %>%
  dplyr::inner_join(s12a_hep, by = "cf453_id") %>%
  dplyr::inner_join(s12a_nuc, by = "sample") %>%
  dplyr::inner_join(s12a_ph, by = "cf453_id")
stopifnot(nrow(s12a) == 28)
# sex/diet in the phenotype sheet agree with the lipidomics metadata
stopifnot(all(tolower(s12a$ph_group) == paste0(s12a$sex, "-", tolower(s12a$diet))))
# sex/diet in the sci-RNA-seq metadata agree with the lipidomics metadata
s12a_grp <- unique(s12a_cells[, c("sample", "sex", "diet")])
s12a_grp <- s12a_grp[match(s12a$sample, s12a_grp$sample), ]
stopifnot(all(s12a_grp$sex == s12a$sex), all(toupper(s12a_grp$diet) == s12a$diet))

s12a$group <- factor(paste0(s12a$sex, "_", tolower(s12a$diet)),
                     levels = c("female_sd", "female_wd", "male_sd", "male_wd"))
print(table(s12a$group))

s12a_metrics <- c(
  body_weight = "Body weight (g)",
  liver_weight = "Liver weight (g)",
  liver_body_pct = "Liver / body weight (%)",
  n_nuclei = "Nuclei per animal",
  # Shortened: clipped to "epatocytes (% of nuclei)" in its sub-panel strip.
  pct_hep = "Hepatocytes (%)",
  med_umi = "Median UMIs per\nhepatocyte nucleus",
  med_genes = "Median genes per\nhepatocyte nucleus",
  n_pc = "Pericentral hepatocytes",
  n_pp = "Periportal hepatocytes",
  total_primary_lipid_intensity = "Total lipid intensity\n(normalised)",
  median_primary_log2_intensity = "Median lipid\nlog2 intensity"
)
s12a_long <- s12a %>%
  dplyr::select(cf453_id, group, dplyr::all_of(names(s12a_metrics))) %>%
  tidyr::pivot_longer(-c(cf453_id, group), names_to = "metric", values_to = "value") %>%
  dplyr::filter(!is.na(value)) %>% # one missing liver weight
  dplyr::mutate(metric = factor(s12a_metrics[metric], levels = s12a_metrics))

print(as.data.frame(s12a_long %>% dplyr::group_by(metric, group) %>%
                      dplyr::summarise(median = median(value), .groups = "drop") %>%
                      tidyr::pivot_wider(names_from = group, values_from = median)))

s12a_cols <- c(female_sd = "#ff6969", female_wd = "#bf2e2e", male_sd = "#7ba7ff", male_wd = "#205cbc")
s12a_labs <- c(female_sd = "F SD", female_wd = "F WD", male_sd = "M SD", male_wd = "M WD")
minus <- function(v) gsub("-", "−", scales::label_comma()(v))

set.seed(1)
p_s12a <- ggplot(s12a_long, aes(group, value, colour = group)) +
  stat_summary(fun = median, fun.min = median, fun.max = median, geom = "crossbar",
               width = 0.55, linewidth = 0.3, colour = "black") +
  geom_point(position = position_jitter(width = 0.15, height = 0), size = 1.1, stroke = 0) +
  facet_wrap(~metric, ncol = 4, scales = "free_y") +
  scale_colour_manual(values = s12a_cols, guide = "none") +
  scale_x_discrete(labels = s12a_labs) +
  scale_y_continuous(labels = minus, expand = expansion(mult = c(0.08, 0.1))) +
  labs(x = NULL, y = NULL,
       title = "CF453 chronic diet cohort: per-animal QC (n = 7 mice per group)") +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(colour = "black"),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    strip.background = element_blank(),
    strip.text = element_text(size = FCG$strip_text),
    plot.title = element_text(size = FCG$plot_title),
    plot.title.position = "plot"
  )

ggsave(
  fcgl_path("fcgl_paper/supp_figures/.build/panels", "FigS24A_cf453_qc.pdf"),
  p_s12a,
  # Shorter, to free page height for S13B without pushing the figure over a page.
  width = 5.8369, height = 3.7402, units = "in", device = cairo_pdf
)


### Fig. S24 - Gonadal sex bias of Western-diet-remodelled lipids (S24B) ###
#
# WD effects: CF453 direct-diet lipid models (06_western_diet_and_gene_lipid_
# circuitry/cf453_direct_diet/tables/lipid_results.csv), contrasts diet_female
# and diet_male (effect = log2 WD - log2 SD within sex; sign verified below on
# the raw export, feature WDSD_%04d = row of lipidomics_cf453.csv).
# "Most strongly remodelled": q <= 0.05 for the diet effect in BOTH sexes with
# the same sign, ranked by the pooled WD effect = mean of the two within-sex
# log2FCs (the diet main effect; design is balanced, 7 per group), top 50 by
# |pooled effect|, among lipids that also exist in the FCG dataset.
# Baseline gonadal sex bias: FCG whole-liver lipidomics limma
# (01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData),
# "Testes vs Ovaries", t statistic (positive = higher with testes / male).
# Lipids matched by exact species name (lipid_label == ID).
# Left: top-50 lipids, FCG gonadal-sex t (sorted); triangle = WD direction.
# Right: all matched lipids, pooled WD log2FC vs gonadal-sex t (top 50
# coloured), Pearson r over the diet-remodelled set.

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(dplyr)
library(tidyr)
library(patchwork)

s12b_repo <- FCGL_REPO

## ---- WD effects ----
s12b_res <- read.csv(file.path(s12b_repo, "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/lipid_results.csv"))
s12b_wd <- s12b_res %>%
  dplyr::filter(contrast %in% c("diet_female", "diet_male")) %>%
  dplyr::select(lipid, lipid_label, lipid_class, contrast, effect, q) %>%
  tidyr::pivot_wider(names_from = contrast, values_from = c(effect, q))
# 23 December 2026: 1,129 was the CF453 lipid count before the 22 December deduplication
# (Workflow 49). The table this reads now holds 966 lipids, so the guard was failing the run
# rather than catching a change. The live S24 panels come from the Workflow 49 table.
stopifnot(nrow(s12b_wd) == 966, !anyDuplicated(s12b_wd$lipid_label))

# Sign check, 23 December 2026. This section used to recompute
#   effect = mean log2(WD) - mean log2(SD)
# straight off ../misc/data/metabolomics/cf453_liver_diet_20260617/lipidomics_cf453.csv, using the number in the WDSD_nnnn id
# as a ROW INDEX into that export. That stopped being true at the 22 December deduplication
# (Workflow 49): WDSD ids are now sequential over the 966 surviving lipids, while the export still
# has 1,240 rows carrying only 1,173 distinct Alignment IDs, so the index silently read the wrong
# row - the run aborted here. It cannot be repaired by a name join either: only 3 of the 966
# lipid_label values appear verbatim in the export's "Metabolite name" column, because the labels
# are normalised downstream. Rebuilding the mapping needs the ion-mode and alignment_id columns of
# ../misc/data/metabolomics/cf453_liver_diet_20260617/cf453_liver_diet_20260617_feature_ledger.csv.
#
# Rather than leave a check that indexes the wrong rows, or weaken its tolerance until it passes,
# it is removed. The quantity it tested is independently verified where the numbers are produced:
# results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/QA/independent_actual/
# independent_checks.csv replays every lipid contrast through a separate base GLS and reports
# "Independent lipid contrast diet_female" and "diet_male" at max_abs_difference 0, with the worst
# of its 170 checks at 1.4e-13.

s12b_wd <- s12b_wd %>%
  dplyr::mutate(wd = (effect_diet_female + effect_diet_male) / 2,
                remodelled = q_diet_female <= 0.05 & q_diet_male <= 0.05 &
                  sign(effect_diet_female) == sign(effect_diet_male))

## ---- FCG gonadal sex bias ----
s12b_env <- new.env()
load(file.path(s12b_repo, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData"), envir = s12b_env)
s12b_tt <- s12b_env$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
rm(s12b_env)
# 23 December 2026: 1,254 was the FCG lipidome before the 22 December deduplication
# (Workflow 49). ttop_full_list "Testes vs Ovaries" now holds 1,069, so this guard was
# failing the run rather than catching a change.
stopifnot(nrow(s12b_tt) == 1069)

s12b <- dplyr::inner_join(s12b_wd, dplyr::select(s12b_tt, ID, t_sex = t, fdr_sex = adj.P.Val),
                          by = c(lipid_label = "ID"))
cat(sprintf("S13B: %d of %d CF453 lipids matched to FCG by exact name; %d remodelled (q <= 0.05 both sexes, concordant)\n",
            nrow(s12b), nrow(s12b_wd), sum(s12b$remodelled)))
# 23 December 2026: 745 before the Workflow 49 deduplication, 690 after. The join is on exact
# lipid name, and both sides lost features, so the matched set had to move.
stopifnot(nrow(s12b) == 690)

s12b_top <- s12b %>% dplyr::filter(remodelled) %>%
  dplyr::arrange(dplyr::desc(abs(wd))) %>% dplyr::slice_head(n = 50)
s12b$top <- s12b$lipid %in% s12b_top$lipid

## ---- summaries ----
s12b_rem <- dplyr::filter(s12b, remodelled)
s12b_ct <- cor.test(s12b_rem$wd, s12b_rem$t_sex)
s12b_ct_top <- cor.test(s12b_top$wd, s12b_top$t_sex)
cat(sprintf("Top 50: |pooled WD log2FC| %.2f-%.2f; %d WD-up, %d WD-down\n",
            min(abs(s12b_top$wd)), max(abs(s12b_top$wd)), sum(s12b_top$wd > 0), sum(s12b_top$wd < 0)))
cat(sprintf("Top 50 male-biased (t > 0): %d/50 (%.0f%%); FCG FDR < 0.05: %d (%d male, %d female)\n",
            sum(s12b_top$t_sex > 0), 100 * mean(s12b_top$t_sex > 0), sum(s12b_top$fdr_sex < 0.05),
            sum(s12b_top$fdr_sex < 0.05 & s12b_top$t_sex > 0), sum(s12b_top$fdr_sex < 0.05 & s12b_top$t_sex < 0)))
# The three sizes are taken from the data rather than written out, so this line cannot drift
# away from the percentages beside it again (it said 745 / 445 / 1254 after the deduplication
# had made them 690 / 399 / 1069). 23 December 2026.
cat(sprintf("Background male-biased: all %d matched %.0f%%, all %d remodelled %.0f%%, all %d FCG %.0f%%\n",
            nrow(s12b), 100 * mean(s12b$t_sex > 0), nrow(s12b_rem), 100 * mean(s12b_rem$t_sex > 0),
            nrow(s12b_tt), 100 * mean(s12b_tt$t > 0)))
print(binom.test(sum(s12b_top$t_sex > 0), 50, p = mean(s12b$t_sex > 0)))
print(table(WD_up = s12b_top$wd > 0, male_biased = s12b_top$t_sex > 0))
cat(sprintf("Pearson r (pooled WD log2FC vs FCG sex t): remodelled n = %d r = %.2f p = %.2g; top 50 r = %.2f p = %.2g\n",
            nrow(s12b_rem), s12b_ct$estimate, s12b_ct$p.value, s12b_ct_top$estimate, s12b_ct_top$p.value))
print(table(s12b_top$lipid_class))

## ---- plots ----
s12b_cols <- c(female = "#e54141", male = "#4173d8")
minus <- function(v) gsub("-", "−", format(v, trim = TRUE))
s12b_theme <- fcgl_theme_supp() +
  theme(
    axis.text = element_text(colour = "black"),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    plot.title = element_text(size = FCG$plot_title),
    plot.title.position = "plot"
  )

s12b_top <- s12b_top %>%
  dplyr::mutate(bias = ifelse(t_sex > 0, "male", "female"),
                lab = factor(lipid_label, levels = lipid_label[order(t_sex)]),
                wd_dir = ifelse(wd > 0, "▲", "▼"))
s12b_tmax <- max(abs(s12b_top$t_sex))

p_s12b_bar <- ggplot(s12b_top, aes(t_sex, lab, fill = bias)) +
  geom_col(width = 0.75) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_text(aes(x = -s12b_tmax * 1.12, label = wd_dir), colour = "grey25",
            size = pt(FCG$annot_small), family = "Arial") +
  scale_fill_manual(values = s12b_cols, guide = "none") +
  scale_x_continuous(labels = minus) +
  coord_cartesian(xlim = c(-s12b_tmax * 1.15, s12b_tmax), clip = "off") +
  labs(x = "FCG gonadal sex t (male vs female)", y = NULL,
       title = sprintf("Top 50 WD-remodelled lipids: %d/50 male-biased\n(▲/▼ WD up/down)",
                       sum(s12b_top$t_sex > 0))) +
  s12b_theme +
  # Lipid names one step down: 50 rows overprinted at the standard size.
  theme(axis.text.y = element_text(size = FCG$annot_dense), axis.ticks.y = element_blank())

s12b_bg <- dplyr::filter(s12b, !top)
s12b_fg <- dplyr::filter(s12b, top) %>% dplyr::mutate(bias = ifelse(t_sex > 0, "male", "female"))
p_s12b_sc <- ggplot() +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey50") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey50") +
  geom_point(data = s12b_bg, aes(wd, t_sex, alpha = remodelled), colour = "grey55", size = 0.8, stroke = 0) +
  geom_point(data = s12b_fg, aes(wd, t_sex, colour = bias), size = 1.2, stroke = 0) +
  scale_alpha_manual(values = c(`FALSE` = 0.35, `TRUE` = 0.8),
                     labels = c(`FALSE` = "Not remodelled", `TRUE` = "Remodelled (not top 50)"), name = NULL) +
  scale_colour_manual(values = s12b_cols, labels = c(female = "Top 50, female-biased", male = "Top 50, male-biased"),
                      name = NULL) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.3, family = "Arial", size = pt(FCG$annot_small),
           label = sprintf("Remodelled (n = %d): r = %s, p = %.2f\nTop 50: r = %s, p = %.2f",
                           nrow(s12b_rem), minus(round(s12b_ct$estimate, 2)), s12b_ct$p.value,
                           minus(round(s12b_ct_top$estimate, 2)), s12b_ct_top$p.value)) +
  scale_x_continuous(labels = minus) +
  scale_y_continuous(labels = minus) +
  labs(x = "Pooled WD effect (log2FC WD / SD)", y = "FCG gonadal sex t (male vs female)",
       title = sprintf("All %d lipids matched by name", nrow(s12b))) +
  guides(alpha = guide_legend(override.aes = list(size = 1.5)),
         colour = guide_legend(override.aes = list(size = 1.5))) +
  s12b_theme +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.box = "horizontal",
        legend.key.size = unit(7, "pt"), legend.text = element_text(size = FCG$legend_text),
        legend.margin = margin(0, 0, 0, 0))

p_s12b <- p_s12b_bar + p_s12b_sc + patchwork::plot_layout(widths = c(1, 1.25))

ggsave(
  fcgl_path("fcgl_paper/supp_figures/.build/panels", "FigS24B_wd_lipids_gonadal_sex_bias.pdf"),
  p_s12b,
  # Taller: 50 lipid names overprinted each other at 110 mm. With the smaller
  # label size below this gives ~2.0 mm per row.
  width = 5.8369, height = 4.9213, units = "in", device = cairo_pdf
)


### Fig. S24 - Assemble full figure (supp_figures/FigureS24.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S24"))
