### Figure S20 panels ###
#
# Wnt/beta-catenin and HIF2a-VHL sex bias; RNA FISH compartment proportions.
#
# Sections in this file:
#   S20A
#
# Drawn as dashed placeholders by the assembler (no data yet or not rendered in R): S20B.
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS20*.pdf, assembled into
# supp_figures/FigureS20.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S20 - Sex bias of the Wnt/beta-catenin and HIF2a-VHL programmes (S20A) ###
#
# Gonadal-sex t-statistic (testes vs ovaries; negative = female-biased, red;
# positive = male-biased, blue) of Wnt/beta-catenin pericentral programme genes
# (Glul, Axin2, Lgr5, Znrf3) and HIF2a-VHL genes (Epas1, Vegfa, Bnip3, Vhl) in
# hepatocyte pseudobulk and within each compartment. Same t source as S19C:
#   hepatocyte pseudobulk: Table S3, "Testes vs Ovaries_tval_Hepatocytes"
#     (FDR from 02_.../pseudobulk/ttop_full_long.csv);
#   within pericentral / periportal: Table S10 (score-based donor x zone
#     pseudobulks), centraltestes_vs_centralova / portaltestes_vs_portalova.
# Numbers are t; * FDR < 0.05.
# Values (pseudobulk / PC / PP): Glul -5.42 / -1.75 / -0.57; Axin2 -4.57 /
# -1.54 / -0.76; Lgr5 -3.90 / -2.03 / -0.56; Znrf3 -5.59 / -7.30 / -1.98;
# Epas1 -3.68 / -5.61 / -3.59; Vegfa -3.40 / -5.47 / -3.42; Bnip3 -3.14 /
# -3.09 / -4.27; Vhl +5.10 / +5.31 / +3.65.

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
## ---------------------------------------------------------------------------

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(dplyr)
library(data.table)
library(tidyr)

res_dir <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current"
s9a_genes <- data.frame(
  gene = c("Glul", "Axin2", "Lgr5", "Znrf3", "Epas1", "Vegfa", "Bnip3", "Vhl"),
  programme = rep(c("Wnt/β-catenin", "HIF2α–VHL"), each = 4)
)

pb_t <- data.table::fread(file.path(res_dir, "02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS3_FCG_sciRNAseq_as_run.csv"),
                          select = c("ID", "Testes vs Ovaries_tval_Hepatocytes")) %>%
  as.data.frame() %>%
  dplyr::transmute(gene = ID, context = "Hepatocyte\npseudobulk", t = `Testes vs Ovaries_tval_Hepatocytes`)
pb_fdr <- data.table::fread(file.path(res_dir, "02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv")) %>%
  as.data.frame() %>%
  dplyr::filter(contrast == "Testes vs Ovaries", cell_type == "Hepatocytes") %>%
  dplyr::transmute(gene, fdr = adj.P.Val)
pb <- dplyr::left_join(pb_t, pb_fdr, by = "gene")

zone_ctx <- c("centraltestes_vs_centralova" = "Within\npericentral",
              "portaltestes_vs_portalova" = "Within\nperiportal")
zn <- data.table::fread(file.path(res_dir, "04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS10_zonation_differential_results.csv")) %>%
  as.data.frame() %>%
  dplyr::filter(contrast %in% names(zone_ctx)) %>%
  dplyr::transmute(gene, context = zone_ctx[contrast], t, fdr = adj.P.Val)

s9a <- dplyr::bind_rows(pb, zn) %>%
  dplyr::inner_join(s9a_genes, by = "gene")
stopifnot(nrow(s9a) == 3 * 8, !anyNA(s9a$t), !anyNA(s9a$fdr))
print(as.data.frame(tidyr::pivot_wider(s9a[, c("gene", "context", "t")], names_from = context, values_from = t)), digits = 3)

s9a <- s9a %>%
  dplyr::mutate(
    gene = factor(gene, levels = rev(s9a_genes$gene)),
    programme = factor(programme, levels = c("Wnt/β-catenin", "HIF2α–VHL")),
    context = factor(context, levels = c("Hepatocyte\npseudobulk", "Within\npericentral", "Within\nperiportal")),
    label = paste0(sub("-", "−", sprintf("%.2f", t)), ifelse(fdr < 0.05, "*", "")),
    txt_col = ifelse(abs(t) > 5, "white", "black")
  )
write.csv(dplyr::mutate(s9a, context = gsub("\n", " ", context)),
          file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data", "FigS20A_wnt_hif2a_sex_t.csv"),
          row.names = FALSE)

p_s9a <- ggplot(s9a, aes(x = context, y = gene, fill = t)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = label, colour = txt_col), size = pt(FCG$annot_small), family = "Arial") +
  facet_grid(programme ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#D54D48", mid = "white", high = "#526FB1", midpoint = 0,
                       limits = c(-8, 8), oob = scales::squish, breaks = c(-8, -4, 0, 4, 8),
                       labels = c("−8", "−4", "0", "4", "8"),
                       name = "Sex t\n(gonadal male vs female)") +
  scale_colour_identity() +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  fcgl_theme_supp(grid = TRUE) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.text.y = element_text(face = "italic"),
    panel.grid = element_blank(),
    strip.text.y = element_text(angle = -90, size = FCG$strip_text),
    # Legend below rather than beside: at 43 mm wide the three two-line column
    # headers overprinted each other and the colour bar was cut off. Moving it
    # out of the row gives the whole panel width to the heatmap.
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(size = FCG$legend_title, vjust = 1),
    legend.text = element_text(size = FCG$legend_text),
    legend.key.width = unit(0.55, "cm"),
    legend.key.height = unit(0.22, "cm"),
    legend.margin = margin(0, 0, 0, 0)
  ) +
  guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5))

ggsave(
  file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels", "FigS20A_wnt_hif2a_sex_bias.pdf"),
  p_s9a,
  width = SUPP$half, height = 58, units = "mm", device = cairo_pdf
)


### Fig. S20 - Assemble full figure (supp_figures/FigureS20.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S20"))
