### Figure S16 panels ###
#
# Lipid-treatment gene expression response and Cyp2c38 hetKO weights.
#
# Sections in this file:
#   S16A
#   S16B  (historical 53-record version; canonical S16B is Workflow 19)
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS16*.pdf, assembled into
# supp_figures/FigureS16.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S16 - Gene expression response to lipid treatment (S16A) ###
#
# Primary hepatocyte lipid treatments, CSB335 (bulk RNA-seq, Oct 2026): vehicle
# (VO), C16:0, C18:0, C22:0 and C24:1 ceramide, sphingomyelin (SM) and LPS,
# 4 replicates each (consecutive blocks of one well per condition). Same
# limma-voom model as the knockdown panels: ~ 0 + condition + replicate block,
# filterByExpr + TMM + voom, each treatment vs VO, BH FDR. Writes source data
# for Table S21.
# Left: DE genes per treatment (FDR < 0.05). Middle: volcano for C22:0
# ceramide. Right: log2FC of the 30 strongest C22:0 ceramide responders
# (lowest p) in every treatment (dot = FDR < 0.05).
# Only C22:0 ceramide changes gene expression broadly (~1,700 genes); its
# response is consistent across all four replicate blocks. C16:0, C18:0, C24:1
# ceramide, SM and LPS give at most 2 DE genes; LPS induces no acute-phase or
# chemokine genes (Saa3, Lcn2, Cxcl1, Socs3 all FDR > 0.9).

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

library(edgeR)
library(limma)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(dplyr)
library(ggrepel)
library(patchwork)

# limma-voom per dataset: filterByExpr (by condition; listed target genes are
# always kept) + TMM + voom, design ~ 0 + condition + replicate block, each
# condition vs its control, BH FDR. Counts are rounded (length-scaled salmon).
s7_fit_limma <- function(counts, gene_name, condition, block, control, keep_genes = character()) {
  cond <- factor(condition, levels = unique(condition))
  lev <- levels(cond)
  levels(cond) <- make.names(lev)
  y <- DGEList(round(counts), group = cond)
  keep <- filterByExpr(y, group = cond) | gene_name %in% keep_genes
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  design <- model.matrix(~ 0 + cond + block)
  colnames(design) <- sub("^cond", "", colnames(design))
  fit <- lmFit(voom(y, design, adaptive.span = FALSE), design)
  kd <- setdiff(make.names(lev), make.names(control))
  cm <- makeContrasts(contrasts = paste0(kd, " - ", make.names(control)), levels = design)
  fit2 <- eBayes(contrasts.fit(fit, cm))
  tab <- do.call(rbind, lapply(seq_along(kd), function(i) {
    tt <- topTable(fit2, coef = i, number = Inf, sort.by = "none")
    data.frame(contrast = lev[match(kd[i], make.names(lev))], control = control,
               gene_id = rownames(tt), gene_name = gene_name[keep],
               tt[, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val")],
               row.names = NULL, check.names = FALSE)
  }))
  cpm_tmm <- cpm(y)
  list(tab = tab, cpm = cpm_tmm, gene_name = gene_name[keep], condition = lev[as.integer(cond)])
}

# csb33x salmon matrix: two header rows (condition labels, then column names)
s7_read_csb <- function(id) {
  f <- fcgl_path("fcgl_paper/figure_source_data", paste0("salmon.merged.gene_counts_length_scaled_", id, ".tsv"))
  h1 <- strsplit(readLines(f, n = 1), "\t")[[1]]
  x <- read.delim(f, skip = 1, check.names = FALSE, stringsAsFactors = FALSE)
  cond <- trimws(h1[-(1:2)])
  m <- as.matrix(x[, -(1:2)])
  rownames(m) <- x$gene_id
  k <- length(unique(cond))
  stopifnot(ncol(m) == length(cond), ncol(m) %% k == 0,
            all(sapply(split(cond, rep(seq_len(ncol(m) / k), each = k)), identical, unique(cond))))
  list(counts = m, gene_name = x$gene_name, condition = cond,
       block = factor(rep(seq_len(ncol(m) / k), each = k)))  # replicate = consecutive block
}

s7g_raw <- s7_read_csb("csb335")
s7g_meta <- read.csv(fcgl_path("oskar/For_James/20261024_RNASEQ_JC/data/coldata_JC_20261024.csv"))
stopifnot(all(colnames(s7g_raw$counts) %in% s7g_meta$sample))
# Cyp2c38 is force-kept here for the same reason as in cohort_panels_assays.R: the arms were
# chosen from its network, so it must be in the fit even though filterByExpr would drop it.
s7g_fit <- s7_fit_limma(s7g_raw$counts, s7g_raw$gene_name, s7g_raw$condition, s7g_raw$block,
  control = "VO", keep_genes = "Cyp2c38")
write.csv(s7g_fit$tab,
          fcgl_path("fcgl_paper/figure_source_data/TableS21_csb335_ceramide_SM_LPS_treatments_limma_vs_VO.csv"),
          row.names = FALSE)

s7g_lab <- c("C16-Cer" = "C16:0 Cer", "C18-Cer" = "C18:0 Cer", "C22-Cer" = "C22:0 Cer",
             "C24-Cer" = "C24:1 Cer", "SM" = "SM", "LPS" = "LPS")
s7g_tab <- s7g_fit$tab %>% mutate(treatment = factor(s7g_lab[contrast], levels = s7g_lab))

s7g_n <- s7g_tab %>% group_by(treatment) %>%
  summarise(Up = sum(adj.P.Val < 0.05 & logFC > 0), Down = sum(adj.P.Val < 0.05 & logFC < 0),
            up_lfc1 = sum(adj.P.Val < 0.05 & logFC > 1), down_lfc1 = sum(adj.P.Val < 0.05 & logFC < -1),
            min_FDR = min(adj.P.Val), .groups = "drop")
print(as.data.frame(s7g_n), digits = 3)
print(s7g_tab %>% filter(contrast == "LPS", gene_name %in% c("Saa3", "Lcn2", "Cxcl1", "Socs3")) %>%
        select(gene_name, logFC, adj.P.Val))

# replicate consistency of the C22:0 response (top 200 genes, sign-aligned)
s7g_lc <- cpm(DGEList(round(s7g_raw$counts)), log = TRUE)  # untouched counts, library-size CPM
s7g_c22 <- s7g_tab %>% filter(contrast == "C22-Cer") %>% arrange(P.Value)
s7g_top200 <- head(s7g_c22, 200)
s7g_rep <- sapply(levels(s7g_raw$block), function(b) {
  d <- s7g_lc[s7g_top200$gene_id, s7g_raw$condition == "C22-Cer" & s7g_raw$block == b] -
    s7g_lc[s7g_top200$gene_id, s7g_raw$condition == "VO" & s7g_raw$block == b]
  mean(d * sign(s7g_top200$logFC))
})
cat("C22:0 Cer, mean sign-aligned log2 ratio vs VO per replicate block (top 200):", round(s7g_rep, 2), "\n")

s7g_cols <- c("Up" = "#B2182B", "Down" = "#2166AC")
s7g_theme <- fcgl_theme_supp() +
  theme(axis.text = element_text(colour = "black"),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        legend.key.size = unit(0.28, "cm"))

s7g_nl <- tidyr::pivot_longer(s7g_n[, c("treatment", "Up", "Down")], c(Up, Down), names_to = "dir", values_to = "n") %>%
  mutate(dir = factor(dir, levels = c("Up", "Down")))
p_s7g_a <- ggplot(s7g_nl, aes(x = treatment, y = n, fill = dir)) +
  geom_col(width = 0.7, colour = "black", linewidth = 0.2) +
  geom_text(data = s7g_n, aes(x = treatment, y = Up + Down, label = Up + Down), inherit.aes = FALSE,
            vjust = -0.4, size = pt(FCG$annot_small), family = "Arial") +
  scale_fill_manual(values = s7g_cols, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Treatment (vs vehicle)", y = "DE genes (FDR < 0.05)") +
  s7g_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "inside", legend.position.inside = c(0.8, 0.85))

s7g_vol <- s7g_c22 %>% mutate(
  dir = case_when(adj.P.Val < 0.05 & logFC > 0 ~ "Up", adj.P.Val < 0.05 & logFC < 0 ~ "Down", TRUE ~ "NS"))
s7g_vlab <- bind_rows(
  s7g_vol %>% filter(dir == "Up") %>% slice_min(P.Value, n = 6),
  s7g_vol %>% filter(dir == "Down") %>% slice_min(P.Value, n = 6),
  s7g_vol %>% filter(adj.P.Val < 0.05) %>% slice_max(abs(logFC), n = 3)
) %>% distinct(gene_id, .keep_all = TRUE)
p_s7g_b <- ggplot(s7g_vol, aes(x = logFC, y = -log10(P.Value))) +
  geom_point(aes(colour = dir), size = 0.35, shape = 16, alpha = 0.7) +
  geom_text_repel(data = s7g_vlab, aes(label = gene_name), size = pt(FCG$annot_small), family = "Arial",
                  fontface = "italic", segment.size = 0.2, min.segment.length = 0, max.overlaps = Inf, seed = 1) +
  scale_colour_manual(values = c(s7g_cols, "NS" = "grey75"), guide = "none") +
  scale_x_continuous(labels = function(x) sub("-", "−", x)) +
  labs(x = expression(log[2] * "FC, C22:0 ceramide vs vehicle"), y = expression(-log[10] * italic(P))) +
  s7g_theme

s7g_top <- head(s7g_c22$gene_id, 30)
s7g_hm <- s7g_tab %>% filter(gene_id %in% s7g_top) %>%
  mutate(gene_id = factor(gene_id, levels = rev(s7g_top)), lfc = pmax(pmin(logFC, 2), -2))
s7g_glab <- setNames(s7g_c22$gene_name[1:30], s7g_top)
p_s7g_c <- ggplot(s7g_hm, aes(x = treatment, y = gene_id, fill = lfc)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_point(data = filter(s7g_hm, adj.P.Val < 0.05), size = 0.45, shape = 16) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-2, 2),
                       breaks = c(-2, 0, 2), labels = c("−2", "0", "2"), name = expression(log[2] * "FC")) +
  scale_y_discrete(labels = function(x) unname(s7g_glab[x]), expand = c(0, 0)) +
  scale_x_discrete(expand = c(0, 0)) +
  # Caption wrapped: it ran off the panel and was cut at "; c".
  labs(x = NULL, y = NULL, caption = "Top 30 C22:0 Cer genes\n• FDR < 0.05; capped at ±2") +
  s7g_theme +
  theme(axis.text.y = element_text(face = "italic", size = FCG$axis_text), axis.text.x = element_text(angle = 45, hjust = 1),
        axis.line = element_blank(), legend.key.width = unit(0.25, "cm"), legend.key.height = unit(0.4, "cm"),
        plot.caption = element_text(size = FCG$annot_small, hjust = 0))

p_s7g <- p_s7g_a + p_s7g_b + p_s7g_c + plot_layout(widths = c(0.8, 1.2, 0.75))

ggsave(
  fcgl_path("fcgl_paper/supp_figures/.build/panels", "FigS16A_lipid_treatment_transcriptional_response.pdf"),
  p_s7g,
  # Taller: the 30 gene rows of the heatmap overprinted each other at 65.8 mm
  # and the caption was cut off mid-word.
  width = 5.8369, height = 3.4252, units = "in", device = cairo_pdf
)


### Fig. S16 - Cyp2c38 hetKO liver and body weight (S16B) ###
#
# HISTORICAL (superseded 13 December 2026). This section renders the first
# 53-record whole-cohort version and is not the canonical Figure S16B. The
# canonical S16B shows the 32 omics mice of old Figure 3H-K (8/8 females, 7/9
# males): Workflow 19 --cohort=phenotype with the CSB327 key
# (scripts/reports/cohort_panels_phenotype.R; selection rationale in
# results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_organ_weights/README.md).
# Table S30 uses the same selection. The note below that the labels "cannot be
# linked" predates that join and is kept as written.
#
# Liver and body weight of female and male wild-type (+/+) and Cyp2c38
# heterozygous KO (+/-) mice, from the organ-collection database of both
# collection batches (columns 1-5; replaces the exploratory boxplot in
# archive/cyp2c38_ko_phenotyping.R). Panels: body weight, liver weight and
# liver weight as % of body weight. Boxplots with one point per mouse;
# two-sided Wilcoxon rank-sum test, +/+ vs +/- within each sex.
# Note: the database holds every mouse weighed at collection (females 13 +/+,
# 13 +/-; males 14 +/+, 13 +/-), more than the omics subsets (proteomics:
# females 8/8, males 7/9). The database labels (1-68) cannot be linked to the
# omics sample ids, so all weighed mice are shown. Label 19 occurs twice
# (two male +/- rows with different weights and collection times); both rows
# are kept as separate mice.

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(dplyr)
library(tidyr)

message("Figure S16B here is the historical 53-record version; canonical S16B = Workflow 19 --cohort=phenotype (32 omics mice).")
s7h_raw <- read.csv(
  fcgl_path("fcgl_paper/cyp2c38_ko_phenotyping/Organ-collection-database---both-batches.csv"),
  check.names = FALSE, stringsAsFactors = FALSE
)[, 1:5]
names(s7h_raw) <- c("Label", "Sex", "Genotype", "BW_g", "LW_g")
stopifnot(
  nrow(s7h_raw) == 53,
  all(s7h_raw$Sex %in% c("f", "m")),
  all(s7h_raw$Genotype %in% c("ctrl", "ko")),
  !anyNA(s7h_raw$BW_g), !anyNA(s7h_raw$LW_g)
)

s7h <- s7h_raw %>%
  mutate(
    sex = factor(ifelse(Sex == "f", "Female", "Male"), levels = c("Female", "Male")),
    genotype = factor(ifelse(Genotype == "ctrl", "+/+", "+/−"), levels = c("+/+", "+/−")),
    ratio_pct = 100 * LW_g / BW_g
  ) %>%
  pivot_longer(c(BW_g, LW_g, ratio_pct), names_to = "measure", values_to = "value") %>%
  mutate(measure = factor(measure,
    levels = c("BW_g", "LW_g", "ratio_pct"),
    # Shortened: rotated in three stacked sub-panels of ~20 mm each, the full
    # names were clipped to "ody weight (" / "ver weight (" / "/ body weig".
    labels = c("Body (g)", "Liver (g)", "Liver/body (%)")
  ))

s7h_n <- s7h %>%
  filter(measure == "Body weight (g)") %>%
  count(sex, genotype)
print(s7h_n)
# strip labels carry the n per genotype
s7h_strip <- s7h_n %>%
  group_by(sex) %>%
  summarise(lab = paste0(sex[1], "\nn = ", n[genotype == "+/+"], " +/+, ", n[genotype == "+/−"], " +/−"),
            .groups = "drop")
s7h_strip <- setNames(s7h_strip$lab, as.character(s7h_strip$sex))

# Wilcoxon +/+ vs +/- within sex for each measure
s7h_stats <- s7h %>%
  group_by(measure, sex) %>%
  summarise(
    n_wt = sum(genotype == "+/+"),
    n_ko = sum(genotype == "+/−"),
    median_wt = median(value[genotype == "+/+"]),
    median_ko = median(value[genotype == "+/−"]),
    p = wilcox.test(value[genotype == "+/+"], value[genotype == "+/−"])$p.value,
    y_max = max(value),
    .groups = "drop"
  )
print(as.data.frame(s7h_stats))

y_rng <- s7h %>%
  group_by(measure) %>%
  summarise(rng = diff(range(value)), .groups = "drop")
s7h_ann <- s7h_stats %>%
  left_join(y_rng, by = "measure") %>%
  group_by(measure) %>%
  mutate(y_line = max(y_max) + 0.08 * rng, y_text = y_line + 0.03 * rng) %>%
  ungroup() %>%
  mutate(label = paste0("italic(p)~\"= ", formatC(p, format = "f", digits = 2), "\""))

sex_cols_s7h <- c("Female" = "#D54D48", "Male" = "#526FB1")

p_s7h <- ggplot(s7h, aes(x = genotype, y = value)) +
  geom_boxplot(aes(fill = sex), width = 0.6, outlier.shape = NA, colour = "black",
               linewidth = 0.3, alpha = 0.8) +
  geom_point(position = position_jitter(width = 0.1, height = 0, seed = 1),
             size = 0.9, shape = 16) +
  geom_segment(data = s7h_ann, aes(x = 1, xend = 2, y = y_line, yend = y_line),
               inherit.aes = FALSE, linewidth = 0.3) +
  geom_text(data = s7h_ann, aes(x = 1.5, y = y_text, label = label), inherit.aes = FALSE, parse = TRUE,
            vjust = 0, size = pt(FCG$annot_small), family = "Arial") +
  facet_grid(measure ~ sex, scales = "free_y", switch = "y",
             labeller = labeller(sex = s7h_strip)) +
  scale_fill_manual(values = sex_cols_s7h, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  labs(x = expression(italic("Cyp2c38") ~ "genotype"), y = NULL) +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(colour = "black"),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text = element_text(size = FCG$strip_text),
    panel.spacing = unit(0.6, "lines")
  )

ggsave(
  fcgl_path("fcgl_paper/supp_figures/.build/panels", "FigS16B_Cyp2c38_hetKO_liver_body_weight.pdf"),
  p_s7h,
  # Half width: "Liver / body weight (%)" and the genotype counts did not fit
  # in 43.4 mm and were cut to "/ body weig".
  width = 2.7413, height = 3.1496, units = "in", device = cairo_pdf
)


### Fig. S16 - Assemble full figure (supp_figures/FigureS16.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S16"))
