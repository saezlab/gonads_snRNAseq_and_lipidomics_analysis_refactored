### Figure S15 panels ###
#
# Knockdown transcriptional checks, all-round efficiency, shared vs specific response.
#
# Sections in this file:
#   S15B
#   S15C
#   S15D
#
# Drawn as dashed placeholders by the assembler (no data yet or not rendered in R): S15A.
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS15*.pdf, assembled into
# supp_figures/FigureS15.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S15 - Transcriptional checks after knockdown (S15B) ###
#
# CSB336 (same limma-voom model as S7B: ~ 0 + condition + replicate block,
# filterByExpr + TMM + voom, vs Neg2, BH FDR). Checks: Pld2 after Pld1
# knockdown (compensation?), Ptgs2 after Pla2g4a knockdown (downstream of
# cPLA2) and Pld1 after Rxra or Cebpb knockdown (upstream regulators).
# Points: TMM CPM per sample relative to the Neg2 mean; bar = mean. Labels give
# limma log2FC and FDR.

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

library(edgeR)
library(limma)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(dplyr)
library(ggtext)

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
  fit <- lmFit(voom(y, design), design)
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
  f <- file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data",
                 paste0("salmon.merged.gene_counts_length_scaled_", id, ".tsv"))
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

s7_fdr_math <- function(p) {
  e <- floor(log10(p)); m <- p / 10^e
  ifelse(p >= 0.001, sprintf("'%s'", formatC(p, format = "fg", digits = 2)),
         sprintf("%.1f %%*%% 10^{'−%d'}", m, -e))
}

s7d_raw <- s7_read_csb("csb336")
s7d_fit <- s7_fit_limma(s7d_raw$counts, s7d_raw$gene_name, s7d_raw$condition, s7d_raw$block,
                        control = "Neg2", keep_genes = c("Pld1", "Pld2", "Rxra", "Cebpb", "Pla2g4a", "Ptgs2"))

s7d_checks <- data.frame(
  gene      = c("Pld2", "Ptgs2",   "Pld1", "Pld1"),
  knockdown = c("Pld1", "Pla2g4a", "Rxra", "Cebpb")
)
s7d_stats <- s7d_checks %>%
  left_join(s7d_fit$tab, by = c("knockdown" = "contrast", "gene" = "gene_name"))
print(as.data.frame(s7d_stats[, c("gene", "knockdown", "logFC", "adj.P.Val")]), digits = 3)
cat(sprintf("S7D: %s after %s siRNA: log2FC %.3f, FDR %.2e, %.1f%% change\n", s7d_stats$gene,
            s7d_stats$knockdown, s7d_stats$logFC, s7d_stats$adj.P.Val, 100 * (2^s7d_stats$logFC - 1)), sep = "")

s7d_df <- bind_rows(lapply(unique(s7d_checks$gene), function(g) {
  e <- s7d_fit$cpm[match(g, s7d_fit$gene_name), ]
  ctl <- s7d_fit$condition == "Neg2"
  s <- s7d_fit$condition %in% c("Neg2", s7d_checks$knockdown[s7d_checks$gene == g])
  data.frame(gene = g, condition = s7d_fit$condition[s], frac = e[s] / mean(e[ctl]))
}))

s7d_gene_lev <- c("Pld2", "Ptgs2", "Pld1")
s7d_xlab <- c("Neg2" = "Neg2", "Pld1" = "*Pld1*", "Pla2g4a" = "*Pla2g4a*", "Rxra" = "*Rxra*", "Cebpb" = "*Cebpb*")
s7d_df <- s7d_df %>% mutate(gene = factor(gene, levels = s7d_gene_lev),
                            condition = factor(condition, levels = names(s7d_xlab)))
s7d_bar <- s7d_df %>% group_by(gene, condition) %>% summarise(frac = mean(frac), .groups = "drop")
s7d_stats <- s7d_stats %>% mutate(
  gene = factor(gene, levels = s7d_gene_lev),
  condition = factor(knockdown, levels = names(s7d_xlab)),
  lab_fc = sub("-", "−", sprintf("%+.2f", logFC)),
  lab_fdr = s7_fdr_math(adj.P.Val))

kd_cols_s7 <- c("Neg2" = "grey65", "Pld1" = "#0072B2", "Pld1 + Pld2" = "#56B4E9",
                "Rxra" = "#009E73", "Cebpb" = "#E69F00", "Pla2g4a" = "#CC79A7")

p_s7d <- ggplot(s7d_bar, aes(x = condition, y = frac)) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.25, colour = "grey40") +
  geom_col(aes(fill = condition), width = 0.7, colour = "black", linewidth = 0.25) +
  geom_point(data = s7d_df, position = position_jitter(width = 0.12, height = 0, seed = 1),
             size = 0.6, shape = 16) +
  geom_text(data = s7d_stats, aes(y = 1.62, label = lab_fc),
            size = pt(FCG$annot_small), family = "Arial", vjust = 0) +
  geom_text(data = s7d_stats, aes(y = 1.48, label = lab_fdr), parse = TRUE,
            size = pt(FCG$annot_small), family = "Arial", vjust = 0) +
  facet_grid(~ gene, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = kd_cols_s7, guide = "none") +
  scale_x_discrete(labels = s7d_xlab) +
  scale_y_continuous(limits = c(0, 1.75), breaks = c(0, 0.5, 1, 1.5), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "siRNA", y = "Transcript, fraction of Neg2 mean (CPM)",
       subtitle = expression("Labels: limma " * log[2] * "FC vs Neg2 (top) and FDR (bottom)")) +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(colour = "black"),
    axis.text.x = element_markdown(family = "Arial", colour = "black", angle = 45, hjust = 1, vjust = 1),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    strip.background = element_blank(),
    strip.text = element_text(size = FCG$strip_text, face = "italic"),
    plot.subtitle = element_text(size = FCG$annot_small),
    panel.spacing = unit(0.6, "lines")
  )

ggsave(
  file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels", "FigS15B_knockdown_transcriptional_checks.pdf"),
  p_s7d,
  # Taller: at 37.9 mm the y-axis title was clipped and the FDR labels collided.
  width = 2.7413, height = 1.8504, units = "in", device = cairo_pdf
)


### Fig. S15 - Knockdown efficiency and lipid outcomes, all siRNA rounds (S15C) ###
#
# Every primary hepatocyte siRNA round with bulk RNA-seq, including negative
# results:
#   2025-03-19 (Neg2, luc, Cyp2b9, Cyp2b13, Cyp2c38, Cyp2d9; n = 2)
#   2025-03-25 (Neg2, Sult3a1, Abcb1a, Cyp2a4, Mtmr11, Mindy3, Esco2, Kitl; n = 2)
#   2025-04-23 (Neg2, Cyp2b9, Cyp2c38, Cyp2d9, Sult3a1, Mtmr11; n = 4)
#   CSB334, 2026-10 (Neg2, Cers6, Elovl3, Elovl6, Scd1, Sgms1; n = 4)
#   CSB336, 2026-11 (Neg2, Pld1, Pld1 + Pld2, Rxra, Cebpb, Pla2g4a; n = 4)
# 2025 rounds: featureCounts integer counts (gene symbols); the 2025-04-23
# matrix is parsed as in figure_3.R (Fig. 3E). CSB rounds: length-scaled salmon
# counts, rounded. Each round: limma-voom, ~ 0 + condition + replicate block
# (replicates are consecutive blocks of one well per condition), filterByExpr
# + TMM + voom (target genes always kept), each siRNA vs Neg2 (luc in the
# 2025-03-19 round is a second control siRNA and is not shown), BH FDR.
# Fraction remaining = TMM CPM per sample / mean Neg2 CPM (bar = mean).
# Efficient: FDR < 0.05 and mean fraction remaining <= 0.5; otherwise
# inefficient (negative result). Targets with mean Neg2 CPM < 0.1 are not
# expressed in primary hepatocytes and cannot be assessed; targets with
# 0.1 <= Neg2 CPM < 1 are flagged (open circle) as barely expressed.
# Excluded samples: none. No exclusion is recorded in the round metadata
# (metadata.csv), code.R files or CSB sample sheets, and every sequenced
# library is analysed; the column "n" gives the replicates per arm.
# Lipid outcome: only the 2025-04-23 round has a lipid readout analysed
# (lipidomics of the same 24 wells; workflow 07). Shown is the on-target
# decoupleR ULM score of the knockdown lipid t-statistics against the global
# hepatocyte gene-lipid network (Table S9; negative = lipid changes in the
# direction predicted by the network for loss of the gene). Sult3a1 and Mtmr11
# are not sources in the global network (zonation network only). Lipidomics of
# the 2025-03 rounds exist but were not used in the validation (the 2025-03-19
# lipidomics has no Neg2 arm); CSB334/CSB336 have no lipidomics.
# Writes source data for Table S20 (file TableS20a: CSB334 per-contrast limma tables) and the
# per-target efficiency summary (Table S19).

library(edgeR)
library(limma)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(dplyr)
library(ggtext)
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
  fit <- lmFit(voom(y, design), design)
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
  f <- file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data",
                 paste0("salmon.merged.gene_counts_length_scaled_", id, ".tsv"))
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

s7e_dir25 <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/primary_heps_rnaseq"

# 2025-03 rounds: symbol count matrix + metadata in sample order; two blocks
s7e_read_2025_03 <- function(d) {
  x <- read.csv(file.path(s7e_dir25, paste0(d, "transfections"),
                          paste0("merged_counts_matrix_", d, "transfections_with_gene_symbols.csv")),
                check.names = FALSE, stringsAsFactors = FALSE)
  md <- read.csv(file.path(s7e_dir25, paste0(d, "transfections"), "metadata.csv"),
                 fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
  stopifnot(identical(colnames(x)[-1], md$sample), !anyDuplicated(x[[1]]))
  m <- as.matrix(x[, -1]); rownames(m) <- x[[1]]
  k <- length(unique(md$target))
  stopifnot(identical(md$target[1:k], md$target[k + 1:k]))
  list(counts = m, gene_name = x[[1]], condition = md$target,
       block = factor(rep(1:2, each = k)))
}
# 2025-04-23 round: parsed as in figure_3.R (3E); block from csb275_1..24
s7e_read_2025_04 <- function() {
  data <- read.csv(file.path(s7e_dir25, "20250423transfections/merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv"),
                   check.names = FALSE, stringsAsFactors = FALSE, header = FALSE)
  groups <- trimws(as.character(unlist(data[1, -1])))
  samples <- as.character(unlist(data[2, -1]))
  m <- as.matrix(data[-c(1, 2), -1]); mode(m) <- "numeric"
  rownames(m) <- as.character(unlist(data[-c(1, 2), 1])); colnames(m) <- samples
  md <- read.csv(file.path(s7e_dir25, "20250423transfections/metadata.csv"),
                 fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
  md <- md[match(samples, md$sample), ]
  stopifnot(identical(md$group, groups), all(m == round(m)))
  well <- as.integer(sub("csb275_", "", md$sample_name))
  o <- order(well)  # sample order 1..24 = 4 blocks of the 6 conditions
  list(counts = m[, o], gene_name = rownames(m), condition = groups[o],
       block = factor((well[o] - 1) %/% 6 + 1))
}

s7e_rounds <- list(
  "2025-03-19" = c(s7e_read_2025_03("20250319"), control = "neg2"),
  "2025-03-25" = c(s7e_read_2025_03("20250325"), control = "neg2"),
  "2025-04-23" = c(s7e_read_2025_04(), control = "neg2"),
  "CSB334 (2026-10)" = c(s7_read_csb("csb334"), control = "Neg2"),
  "CSB336 (2026-11)" = c(s7_read_csb("csb336"), control = "Neg2")
)
s7e_meta334 <- read.csv("/omics/odcf/analysis/OE0538_projects/DO-0012/oskar/For_James/20261024_RNASEQ_JC/data/coldata_JC_20261024.csv")
stopifnot(all(colnames(s7e_rounds[["CSB334 (2026-10)"]]$counts) %in% s7e_meta334$sample))

# target gene(s) per siRNA (symbol matching is case-insensitive for 2025 labels)
s7e_targets <- function(cond, gene_name) {
  if (cond == "Pld1 + Pld2") return(c("Pld1", "Pld2"))
  g <- gene_name[tolower(gene_name) == tolower(cond)]
  stopifnot(length(g) == 1)
  g
}

s7e_eff <- list(); s7e_pts <- list()
for (rnd in names(s7e_rounds)) {
  r <- s7e_rounds[[rnd]]
  kds <- setdiff(unique(r$condition), c(r$control, "luc"))
  tg <- unlist(lapply(kds, s7e_targets, gene_name = r$gene_name))
  fit <- s7_fit_limma(r$counts, r$gene_name, r$condition, r$block, control = r$control, keep_genes = tg)
  if (rnd == "CSB334 (2026-10)") {
    write.csv(fit$tab,
              "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data/TableS20a_csb334_Cers6_Elovl3_Elovl6_Scd1_Sgms1_knockdowns_limma_vs_Neg2.csv",
              row.names = FALSE)
  }
  ctl <- fit$condition == r$control
  for (kd in kds) for (g in s7e_targets(kd, r$gene_name)) {
    e <- fit$cpm[match(g, fit$gene_name), ]
    s <- fit$condition == kd
    tt <- fit$tab[fit$tab$contrast == kd & fit$tab$gene_name == g, ]
    stopifnot(nrow(tt) == 1)
    s7e_pts[[length(s7e_pts) + 1]] <- data.frame(round = rnd, sirna = kd, gene = g, frac = e[s] / mean(e[ctl]))
    s7e_eff[[length(s7e_eff) + 1]] <- data.frame(
      round = rnd, sirna = kd, gene = g, n_control = sum(ctl), n_sirna = sum(s),
      control_cpm = mean(e[ctl]), sirna_cpm = mean(e[s]), frac_remaining = mean(e[s]) / mean(e[ctl]),
      logFC = tt$logFC, AveExpr = tt$AveExpr, P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val)
  }
}
s7e_eff <- bind_rows(s7e_eff); s7e_pts <- bind_rows(s7e_pts)

# lipid outcome: on-target ULM score, 2025-04-23 round (Table S9)
s7e_ulm <- read.csv("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS9_global_knockdown_ULM.csv") %>%
  filter(tolower(source) == condition) %>%
  transmute(round = "2025-04-23", gene = source, ulm_score = score, ulm_p = p_value)
print(s7e_ulm)

s7e_eff <- s7e_eff %>%
  left_join(s7e_ulm, by = c("round", "gene")) %>%
  mutate(
    status = case_when(
      control_cpm < 0.1 ~ "Not expressed (Neg2 CPM < 0.1)",
      adj.P.Val < 0.05 & frac_remaining <= 0.5 ~ "Efficient",
      TRUE ~ "Inefficient (negative)"),
    low_expression = control_cpm < 1,
    excluded_samples = "none",
    lipid_outcome = case_when(
      !is.na(ulm_score) ~ sub("-", "\u2212", sprintf("%.2f (p = %s)", ulm_score, sub("e-0?", "e\u2212", formatC(ulm_p, format = "g", digits = 2)))),
      # Single line: the embedded newline made each value two rows tall, so it
      # overprinted the neighbouring rows of the table.
      round == "2025-04-23" ~ "not in network",
      round %in% c("2025-03-19", "2025-03-25") ~ "not validated",
      TRUE ~ "no lipidomics"))
write.csv(s7e_eff,
          "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data/TableS19_knockdown_efficiency_all_rounds.csv",
          row.names = FALSE)
print(as.data.frame(s7e_eff[, c("round", "sirna", "gene", "control_cpm", "frac_remaining", "logFC", "adj.P.Val", "status", "lipid_outcome")]), digits = 3)
print(table(s7e_eff$round, s7e_eff$status))

# ---- plot: bars of fraction remaining + table columns ----
s7e_round_lev <- names(s7e_rounds)
s7e_eff <- s7e_eff %>% mutate(
  row_id = paste(round, sirna, gene),
  label = ifelse(sirna == "Pld1 + Pld2", paste0("*", gene, "* (*Pld1* + *Pld2* siRNA)"), paste0("*", gene, "*")),
  round = factor(round, levels = s7e_round_lev))
s7e_eff$row_id <- factor(s7e_eff$row_id, levels = rev(s7e_eff$row_id))
s7e_lab <- setNames(s7e_eff$label, as.character(s7e_eff$row_id))
s7e_pts <- s7e_pts %>% mutate(row_id = factor(paste(round, sirna, gene), levels = levels(s7e_eff$row_id)),
                              round = factor(round, levels = s7e_round_lev)) %>%
  filter(is.finite(frac))
s7e_bar <- s7e_eff %>% filter(is.finite(frac_remaining), !grepl("^Not expressed", status))

s7e_cols <- c("Efficient" = "#0072B2", "Inefficient (negative)" = "#D55E00",
              "Not expressed (Neg2 CPM < 0.1)" = "grey65")

s7e_theme <- fcgl_theme_supp() +
  theme(axis.text = element_text(colour = "black"),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        strip.background = element_blank(),
        strip.placement = "outside",
        panel.spacing.y = unit(0.35, "lines"))

p_s7e_bar <- ggplot(s7e_eff, aes(y = row_id)) +
  geom_blank(aes(x = 0)) +  # trains the y scale on all rows in level order
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.25, colour = "grey40") +
  geom_vline(xintercept = 0.5, linetype = "dotted", linewidth = 0.25, colour = "grey40") +
  geom_col(data = s7e_bar, aes(x = frac_remaining, fill = status), width = 0.7, colour = "black", linewidth = 0.2) +
  geom_point(data = s7e_pts, aes(x = frac), size = 0.5, shape = 16) +
  geom_point(data = filter(s7e_eff, grepl("^Not expressed", status)), aes(x = 0.06, colour = status),
             shape = 4, size = 1.2, stroke = 0.5) +
  geom_point(data = filter(s7e_eff, low_expression, !grepl("^Not expressed", status)),
             aes(x = -0.12), shape = 1, size = 1.2, stroke = 0.4) +
  facet_grid(round ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_y_discrete(labels = function(x) unname(s7e_lab[x])) +
  scale_x_continuous(limits = c(-0.18, max(s7e_pts$frac) * 1.05), breaks = c(0, 0.5, 1, 1.5, 2),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = s7e_cols, name = NULL, drop = FALSE) +
  scale_colour_manual(values = s7e_cols, guide = "none") +
  labs(x = "Target transcript remaining\n(fraction of Neg2 mean CPM)", y = NULL,
       caption = "\u25CB Neg2 CPM < 1 (barely expressed); \u00D7 not expressed, not assessable") +
  s7e_theme +
  theme(axis.text.y = element_markdown(family = "Arial", colour = "black"),
        strip.text.y.left = element_text(angle = 0, hjust = 1, size = FCG$strip_text, face = "bold"),
        legend.position = "bottom", legend.key.size = unit(0.3, "cm"),
        plot.caption = element_text(size = FCG$annot_small, hjust = 0))

s7e_tab <- s7e_eff %>% transmute(
  round, row_id,
  `Neg2 CPM` = formatC(control_cpm, format = "fg", digits = 2),
  `log2FC` = sub("-", "\u2212", sprintf("%.2f", logFC)),
  FDR = sub("e-0?", "e\u2212", formatC(adj.P.Val, format = "g", digits = 2)),
  n = paste0(n_control, " vs ", n_sirna),
  `Excluded` = excluded_samples,
  `Lipid outcome` = lipid_outcome) %>%
  tidyr::pivot_longer(-c(round, row_id), names_to = "col", values_to = "txt") %>%
  mutate(col = factor(col, levels = c("Neg2 CPM", "log2FC", "FDR", "n", "Excluded", "Lipid outcome")))

p_s7e_tab <- ggplot(s7e_tab, aes(x = col, y = row_id, label = txt)) +
  geom_text(size = pt(FCG$annot_small), family = "Arial", hjust = 0, nudge_x = -0.4) +
  facet_grid(round ~ ., scales = "free_y", space = "free_y") +
  scale_x_discrete(position = "top", expand = expansion(add = c(0.45, 1.9)),
                   # Shortened: the full headers overprinted each other.
                   labels = c("CPM", "log<sub>2</sub>FC", "FDR", "n", "Excl.", "Lipid outcome")) +
  labs(x = NULL, y = NULL) +
  s7e_theme +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.y = element_blank(),
        axis.text.x.top = element_markdown(family = "Arial", colour = "black", hjust = 0),
        strip.text = element_blank())

# Table needs more of the width than the bars: six columns at 89 mm collided.
p_s7e <- p_s7e_bar + p_s7e_tab + plot_layout(widths = c(1, 2.1))

ggsave(
  file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels", "FigS15C_knockdown_efficiency_all_rounds.pdf"),
  p_s7e,
  width = 5.8369, height = 3.7315, units = "in", device = cairo_pdf
)


### Fig. S15 - Shared versus target-specific knockdown responses (S15D) ###
#
# Genes responding in all five knockdowns of a round compared with
# target-specific changes. Two five-knockdown rounds are shown:
#   2025-04-23 (Cyp2b9, Cyp2c38, Cyp2d9, Sult3a1, Mtmr11 vs Neg2; n = 4)
#   CSB336     (Pld1, Pld1 + Pld2, Rxra, Cebpb, Pla2g4a vs Neg2; n = 4)
# Same limma-voom model as S7B/S7E (~ 0 + condition + replicate block,
# filterByExpr + TMM + voom, BH FDR). Shared = FDR < 0.05 with the same sign
# in all five knockdowns; specific = FDR < 0.05 in that knockdown only.
# Left: DE genes per knockdown split into shared / specific / other.
# Middle: log2FC of xenobiotic-response and interferon-stimulated genes
# (fixed list, all shown; dot = FDR < 0.05). Cyp2a4 and Cyp2a5 rise in all
# five 2025-04-23 knockdowns but not in CSB336 (down after Rxra and Cebpb).
# Right: Cyp2c family after Cyp2c38 siRNA (2025-04-23), i.e. target and
# paralog changes (bars, labels = FDR).

library(edgeR)
library(limma)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(dplyr)
library(tidyr)
library(ggtext)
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
  fit <- lmFit(voom(y, design), design)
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
  f <- file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data",
                 paste0("salmon.merged.gene_counts_length_scaled_", id, ".tsv"))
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

s7f_dir25 <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/primary_heps_rnaseq/20250423transfections"
# 2025-04-23 round, parsed as in figure_3.R (3E); replicate block from csb275_1..24
s7f_data <- read.csv(file.path(s7f_dir25, "merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv"),
                     check.names = FALSE, stringsAsFactors = FALSE, header = FALSE)
s7f_groups <- trimws(as.character(unlist(s7f_data[1, -1])))
s7f_samples <- as.character(unlist(s7f_data[2, -1]))
s7f_m <- as.matrix(s7f_data[-c(1, 2), -1]); mode(s7f_m) <- "numeric"
rownames(s7f_m) <- as.character(unlist(s7f_data[-c(1, 2), 1])); colnames(s7f_m) <- s7f_samples
s7f_md <- read.csv(file.path(s7f_dir25, "metadata.csv"), fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
s7f_md <- s7f_md[match(s7f_samples, s7f_md$sample), ]
stopifnot(identical(s7f_md$group, s7f_groups))
s7f_well <- as.integer(sub("csb275_", "", s7f_md$sample_name))
s7f_lab25 <- c(cyp2b9 = "Cyp2b9", cyp2c38 = "Cyp2c38", cyp2d9 = "Cyp2d9", sult3a1 = "Sult3a1", mtmr11 = "Mtmr11")
s7f_fit25 <- s7_fit_limma(s7f_m, rownames(s7f_m), s7f_groups, factor((s7f_well - 1) %/% 6 + 1),
                          control = "neg2", keep_genes = c(unname(s7f_lab25), "Cyp2c29", "Cyp2c37"))
s7f_fit25$tab$contrast <- s7f_lab25[s7f_fit25$tab$contrast]

s7f_raw <- s7_read_csb("csb336")
s7f_fit36 <- s7_fit_limma(s7f_raw$counts, s7f_raw$gene_name, s7f_raw$condition, s7f_raw$block,
                          control = "Neg2", keep_genes = c("Pld1", "Pld2", "Rxra", "Cebpb", "Pla2g4a"))

s7f_rounds <- c("2025-04-23", "CSB336")
s7f_tab <- bind_rows(
  mutate(s7f_fit25$tab, round = "2025-04-23"),
  mutate(s7f_fit36$tab, round = "CSB336")
) %>% mutate(sig = adj.P.Val < 0.05, dir = sign(logFC))

# shared / specific classification within each round (by gene_id)
s7f_class <- s7f_tab %>%
  group_by(round, gene_id) %>%
  mutate(shared = all(sig) & n() == 5 & length(unique(dir)) == 1,
         n_sig = sum(sig)) %>%
  ungroup() %>%
  mutate(category = case_when(!sig ~ NA_character_,
                              shared ~ "Shared by all five",
                              n_sig == 1 ~ "Specific to this knockdown",
                              TRUE ~ "Other (2–4 knockdowns)"))
s7f_counts <- s7f_class %>% filter(sig) %>% count(round, contrast, category)
print(as.data.frame(s7f_counts))
s7f_shared_n <- s7f_class %>% filter(shared) %>% distinct(round, gene_id, dir) %>% count(round, dir)
print(s7f_shared_n)

# Results checks
s7f_chk <- s7f_tab %>% filter(gene_name %in% c("Cyp2a4", "Cyp2a5")) %>%
  select(round, contrast, gene_name, logFC, adj.P.Val)
print(as.data.frame(s7f_chk), digits = 3)
s7f_2c <- s7f_tab %>% filter(round == "2025-04-23", contrast == "Cyp2c38", grepl("^Cyp2c[0-9]", gene_name)) %>%
  select(gene_name, logFC, AveExpr, adj.P.Val) %>% arrange(logFC)
print(as.data.frame(s7f_2c), digits = 3)

# ---- (left) DE counts ----
s7f_kd_lev <- c("Cyp2b9", "Cyp2c38", "Cyp2d9", "Sult3a1", "Mtmr11", "Pld1", "Pld1 + Pld2", "Rxra", "Cebpb", "Pla2g4a")
s7f_md_lab <- function(x) ifelse(x == "Pld1 + Pld2", "*Pld1* + *Pld2*", paste0("*", x, "*"))
s7f_cat_cols <- c("Shared by all five" = "#7F3C8D", "Other (2–4 knockdowns)" = "grey75",
                  "Specific to this knockdown" = "#11A579")
s7f_counts <- s7f_counts %>% mutate(
  contrast = factor(contrast, levels = s7f_kd_lev),
  category = factor(category, levels = rev(names(s7f_cat_cols))))

p_s7f_a <- ggplot(s7f_counts, aes(x = contrast, y = n / 1000, fill = category)) +
  geom_col(width = 0.75, colour = "black", linewidth = 0.2) +
  facet_grid(~ round, scales = "free_x", space = "free_x") +
  scale_x_discrete(labels = s7f_md_lab) +
  scale_fill_manual(values = s7f_cat_cols, breaks = names(s7f_cat_cols), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
  labs(x = "siRNA (vs Neg2)", y = "DE genes (FDR < 0.05, thousands)") +
  fcgl_theme_supp() +
  theme(axis.text = element_text(colour = "black"),
        axis.text.x = element_markdown(family = "Arial", colour = "black", angle = 45, hjust = 1, vjust = 1),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        strip.background = element_blank(),
        legend.position = "bottom", legend.direction = "vertical",
        legend.key.size = unit(0.28, "cm"))

# ---- (middle) xenobiotic / interferon genes ----
s7f_genes <- c("Cyp2a4", "Cyp2a5", "Cyp2a22", "Cyp2b10", "Cyp1a1", "Cyp1a2", "Cyp3a11", "Nqo1", "Gsta1",
               "Ifit1", "Ifit3", "Isg15", "Irf7", "Oasl1", "Rsad2")
s7f_hm <- s7f_tab %>% filter(gene_name %in% s7f_genes) %>%
  mutate(gene_name = factor(gene_name, levels = rev(s7f_genes)),
         contrast = factor(contrast, levels = s7f_kd_lev),
         lfc = pmax(pmin(logFC, 3), -3))
stopifnot(all(table(s7f_hm$gene_name) == 10))
p_s7f_b <- ggplot(s7f_hm, aes(x = contrast, y = gene_name, fill = lfc)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_point(data = filter(s7f_hm, sig), size = 0.5, shape = 16, colour = "black") +
  facet_grid(~ round, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-3, 3),
                       breaks = c(-3, 0, 3), labels = c("−3", "0", "3"),
                       name = "log<sub>2</sub>FC") +
  scale_x_discrete(labels = s7f_md_lab, expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "siRNA (vs Neg2)", y = NULL, caption = "• FDR < 0.05; colour capped at ±3") +
  fcgl_theme_supp() +
  theme(axis.text = element_text(colour = "black"),
        axis.text.y = element_text(face = "italic"),
        axis.text.x = element_markdown(family = "Arial", colour = "black", angle = 45, hjust = 1, vjust = 1),
        axis.line = element_blank(), axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        strip.background = element_blank(),
        legend.title = element_markdown(family = "Arial"),
        legend.key.width = unit(0.25, "cm"), legend.key.height = unit(0.4, "cm"),
        plot.caption = element_text(size = FCG$annot_small, hjust = 0))

# ---- (right) Cyp2c family after Cyp2c38 siRNA ----
s7f_2c <- s7f_2c %>% mutate(
  gene_name = factor(gene_name, levels = rev(gene_name)),
  fdr = ifelse(adj.P.Val < 0.001, sub("e-0?", "e−", formatC(adj.P.Val, format = "e", digits = 1)),
               formatC(adj.P.Val, format = "fg", digits = 2)),
  target = ifelse(gene_name == "Cyp2c38", "Target", "Paralog"))
p_s7f_c <- ggplot(s7f_2c, aes(y = gene_name, x = logFC)) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_col(aes(fill = target), width = 0.7, colour = "black", linewidth = 0.2) +
  geom_text(aes(x = ifelse(logFC < 0, 0.15, -0.15), label = fdr, hjust = ifelse(logFC < 0, 0, 1)),
            size = pt(FCG$annot_small), family = "Arial") +
  scale_fill_manual(values = c("Target" = "#D54D48", "Paralog" = "grey65"), name = NULL) +
  scale_x_continuous(limits = c(-3.2, 2.4), breaks = -3:2,
                     labels = function(x) sub("-", "−", x)) +
  # Subtitle shortened: it was cut to "Cyp2c38 siRNA (2025-0" at this width.
  labs(x = "log<sub>2</sub>FC vs Neg2", y = NULL, subtitle = "*Cyp2c38* siRNA<br>labels = FDR") +
  fcgl_theme_supp() +
  theme(axis.text = element_text(colour = "black"),
        axis.text.y = element_text(face = "italic"),
        axis.title.x = element_markdown(family = "Arial"),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        plot.subtitle = element_markdown(family = "Arial", size = FCG$annot_small),
        legend.position = "bottom", legend.key.size = unit(0.28, "cm"))

# Right panel widened from 0.55: at ~31 mm the gene names and FDR labels collided.
p_s7f <- p_s7f_a + p_s7f_b + p_s7f_c + plot_layout(widths = c(1, 1, 0.85))

ggsave(
  file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels", "FigS15D_shared_vs_specific_knockdown_response.pdf"),
  p_s7f,
  # Taller: the heatmap gene rows overprinted each other at 67.8 mm.
  width = 5.8369, height = 3.2283, units = "in", device = cairo_pdf
)


### Fig. S15 - Assemble full figure (supp_figures/FigureS15.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S15"))
