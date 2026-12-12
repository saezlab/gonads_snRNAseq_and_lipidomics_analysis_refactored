### Figure S14 panels ###
#
# Primary hepatocyte markers and prespecified knockdown efficiency.
#
# Sections in this file:
#   S14A
#   S14B
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS14*.pdf, assembled into
# supp_figures/FigureS14.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S14 - Primary hepatocyte marker dot plot (S14A) ###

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
library(tidyr)

setwd("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/primary_heps_rnaseq")

data <- read.csv(
  "20250423transfections/merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv",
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

coldata <- data.frame(
  sample = samples,
  condition = trimws(groups),
  row.names = samples,
  stringsAsFactors = FALSE
)

## ---- Mouse hepatocyte markers ----
hep_markers <- c(
  "Alb",
  "Apoa1",
  "Ttr",
  "Cps1",
  "Ass1",
  "Asl",
  "Arg1",
  "Hnf4a",
  "Pck1",
  "G6pc",
  "Glul",
  "Cyp2e1",
  "Cyp2f2",
  "Cyp7a1",
  "Cyp1a2",
  "Cyp27a1",
  "Hal",
  "Sds",
  "Gls2",
  "Pigr",
  "Lect2",
  "Igf1",
  "Alb"
)

hep_markers <- unique(hep_markers)
hep_markers <- intersect(hep_markers, rownames(counts_mat))

## ---- Build plotting dataframe ----
plot_df <- as.data.frame(
  t(counts_mat[hep_markers, , drop = FALSE])
) %>%
  mutate(
    sample = rownames(.),
    condition = tolower(coldata[rownames(.), "condition"])
  ) %>%
  filter(condition %in% c("neg2", "cyp2d9", "cyp2c38")) %>%
  mutate(
    condition = factor(
      condition,
      levels = c("neg2", "cyp2d9", "cyp2c38")
    )
  ) %>%
  pivot_longer(
    cols = all_of(hep_markers),
    names_to = "gene",
    values_to = "expression"
  ) %>%
  mutate(
    expression = as.numeric(expression)
  )

## ---- Mean expression per gene/condition ----
dot_df <- plot_df %>%
  group_by(gene, condition) %>%
  summarise(
    avg_expr = mean(expression, na.rm = TRUE),
    log_expr = log10(avg_expr + 1),
    .groups = "drop"
  )

## ---- Preserve marker order ----
dot_df <- dot_df %>%
  mutate(
    gene = factor(gene, levels = rev(hep_markers))
  )

## ---- Plot ----
p <- ggplot(dot_df, aes(x = condition, y = gene)) +
  geom_point(
    aes(fill = log_expr),
    shape = 21,
    size = 2,
    color = "black"
  ) +
  scale_fill_gradient(
    low = "white",
    high = "black",
    name = "Log10-normalised\nexpression"
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  fcgl_theme_supp() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_blank(),
    axis.text.x = element_text(
      size = FCG$axis_text,
      angle = 45,
      hjust = 1
    ),
    legend.position = "right",
    legend.key.size = unit(2.6, "mm")
  )

ggsave(
  filename = file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels", "FigS14A_hepatocyte_marker_dotplot.pdf"),
  plot = p + theme(text = element_text(family = "Arial")),
  # Was 148 x 148 mm: three dot columns spread over the full width with large
  # gaps. Half width fits the columns; height follows the 21 marker rows.
  width = 2.7413,
  height = 3.6220,
  units = "in",
  device = cairo_pdf
)


### Fig. S14 - Knockdown efficiency of prespecified siRNAs (S14B) ###
#
# Primary hepatocyte siRNA round CSB336 (bulk RNA-seq, Nov 2026): Neg2 control
# and Pld1, Pld1 + Pld2, Rxra, Cebpb and Pla2g4a siRNAs, 4 replicates each.
# Samples were numbered in 4 consecutive blocks holding one well of every
# condition (CSB336_01-06 = replicate 1, ...), i.e. a randomized complete block
# design; replicate block is included as an additive blocking factor in every
# limma model (a block F-test is significant for only ~30-80 genes per
# dataset, so it costs 3 residual df and changes little). limma-voom:
# filterByExpr + TMM + voom, each knockdown vs Neg2, BH FDR. Writes the full
# per-contrast tables (source data for Table S20, file TableS20b).
# Plot: TMM-normalised CPM of the target gene per sample relative to the mean of
# the four Neg2 samples (fraction of control transcript remaining); bar = mean.
# Pld1 + Pld2 shows both targets. Labels give the limma FDR.

library(edgeR)
library(limma)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(dplyr)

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

# FDR as a plotmath string with a Unicode minus in the exponent
s7_fdr_math <- function(p) {
  e <- floor(log10(p)); m <- p / 10^e
  ifelse(p >= 0.001, sprintf("'%s'", formatC(p, format = "fg", digits = 2)),
         sprintf("%.1f %%*%% 10^{'\u2212%d'}", m, -e))
}

s7b_raw <- s7_read_csb("csb336")
s7b_meta <- read.csv("/omics/odcf/analysis/OE0538_projects/DO-0012/oskar/For_James/20261113_RNASEQ_JC/data/coldata_JC_20261113.csv")
stopifnot(identical(s7b_meta$sample, colnames(s7b_raw$counts)))
print(summary(s7b_meta$read_pairs))

s7b_targets <- c("Pld1", "Pld2", "Rxra", "Cebpb", "Pla2g4a")
s7b_fit <- s7_fit_limma(s7b_raw$counts, s7b_raw$gene_name, s7b_raw$condition, s7b_raw$block,
                        control = "Neg2", keep_genes = c(s7b_targets, "Ptgs2"))
write.csv(s7b_fit$tab,
          "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data/TableS20b_csb336_Pld_Rxra_Cebpb_Pla2g4a_knockdowns_limma_vs_Neg2.csv",
          row.names = FALSE)

s7b_pairs <- data.frame(
  knockdown = c("Pld1", "Pld1 + Pld2", "Pld1 + Pld2", "Rxra", "Cebpb", "Pla2g4a"),
  gene      = c("Pld1", "Pld1",        "Pld2",        "Rxra", "Cebpb", "Pla2g4a")
)
stopifnot(all(s7b_pairs$gene %in% s7b_fit$gene_name), !anyDuplicated(s7b_fit$gene_name[s7b_fit$gene_name %in% s7b_targets]))

s7b_df <- bind_rows(lapply(seq_len(nrow(s7b_pairs)), function(i) {
  kd <- s7b_pairs$knockdown[i]; g <- s7b_pairs$gene[i]
  e <- s7b_fit$cpm[match(g, s7b_fit$gene_name), ]
  ctl <- s7b_fit$condition == "Neg2"
  s <- s7b_fit$condition %in% c("Neg2", kd)
  data.frame(knockdown = kd, gene = g, group = ifelse(ctl[s], "Neg2", "siRNA"),
             frac = e[s] / mean(e[ctl]))
}))
s7b_stats <- s7b_pairs %>%
  left_join(s7b_fit$tab, by = c("knockdown" = "contrast", "gene" = "gene_name")) %>%
  left_join(s7b_df %>% filter(group == "siRNA") %>% group_by(knockdown, gene) %>%
              summarise(frac_mean = mean(frac), .groups = "drop"), by = c("knockdown", "gene")) %>%
  mutate(pct = sprintf("%.0f%%", 100 * frac_mean), label = paste("FDR ==", s7_fdr_math(adj.P.Val)))
print(as.data.frame(s7b_stats[, c("knockdown", "gene", "frac_mean", "logFC", "adj.P.Val")]), digits = 3)
cat(sprintf("S7B: remaining %.1f-%.1f%% of control; max FDR %.2e\n",
            100 * min(s7b_stats$frac_mean), 100 * max(s7b_stats$frac_mean), max(s7b_stats$adj.P.Val)))

s7b_lev <- c("Pld1", "Pld1 + Pld2", "Rxra", "Cebpb", "Pla2g4a")
s7b_df <- s7b_df %>% mutate(
  fill = ifelse(group == "Neg2", "Neg2", knockdown),
  knockdown = factor(knockdown, levels = s7b_lev),
  group = factor(group, levels = c("Neg2", "siRNA")))
s7b_bar <- s7b_df %>% group_by(knockdown, gene, group, fill) %>% summarise(frac = mean(frac), .groups = "drop")
s7b_stats <- s7b_stats %>% mutate(knockdown = factor(knockdown, levels = s7b_lev))

# colours shared by the S7 knockdown panels: control grey, one hue per siRNA
kd_cols_s7 <- c("Neg2" = "grey65", "Pld1" = "#0072B2", "Pld1 + Pld2" = "#56B4E9",
                "Rxra" = "#009E73", "Cebpb" = "#E69F00", "Pla2g4a" = "#CC79A7")
s7b_dodge <- position_dodge(width = 0.8)

p_s7b <- ggplot(s7b_bar, aes(x = gene, y = frac, group = group)) +
  geom_col(aes(fill = fill), position = s7b_dodge, width = 0.75, colour = "black", linewidth = 0.25) +
  geom_point(data = s7b_df, position = position_jitterdodge(jitter.width = 0.25, dodge.width = 0.8, seed = 1),
             size = 0.6, shape = 16) +
  geom_text(data = s7b_stats, aes(x = gene, y = 1.42, label = pct), inherit.aes = FALSE,
            size = pt(FCG$annot_small), family = "Arial", vjust = 0) +
  geom_text(data = s7b_stats, aes(x = gene, y = 1.25, label = label), inherit.aes = FALSE, parse = TRUE,
            size = pt(FCG$annot_small), family = "Arial", vjust = 0) +
  facet_grid(~ knockdown, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = kd_cols_s7, guide = "none") +
  scale_y_continuous(limits = c(0, 1.52), breaks = c(0, 0.5, 1), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Transcript measured", y = "Fraction of Neg2 mean (CPM)",
       subtitle = "siRNA (panel title) vs Neg2 control (grey); % = mean transcript remaining") +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(colour = "black"),
    axis.text.x = element_text(face = "italic"),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    strip.background = element_blank(),
    strip.text = element_text(size = FCG$strip_text, face = "italic"),
    plot.subtitle = element_text(size = FCG$annot_small),
    panel.spacing = unit(0.5, "lines")
  )

ggsave(
  file.path("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels", "FigS14B_knockdown_efficiency_prespecified.pdf"),
  p_s7b,
  width = 5.8369, height = 2.5755, units = "in", device = cairo_pdf
)


### Fig. S14 - Assemble full figure (supp_figures/FigureS14.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S14"))
