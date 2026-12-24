### Figure S8 panels ###
#
# The gonad-dependent hepatocyte programme at postnatal day 14 (csb303 cohort),
# and hormone replacement after gonadectomy (csb177 cohort, S8C-D).
#
# Sections in this file:
#   S8 data 1  gonad-dependent genes at P14: adult FCG + GDX fits, the
#              gonad-dependent set, P14 sex bias, direction agreement
#   S8 data 2  sex-chromosome positive control, P14 effect size and power
#   S8A        adult gonadal sex bias vs P14 sex bias, with the sex-chromosome
#              positive control overlaid
#   S8B        fraction of powered genes whose P14 interval excludes the adult
#              effect
#   Table      per-gene basis of both panels (manuscript Table S9)
#   S8 data 3  hormone replacement in gonadectomised mice, hepatocyte genes
#              (38-mouse csb177 cohort, preprocessing_02 Part 1; Table S10a)
#   S8 data 4  hormone replacement, liver lipids (Table S10b)
#   S8C-D      restoration of the sham sex axis by testosterone / estradiol
#              (added 2026-12-01; was tmp_gdx_hormone_arms.R)
#
# Supports the response to Reviewer 1 minor point 1 (could the weak female
# gonadectomy effect be a DEVELOPMENTAL effect of the female gonad?) and the
# activational claim made for the chain-length enzymes (R1.5 / Figure S10B).
#
# The two data sections write the tables the panels read, into
# p14_sci/gonad_dependent_at_p14/; they rest on preprocessing_05_p14_snrnaseq.R.
# They were analysis_p14_gonad_dependent_genes.R and
# analysis_p14_positive_control.R until 2026-11-30. The gonad-dependent set is
# the paper's own definition, and data section 1 reproduces the published
# 83.4% / 93.7% reversal rates as a control before using it. Data section 2
# reads gene_sets.csv written by data section 1, so run them in order.
#
# One script per published supplementary figure. Each section loads its own
# libraries and data. Outputs: supp_figures/.build/panels/FigS8*.pdf, assembled
# into supp_figures/FigureS8.pdf by the call at the end.


### Fig. S8 - Data 1: gonad-dependent genes at P14 ###
#
# Question. In the adult liver, a large set of hepatocyte genes is sex-biased
# and that bias depends on the gonads: 83.4% of FCG sex-biased genes reverse
# after male gonadectomy. P14 is pre-pubertal, so if the bias is activational
# (driven by circulating adult hormones) it should be largely absent at P14; if
# it is organisational (set earlier and maintained), it should already be there.
#
# Design. Three cohorts, ONE pipeline. The FCG and GDX arms reuse the exact
# construction of figure_s7.R panel S7F (raw-count AggregateExpression
# pseudobulks, hepatocytes, edgeR filterByExpr(group) + TMM, voom), and the P14
# arm is run the same way, so the three sets of t-statistics are comparable by
# construction rather than by assumption.
#   FCG  43 mice, ~ gonadal_type, coef Testes      -> positive t = male-biased
#   GDX  22 vehicle mice, ~ 0 + group, m_g_v-m_s_v -> gonadectomy effect
#   P14   6 mice, ~ sex, coef male                 -> positive t = male-biased
# Both "male-biased positive", so the FCG and P14 t can be compared directly.
#
# Control. Before using the adult arms, this section reproduces the published
# reversal rates (83.4% of 3,932; 93.7% of the top |t| quartile) and stops if
# they do not come back. Without that, a quiet change in either pseudobulk file
# would silently redefine the gene set this whole analysis rests on.
#
# Readout. Deliberately the same idiom as the human conservation analysis in
# the paper (Figure 2I-K): direction agreement over a gene SET with a binomial
# test, plus Spearman rho, rather than per-gene significance. With 3 mice per
# sex, per-gene power at P14 is poor and a count of "significant" genes would be
# a statement about power. Direction agreement over thousands of genes is not.
#
# Writes, in p14_sci/gonad_dependent_at_p14/:
#   p14_sex_bias.csv            P14 male-vs-female limma table (hepatocytes)
#   gene_sets.csv               per gene: adult FCG t/FDR, GDX t, set membership, P14 t/FDR
#   agreement_summary.csv       direction agreement + rho per gene set
#   marker_genes.csv            the genes named in the manuscript, adult vs P14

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

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(limma); library(edgeR); library(dplyr)
})
set.seed(123)

p14_root <- "fcgl_paper/p14_sci"  # old-path key; files resolved by fcgl_path()
out_dir <- file.path(FCGL_REPO, "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/p14/gonad_dependent_at_p14")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# identical to voom_s3f() of figure_s7.R
voom_fit <- function(counts, group, design) {
  y <- DGEList(counts)
  keep <- filterByExpr(y, group = group)
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  lmFit(voom(y, design, adaptive.span = FALSE), design)
}

hep_counts <- function(path, cell = "Hepatocytes") {
  pb <- readRDS(path)
  md <- pb@meta.data[pb@meta.data$cell_type == cell, , drop = FALSE]
  cnt <- as.matrix(SeuratObject::LayerData(pb, assay = "RNA", layer = "counts"))[, rownames(md), drop = FALSE]
  list(counts = cnt, meta = md)
}


## ---- adult: FCG gonadal sex bias ------------------------------------------

fcg <- hep_counts(fcgl_path("fcgl_paper/fcg_sci", "fcg_pseudobulks.rds"))
stopifnot(ncol(fcg$counts) == 43)
gon <- factor(fcg$meta$gonadal_type, levels = c("Ovaries", "Testes"))
des <- model.matrix(~ gon)
fcg_tt <- topTable(eBayes(voom_fit(fcg$counts, gon, des)), coef = "gonTestes", number = Inf)
cat(sprintf("FCG: %d genes tested, %d at FDR < 0.05\n",
            nrow(fcg_tt), sum(fcg_tt$adj.P.Val < 0.05)))
rm(fcg)


## ---- adult: male gonadectomy ----------------------------------------------

gdx <- hep_counts(fcgl_path("fcgl_paper/gdx_sci", "gdx_pseudobulks.rds"))
grp <- factor(gsub("-", "_", gdx$meta$group))
gdes <- model.matrix(~ 0 + grp); colnames(gdes) <- levels(grp)
gdx_tt <- topTable(eBayes(contrasts.fit(voom_fit(gdx$counts, grp, gdes),
                                        makeContrasts(m_g_v - m_s_v, levels = gdes))),
                   coef = 1, number = Inf)
cat(sprintf("GDX: %d genes tested\n", nrow(gdx_tt)))
rm(gdx)


## ---- gonad-dependent set, and the control ---------------------------------
#
# Paper definition (figure_s7.R, S7F): FCG sex-biased (FDR < 0.05) genes whose
# male-gonadectomy t has the opposite sign to the sex-bias t.

adult <- data.frame(gene = rownames(fcg_tt), fcg_t = fcg_tt$t, fcg_fdr = fcg_tt$adj.P.Val,
                    stringsAsFactors = FALSE)
adult$gdx_t <- gdx_tt$t[match(adult$gene, rownames(gdx_tt))]
sb <- adult[adult$fcg_fdr < 0.05 & !is.na(adult$gdx_t), ]
sb$reversed <- sign(sb$gdx_t) != sign(sb$fcg_t)
top_q <- abs(sb$fcg_t) >= quantile(abs(sb$fcg_t), 0.75)

pct_all <- 100 * mean(sb$reversed)
pct_top <- 100 * mean(sb$reversed[top_q])
cat(sprintf("reversal: %.1f%% (%d / %d); top |t| quartile %.1f%% (%d / %d)\n",
            pct_all, sum(sb$reversed), nrow(sb),
            pct_top, sum(sb$reversed[top_q]), sum(top_q)))

# Published: 83.4% (3,279 / 3,932) and 93.7% (921 / 983).
stopifnot(nrow(sb) == 3932L, sum(sb$reversed) == 3279L,
          sum(top_q) == 983L, sum(sb$reversed[top_q]) == 921L)
cat("control passed: the published reversal rates reproduce exactly\n\n")

gonad_dependent <- sb$gene[sb$reversed]


## ---- P14 sex bias ----------------------------------------------------------

p14 <- hep_counts(fcgl_path(p14_root, "p14_pseudobulks.rds"))
sex <- factor(p14$meta$sex, levels = c("female", "male"))
print(table(sex))
stopifnot(ncol(p14$counts) == 6L, all(table(sex) == 3L))
p14_des <- model.matrix(~ sex)
p14_tt <- topTable(eBayes(voom_fit(p14$counts, sex, p14_des)), coef = "sexmale", number = Inf)
cat(sprintf("P14: %d genes tested, %d at FDR < 0.05\n",
            nrow(p14_tt), sum(p14_tt$adj.P.Val < 0.05)))
write.csv(data.frame(gene = rownames(p14_tt), p14_tt, row.names = NULL),
          file.path(out_dir, "p14_sex_bias.csv"), row.names = FALSE)
rm(p14)


## ---- comparison ------------------------------------------------------------

cmp <- adult
cmp$p14_t <- p14_tt$t[match(cmp$gene, rownames(p14_tt))]
cmp$p14_fdr <- p14_tt$adj.P.Val[match(cmp$gene, rownames(p14_tt))]
cmp$p14_logFC <- p14_tt$logFC[match(cmp$gene, rownames(p14_tt))]
cmp <- cmp[!is.na(cmp$p14_t), ]      # tested in both cohorts
cmp$sex_biased <- cmp$fcg_fdr < 0.05
cmp$gonad_dependent <- cmp$gene %in% gonad_dependent
cmp$top_quartile <- cmp$gonad_dependent &
  abs(cmp$fcg_t) >= quantile(abs(sb$fcg_t), 0.75)
cmp$agrees <- sign(cmp$p14_t) == sign(cmp$fcg_t)
write.csv(cmp, file.path(out_dir, "gene_sets.csv"), row.names = FALSE)
cat(sprintf("\ngenes tested in both adult and P14: %d\n", nrow(cmp)))

summarise_set <- function(d, label) {
  n <- nrow(d); k <- sum(d$agrees)
  bt <- binom.test(k, n, 0.5)
  sp <- suppressWarnings(cor.test(d$fcg_t, d$p14_t, method = "spearman"))
  data.frame(
    set = label, n_genes = n,
    pct_same_direction = round(100 * k / n, 1),
    binom_p = signif(bt$p.value, 3),
    spearman_rho = round(unname(sp$estimate), 3),
    spearman_p = signif(sp$p.value, 3),
    median_abs_t_p14 = round(median(abs(d$p14_t)), 2),
    n_fdr05_p14 = sum(d$p14_fdr < 0.05),
    stringsAsFactors = FALSE)
}

summ <- rbind(
  summarise_set(cmp, "all genes tested (background)"),
  summarise_set(cmp[cmp$sex_biased, ], "adult sex-biased (FCG FDR < 0.05)"),
  summarise_set(cmp[cmp$gonad_dependent, ], "gonad-dependent (sex-biased + GDX-reversed)"),
  summarise_set(cmp[cmp$top_quartile, ], "gonad-dependent, top |t| quartile")
)
print(summ, row.names = FALSE)
write.csv(summ, file.path(out_dir, "agreement_summary.csv"), row.names = FALSE)


## ---- the genes the manuscript names ---------------------------------------

markers <- c("Cux2", "Bcl6", "Stat5a", "Stat5b",      # GH-responsive TFs (S7F)
             "Cyp2b9", "Cyp2c38", "Cyp2d9", "Mtmr11", # validated / tested
             "Elovl3", "Scd1", "Cers6",               # chain-length enzymes (S10A)
             "Slco1a1", "Mup20", "C8a", "Nipal1")     # Xenium sex markers (Fig 2G)
mk <- cmp[match(markers, cmp$gene), ]
mk$gene <- markers
print(mk[, c("gene", "fcg_t", "fcg_fdr", "gdx_t", "gonad_dependent", "p14_t", "p14_fdr", "agrees")],
      row.names = FALSE, digits = 3)
write.csv(mk, file.path(out_dir, "marker_genes.csv"), row.names = FALSE)

cat(sprintf("\nwritten to %s\n", out_dir))
cat("NOTE: 3 mice per sex at P14. The direction-agreement columns are the\n")
cat("readout; n_fdr05_p14 is reported for completeness but is power-limited.\n")


### Fig. S8 - Data 2: positive control, effect size and power ###
#
# The gonad-dependent genes showed ~55% direction agreement at P14 against a
# 51.9% background, and none reached FDR < 0.05. That is either "no biology at
# P14" or "no power with 3 mice per sex". This section separates the two.
#
# Three parts:
#
#  A. POSITIVE CONTROL. Sex-chromosome genes are sex-different for reasons that
#     have nothing to do with gonadal hormones, so they MUST be present at P14.
#     If the same pipeline, on the same 6 pseudobulks, detects Xist and the
#     Y-linked genes at high significance, then 3 vs 3 is not inherently
#     underpowered for a real sex difference of large effect.
#
#  B. EFFECT SIZE. For each gonad-dependent gene, is the adult logFC inside or
#     outside the P14 95% confidence interval? A CI that EXCLUDES the adult
#     effect is positive evidence that the effect is smaller at P14 - not merely
#     an absence of evidence.
#
#  C. POWER PER GENE. From the P14 standard errors, the smallest logFC this
#     design could have called at p < 0.05. Comparing that with each gene's
#     adult logFC gives the fraction of the adult effects we were actually
#     powered to see, which is the number that decides how much the null means.
#
# Writes, in p14_sci/gonad_dependent_at_p14/:
#   positive_control_sex_chromosome.csv
#   power_and_effect_size.csv       per gene: adult logFC, P14 logFC + CI, detectable?
#   power_summary.csv               the headline fractions

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(limma); library(edgeR); library(dplyr)
})
set.seed(123)

p14_root <- "fcgl_paper/p14_sci"  # old-path key; files resolved by fcgl_path()
out_dir <- file.path(FCGL_REPO, "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/p14/gonad_dependent_at_p14")

voom_fit <- function(counts, group, design) {
  y <- DGEList(counts)
  keep <- filterByExpr(y, group = group)
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  lmFit(voom(y, design, adaptive.span = FALSE), design)
}
hep_counts <- function(path, cell = "Hepatocytes") {
  pb <- readRDS(path)
  md <- pb@meta.data[pb@meta.data$cell_type == cell, , drop = FALSE]
  cnt <- as.matrix(SeuratObject::LayerData(pb, assay = "RNA", layer = "counts"))[, rownames(md), drop = FALSE]
  list(counts = cnt, meta = md)
}

## ---- refit P14, keeping the fit object (we need the standard errors) -------

p14 <- hep_counts(fcgl_path(p14_root, "p14_pseudobulks.rds"))
sex <- factor(p14$meta$sex, levels = c("female", "male"))
stopifnot(ncol(p14$counts) == 6L, all(table(sex) == 3L))
des <- model.matrix(~ sex)
fit <- eBayes(voom_fit(p14$counts, sex, des))
tt <- topTable(fit, coef = "sexmale", number = Inf, sort.by = "none")

# moderated SE of the logFC, and the 95% CI
se <- sqrt(fit$s2.post) * fit$stdev.unscaled[, "sexmale"]
tcrit <- qt(0.975, df = fit$df.total)
p14_tab <- data.frame(
  gene = rownames(fit), p14_logFC = fit$coefficients[, "sexmale"],
  p14_se = se, p14_t = tt$t, p14_fdr = tt$adj.P.Val,
  ci_lo = fit$coefficients[, "sexmale"] - tcrit * se,
  ci_hi = fit$coefficients[, "sexmale"] + tcrit * se,
  # smallest |logFC| this design could have called at p < 0.05 for this gene
  min_detectable_logFC = tcrit * se,
  stringsAsFactors = FALSE, row.names = NULL)
cat(sprintf("P14 fit: %d genes, residual df %.1f, median SE %.2f\n",
            nrow(p14_tab), median(fit$df.total), median(se)))


## ---- A. positive control: sex-chromosome genes ----------------------------
#
# Xist (X-inactivation, female) and the Y-linked genes. Present from before
# birth and independent of gonadal hormones, so a failure to detect THESE would
# mean the design cannot see any sex difference at all.

sex_linked <- c("Xist", "Ddx3y", "Uty", "Kdm5d", "Eif2s3y")
pc <- p14_tab[match(sex_linked, p14_tab$gene), ]
pc$gene <- sex_linked
pc$detected <- !is.na(pc$p14_logFC)
print(pc[, c("gene", "p14_logFC", "p14_t", "p14_fdr", "detected")], row.names = FALSE, digits = 3)
write.csv(pc, file.path(out_dir, "positive_control_sex_chromosome.csv"), row.names = FALSE)

ok <- pc[pc$detected & pc$p14_fdr < 0.05, ]
cat(sprintf("\npositive control: %d of %d sex-chromosome genes at FDR < 0.05\n",
            nrow(ok), sum(pc$detected)))
if (nrow(ok) == 0L) {
  warning("No sex-chromosome gene reached FDR < 0.05. Read part C before ",
          "concluding anything from the gonad-dependent null.")
}


## ---- B/C. effect size and power for the gonad-dependent genes -------------

sets <- read.csv(file.path(out_dir, "gene_sets.csv"), stringsAsFactors = FALSE)
gd <- sets[sets$gonad_dependent, c("gene", "fcg_t", "fcg_fdr", "gdx_t")]

# the adult logFC, from the same FCG fit used to define the set
fcg <- hep_counts(fcgl_path("fcgl_paper/fcg_sci/fcg_pseudobulks.rds"))
gon <- factor(fcg$meta$gonadal_type, levels = c("Ovaries", "Testes"))
fdes <- model.matrix(~ gon)
fcg_tt <- topTable(eBayes(voom_fit(fcg$counts, gon, fdes)), coef = "gonTestes",
                   number = Inf, sort.by = "none")
gd$adult_logFC <- fcg_tt$logFC[match(gd$gene, rownames(fcg_tt))]
rm(fcg)

gd <- merge(gd, p14_tab, by = "gene")
gd <- gd[!is.na(gd$adult_logFC) & !is.na(gd$p14_logFC), ]

# C: was the adult effect big enough for this design to have called it?
gd$powered <- abs(gd$adult_logFC) >= gd$min_detectable_logFC
# B: does the P14 interval exclude the adult effect?
gd$ci_excludes_adult <- gd$adult_logFC < gd$ci_lo | gd$adult_logFC > gd$ci_hi
# and is the P14 effect actually shrunk, rather than just noisy?
gd$shrunk <- abs(gd$p14_logFC) < 0.5 * abs(gd$adult_logFC)
write.csv(gd, file.path(out_dir, "power_and_effect_size.csv"), row.names = FALSE)

summ <- data.frame(
  n_gonad_dependent_tested = nrow(gd),
  median_abs_adult_logFC = round(median(abs(gd$adult_logFC)), 2),
  median_abs_p14_logFC = round(median(abs(gd$p14_logFC)), 2),
  median_min_detectable_logFC = round(median(gd$min_detectable_logFC), 2),
  pct_powered_for_adult_effect = round(100 * mean(gd$powered), 1),
  pct_ci_excludes_adult = round(100 * mean(gd$ci_excludes_adult), 1),
  pct_ci_excludes_adult_among_powered = round(100 * mean(gd$ci_excludes_adult[gd$powered]), 1),
  pct_p14_less_than_half_adult = round(100 * mean(gd$shrunk), 1),
  stringsAsFactors = FALSE)
print(t(summ))
write.csv(summ, file.path(out_dir, "power_summary.csv"), row.names = FALSE)

cat("\nHow to read this. pct_powered_for_adult_effect is the share of\n")
cat("gonad-dependent genes whose ADULT effect size exceeds what this design\n")
cat("could call at p < 0.05. Among those genes the null is informative, and\n")
cat("pct_ci_excludes_adult_among_powered says how often the P14 interval\n")
cat("positively rules the adult effect out rather than merely failing to find it.\n")


### Fig. S8 - Adult vs P14 sex bias and power (S8A-B) ###

library(ggplot2)
library(dplyr)
library(patchwork)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

dir_p14 <- file.path(FCGL_REPO, "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/p14/gonad_dependent_at_p14")
panel_dir <- fcgl_path("fcgl_paper/supp_figures/.build/panels")

pw <- read.csv(file.path(dir_p14, "power_and_effect_size.csv"), stringsAsFactors = FALSE)
pc <- read.csv(file.path(dir_p14, "positive_control_sex_chromosome.csv"), stringsAsFactors = FALSE)
pc <- pc[!is.na(pc$p14_logFC), ]

## ---- A: adult vs P14 effect, with the sex-chromosome positive control ------

big <- pw[abs(pw$adult_logFC) >= 1, ]
cat(sprintf("A: %d gonad-dependent genes with |adult logFC| >= 1\n", nrow(big)))

# The control genes are not in the gonad-dependent table, so their adult
# gonadal effect has to be MEASURED, not assumed to be zero. In the FCG design
# gonadal type is decoupled from chromosome complement, so a chromosomal gene
# should show no gonadal bias - but that is the claim being made here, so it is
# computed from the same FCG fit rather than asserted by plotting them at x = 0.
suppressPackageStartupMessages({library(Seurat); library(limma); library(edgeR)})
fp <- readRDS(fcgl_path("fcgl_paper/fcg_sci/fcg_pseudobulks.rds"))
fmd <- fp@meta.data[fp@meta.data$cell_type == "Hepatocytes", , drop = FALSE]
fcnt <- as.matrix(SeuratObject::LayerData(fp, assay = "RNA", layer = "counts"))[, rownames(fmd)]
rm(fp)
fgon <- factor(fmd$gonadal_type, levels = c("Ovaries", "Testes"))
fdes <- model.matrix(~ fgon)
fy <- DGEList(fcnt); fy <- fy[filterByExpr(fy, group = fgon), , keep.lib.sizes = FALSE]
fy <- calcNormFactors(fy)
ftt <- topTable(eBayes(lmFit(voom(fy, fdes, adaptive.span = FALSE), fdes)), coef = "fgonTestes", number = Inf, sort.by = "none")
pc$adult_logFC <- ftt$logFC[match(pc$gene, rownames(ftt))]
pc$adult_fdr <- ftt$adj.P.Val[match(pc$gene, rownames(ftt))]
print(pc[, c("gene", "adult_logFC", "adult_fdr", "p14_logFC", "p14_fdr")], row.names = FALSE, digits = 3)
# any control gene not expressed in the adult hepatocyte fit cannot be placed
pc <- pc[!is.na(pc$adult_logFC), ]
stopifnot(nrow(pc) > 0)

lim <- max(abs(c(big$adult_logFC, big$p14_logFC, pc$p14_logFC)), na.rm = TRUE) * 1.05

pA <- ggplot(big, aes(adult_logFC, p14_logFC)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              linewidth = 0.3, colour = "grey45") +
  geom_point(aes(colour = ifelse(adult_logFC < 0, "female", "male")),
             size = 0.7, alpha = 0.55, stroke = 0) +
  # the positive control, drawn on top: chromosomal sex differences are present
  # at P14, so these sit far from y = 0 while the gonad-dependent genes do not
  geom_point(data = pc, aes(x = adult_logFC, y = p14_logFC),
             shape = 21, size = 1.9, fill = "#F0C808", colour = "black", stroke = 0.3,
             inherit.aes = FALSE) +
  ggrepel::geom_text_repel(data = pc,
                           aes(x = adult_logFC, y = p14_logFC, label = gene),
                           inherit.aes = FALSE, size = pt(FCG$annot_small), family = "Arial",
                           fontface = "italic", min.segment.length = 0, segment.size = 0.2,
                           box.padding = 0.3, seed = 1) +
  scale_colour_manual(values = c(female = "#e54141", male = "#4173d8"),
                      labels = c(female = "Female-biased in adult", male = "Male-biased in adult"),
                      name = NULL) +
  coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  labs(x = "Adult gonadal sex bias\n(log<sub>2</sub>FC, gonadal male / female)",
       y = "P14 sex bias\n(log<sub>2</sub>FC, male / female)") +
  fcgl_theme_supp() +
  theme(
    axis.title.x = ggtext::element_markdown(size = FCG$axis_title, lineheight = 1.1),
    axis.title.y = ggtext::element_markdown(size = FCG$axis_title, lineheight = 1.1),
    axis.text = element_text(size = FCG$axis_text, colour = "black"),
    legend.position = "top", legend.text = element_text(size = FCG$legend_text),
    legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, -3, 0)
  ) +
  guides(colour = guide_legend(override.aes = list(size = 1.6, alpha = 1)))

## ---- B: how often the P14 interval excludes the adult effect ---------------

pw <- pw[order(-abs(pw$adult_logFC)), ]
n <- nrow(pw)
bands <- list("Top 10%" = 1:(n %/% 10),
              "10-25%"  = (n %/% 10 + 1):(n %/% 4),
              "25-50%"  = (n %/% 4 + 1):(n %/% 2),
              "Bottom 50%" = (n %/% 2 + 1):n)
bd <- do.call(rbind, lapply(names(bands), function(b) {
  s <- pw[bands[[b]], ]; p <- s[s$powered, ]
  data.frame(band = b, n = nrow(s), pct_powered = 100 * nrow(p) / nrow(s),
             pct_excl = if (nrow(p)) 100 * mean(p$ci_excludes_adult) else NA_real_,
             stringsAsFactors = FALSE)
}))
bd$band <- factor(bd$band, levels = names(bands))
print(bd, digits = 3)

pB <- ggplot(bd, aes(band, pct_excl)) +
  geom_col(fill = "grey35", width = 0.68) +
  geom_text(aes(label = sprintf("%.0f%%\n(%.0f%% powered)", pct_excl, pct_powered)),
            vjust = -0.25, lineheight = 0.9,
            family = "Arial", size = pt(FCG$annot_dense)) +
  # x padding matters here: expand = FALSE on coord_cartesian removes it on
  # BOTH axes, and the two-line labels on the outer bars then run off the panel
  scale_y_continuous(breaks = c(0, 50, 100), expand = expansion(mult = c(0, 0))) +
  scale_x_discrete(expand = expansion(add = 0.78)) +
  coord_cartesian(ylim = c(0, 132)) +
  labs(x = "Adult effect size (|log<sub>2</sub>FC| rank)",
       y = "P14 interval excludes<br>the adult effect (%)") +
  fcgl_theme_supp() +
  theme(
    axis.title.x = ggtext::element_markdown(size = FCG$axis_title),
    axis.title.y = ggtext::element_markdown(size = FCG$axis_title, lineheight = 1.1),
    axis.text = element_text(size = FCG$axis_text, colour = "black"),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

# Panels are saved separately at their final page size, as everywhere else, so
# the sizes declared in fcgl_theme.R are the sizes that print. A is full width
# (the repelled control labels need the room); B carries four bars and sits at
# half width on its own row.
ggsave(file.path(panel_dir, "FigS8A_adult_vs_p14_sex_bias.pdf"), pA,
       width = SUPP$full, height = 78, units = "mm", device = cairo_pdf)
ggsave(file.path(panel_dir, "FigS8B_power_by_effect_size.pdf"), pB,
       width = SUPP$half, height = 52, units = "mm", device = cairo_pdf)


### Fig. S8 - Data 3: hormone replacement, hepatocyte genes (S8C) ###
#
# Added 2026-12-01 (was tmp_gdx_hormone_arms.R section 3 until 2026-12-01).
# Eight-group gonadectomy cohort (csb177) from preprocessing_02 Part 1:
# hepatocyte pseudobulks of 38 mice (failed pumps dropped; f_g_e 6, f_g_t 6,
# f_g_v 5, f_s_v 6, m_g_e 3, m_g_t 4, m_g_v 4, m_s_v 4). The paper's other GDX
# results use the original 22 vehicle mice and are unchanged.
# limma-voom (filterByExpr(group) + TMM + voom, ~ 0 + group, as S7F/S10A),
# contrasts: GDX vs sham (vehicle) per sex; GDX + testosterone and GDX +
# estradiol vs GDX + vehicle per sex; sham male vs sham female (the sex axis).
# Restoration test: over the genes sex-biased in the shams (FDR < 0.05), the
# Spearman rho between each contrast's t and the sham sex t (positive = moves
# towards the male pattern) and the % of genes moving towards male.
# Wrote figure_source_data/TableS10a_hormone_replacement_hepatocyte_genes.csv and
# hormone_arms/restoration_genes.csv until 2026-12-24; it now writes neither and
# checks the canonical table instead (see the note below).
# The restoration numbers printed below are the 38-mouse answer throughout, so
# their two GDX-vs-sham rows are NOT the paper's: those are rule B, 22 mice.
# NOTE (numbers, computed): 14,959 genes; sham sex FDR < 0.05: 902 (513 male,
# 389 female); male GDX vs sham 57; female GDX vs sham 1; m T 12, m E2 7, f T 2,
# f E2 0. Restoration (rho; % towards male): male GDX -0.84, 2%; female GDX
# +0.52, 79%; male GDX + T +0.48, 66%; male GDX + E2 -0.36, 30%; female GDX + E2
# -0.27, 34%; female GDX + T +0.12, 49%.

library(Seurat)
library(edgeR)
library(limma)

# 2026-12-24: this block and Data 4 below no longer WRITE Tables S10a and S10b.
# They were a second producer of tables that Workflow 19 also produces, and on
# 24 December the two stopped agreeing. Three of the seven contrasts -
# m_gdx_vs_sham, f_gdx_vs_sham and sham_sex - compare vehicle animals only, for
# which no hormone was ever intended, so they are now fitted on all 22 vehicle
# mice (rule B; docs/handoffs/2026-12-24_csb177_deposit_scope.md). This block
# knows only the 38-mouse fit and would write a table contradicting the paper's
# on those three contrasts.
#
# What it does instead: it still runs the 38-mouse fit, and CHECKS the four
# hormone contrasts it can legitimately speak for against the canonical table,
# stopping if they have drifted. The duplicate producer has become a test.
# Nothing here writes; the canonical tables are written only by
# scripts/reports/cohort_panels_gdx.R through Workflow 19.
HA_VEHICLE_CONTRASTS <- c("m_gdx_vs_sham", "f_gdx_vs_sham", "sham_sex")
check_canonical_s10 <- function(fitted, canonical, feature, label, compare = TRUE) {
  path <- file.path(FCGL_REPO, "results/current/02_gonadal_sex_and_hepatocyte_gene_expression",
                    "supplementary_tables", canonical)
  if (!file.exists(path)) stop(sprintf("%s: canonical table missing: %s", label, path), call. = FALSE)
  want <- read.csv(path, stringsAsFactors = FALSE)
  if (!"fit" %in% names(want)) {
    stop(sprintf(paste("%s: %s has no `fit` column, so it predates the rule A / rule B split.",
                       "Re-run Workflow 19 --cohort=gdx before trusting either table."),
                 label, canonical), call. = FALSE)
  }
  hormone <- setdiff(unique(fitted$contrast), HA_VEHICLE_CONTRASTS)
  for (k in hormone) {
    if (!identical(want$fit[want$contrast == k][[1L]], "hormone_38")) {
      stop(sprintf("%s: the %s contrast of %s is not the 38-mouse fit.", label, k, canonical), call. = FALSE)
    }
  }
  if (!compare) {
    # The canonical lipid table is built from the Workflow 49 compound list and this
    # block from the MS-DIAL merge, so the two name their features differently (232
    # of 1,129 names coincide) and a value check between them is meaningless. What is
    # checked is that the canonical table exists, is the rule-split one, and keeps its
    # four hormone contrasts on the 38 mice this fit also used.
    cat(sprintf("%s: %s is the rule-split table and its %d hormone contrasts are the 38-mouse fit; nothing is written here.\n",
                label, canonical, length(hormone)))
    return(invisible(NULL))
  }
  shared <- intersect(fitted[[feature]], want[[feature]])
  if (length(shared) < 0.5 * length(unique(want[[feature]]))) {
    stop(sprintf("%s: only %d features are shared with %s; the two have diverged.",
                 label, length(shared), canonical), call. = FALSE)
  }
  for (k in hormone) {
    a <- fitted[fitted$contrast == k, ]; a <- a$t[match(shared, a[[feature]])]
    b <- want[want$contrast == k, ]; b <- b$t[match(shared, b[[feature]])]
    if (!isTRUE(all.equal(a, b, tolerance = 1e-6))) {
      stop(sprintf(paste("%s: the %s contrast of this 38-mouse fit no longer reproduces %s.",
                         "One of the two has moved; reconcile them before publishing either."),
                   label, k, canonical), call. = FALSE)
    }
  }
  cat(sprintf("%s: %d hormone contrasts reproduce %s over %d shared features; the %d vehicle-only contrasts are rule B there and are NOT written here.\n",
              label, length(hormone), canonical, length(shared), length(HA_VEHICLE_CONTRASTS)))
}

dir_ha <- "fcgl_paper/gdx_sci/hormone_arms"  # old-path key; files resolved by fcgl_path()
contr_ha <- c(m_gdx_vs_sham = "m_g_v - m_s_v", f_gdx_vs_sham = "f_g_v - f_s_v",
              m_testo_vs_veh = "m_g_t - m_g_v", m_e2_vs_veh = "m_g_e - m_g_v",
              f_testo_vs_veh = "f_g_t - f_g_v", f_e2_vs_veh = "f_g_e - f_g_v",
              sham_sex = "m_s_v - f_s_v")
restore_ha <- function(t_mat, fdr_sex) { # rows = features, cols = contrasts
  sb <- fdr_sex < 0.05; s <- sign(t_mat[sb, "sham_sex"])
  do.call(rbind, lapply(setdiff(colnames(t_mat), "sham_sex"), function(k) data.frame(
    contrast = k, n_sex_biased = sum(sb),
    rho_with_sex = cor(t_mat[sb, k], t_mat[sb, "sham_sex"], method = "spearman"),
    pct_towards_male = 100 * mean(sign(t_mat[sb, k]) == s))))
}

pb_ha <- readRDS(fcgl_path(dir_ha, "gdx_pseudobulks_8group.rds"))
md_ha <- pb_ha@meta.data[pb_ha@meta.data$cell_type == "Hepatocytes", ]
cnt_ha <- as.matrix(SeuratObject::LayerData(pb_ha, assay = "RNA", layer = "counts"))[, rownames(md_ha)]
rm(pb_ha)
grp_ha <- factor(gsub("-", "_", md_ha$group)) # AggregateExpression writes "m-g-v"
stopifnot(identical(as.vector(table(grp_ha)), c(6L, 6L, 5L, 6L, 3L, 4L, 4L, 4L)))
des_ha <- model.matrix(~ 0 + grp_ha); colnames(des_ha) <- levels(grp_ha)
y_ha <- DGEList(cnt_ha)
y_ha <- calcNormFactors(y_ha[filterByExpr(y_ha, group = grp_ha), , keep.lib.sizes = FALSE])
cm_ha <- makeContrasts(contrasts = contr_ha, levels = des_ha); colnames(cm_ha) <- names(contr_ha)
ef_ha <- eBayes(contrasts.fit(lmFit(voom(y_ha, des_ha, adaptive.span = FALSE), des_ha), cm_ha))
de_ha <- do.call(rbind, lapply(names(contr_ha), function(k) {
  tt <- topTable(ef_ha, coef = k, number = Inf, sort.by = "none")
  data.frame(contrast = k, gene = rownames(tt), logFC = tt$logFC, t = tt$t, P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val)
}))
print(sapply(split(de_ha$adj.P.Val < 0.05, de_ha$contrast), sum))
t_ha <- sapply(names(contr_ha), function(k) de_ha$t[de_ha$contrast == k])
fdr_sex_ha <- de_ha$adj.P.Val[de_ha$contrast == "sham_sex"]
rg_ha <- restore_ha(t_ha, fdr_sex_ha); print(rg_ha, digits = 3)
# Both writes retired 2026-12-24; see the note at the head of this block. The two
# GDX-vs-sham rows of rg_ha are the 38-mouse answer to a rule-B question, so
# restoration_genes.csv is no longer written from here either: Figure S8C is
# rendered by Workflow 19 and reads its own fit.
check_canonical_s10(de_ha, "TableS10a_hormone_replacement_hepatocyte_genes.csv", "gene", "Data 3")


### Fig. S8 - Data 4: hormone replacement, liver lipids (S8D) ###
#
# Added 2026-12-01 (was tmp_gdx_hormone_arms.R section 4 until 2026-12-01).
# Same 38 mice. Input: the two MS-DIAL Normalized-TIC exports of the csb177
# cohort (negative and positive mode) in gdx_sci/hormone_arms/. Modes merged:
# one feature per full Metabolite name, keeping the feature with the highest
# mean QC intensity (reproduces the 1,210-feature lipidomics_gdxhr.csv at full
# precision); failed-pump mice dropped; internal standards removed.
# limma on log2 values, ~ 0 + group, the same contrasts and restoration test as
# Data 3. Writes hormone_arms/lipidomics_gdxhr_merged_38mice.csv. It wrote
# figure_source_data/TableS10b_hormone_replacement_lipids.csv and
# hormone_arms/restoration_lipids.csv until 2026-12-24; it now writes neither,
# for the reason given in Data 3, and checks the canonical table instead.
# NOTE (numbers, computed): 1,207 lipids; sham sex FDR < 0.05: 380; male GDX vs
# sham 97; female GDX 0; m T 0, m E2 1, f T 0, f E2 18. Restoration: male GDX
# -0.76, 2%; female GDX +0.21, 83%; male GDX + T +0.56, 64%; male GDX + E2
# +0.25, 61%; female GDX + E2 +0.10, 38%; female GDX + T +0.18, 43%.

library(dplyr)
library(limma)

dir_ha <- "fcgl_paper/gdx_sci/hormone_arms"  # old-path key; files resolved by fcgl_path()
read_msdial_ha <- function(f, mode) {
  x <- read.delim(fcgl_path(dir_ha, f), skip = 4, check.names = FALSE, quote = "")
  qc <- grep("^QC", names(x), value = TRUE)
  x$mode <- mode; x$avg_qc <- rowMeans(x[, qc]); x$qc_cv <- apply(x[, qc], 1, function(v) sd(v) / mean(v))
  x
}
lip_ha <- rbind(read_msdial_ha("Normalized-TIC_curated_csb177_neg.txt", "neg"),
                read_msdial_ha("Normalized-TIC_curated_csb177_pos.txt", "pos"))
names(lip_ha) <- sub("^CSB177", "csb177", names(lip_ha))
lip_ha <- lip_ha %>% group_by(`Metabolite name`) %>%
  mutate(n_features = n(), modes_detected = paste(sort(unique(mode)), collapse = "+")) %>%
  slice_max(avg_qc, n = 1, with_ties = FALSE) %>% ungroup() %>% arrange(Ontology, `Metabolite name`) %>% as.data.frame()
stopifnot(nrow(lip_ha) == 1210)
samp_ha <- grep("^csb177-", names(lip_ha), value = TRUE)
mouse_ha <- sub("^csb177-0*([0-9]+)_.*$", "csb177_\\1", samp_ha)
# sheet "metadata" of gdx_sci/sci_metadata.xlsx, converted to CSV (2026-12-12)
meta_ha <- read.csv(fcgl_path("fcgl_paper/gdx_sci/sci_metadata.xlsx"), check.names = FALSE)
stopifnot(all(sub("^csb177-[0-9]+_", "", samp_ha) == meta_ha$group[match(mouse_ha, meta_ha$sequencing_name)]))
keep_ha <- samp_ha[!mouse_ha %in% meta_ha$sequencing_name[meta_ha$pump_status == "no"]]
feature_cols_ha <- c("Alignment ID", "mode", "Average Rt(min)", "Average Mz", "Metabolite name", "Adduct type", "Ontology",
                     "Formula", "INCHIKEY", "Fill %", "S/N average", "avg_qc", "qc_cv", "n_features", "modes_detected")
write.csv(lip_ha[, c(feature_cols_ha, keep_ha, grep("^QC", names(lip_ha), value = TRUE))],
          fcgl_path(dir_ha, "lipidomics_gdxhr_merged_38mice.csv"), row.names = FALSE)

lipx_ha <- lip_ha[!grepl("^IS", lip_ha$Ontology), ]
m_lip_ha <- log2(as.matrix(lipx_ha[, keep_ha])); rownames(m_lip_ha) <- lipx_ha$`Metabolite name`
stopifnot(all(is.finite(m_lip_ha)), length(keep_ha) == 38)
g_lip_ha <- factor(sub("^csb177-[0-9]+_", "", keep_ha))
d_lip_ha <- model.matrix(~ 0 + g_lip_ha); colnames(d_lip_ha) <- levels(g_lip_ha)
cm_lip_ha <- makeContrasts(contrasts = contr_ha, levels = d_lip_ha); colnames(cm_lip_ha) <- names(contr_ha)
ef_lip_ha <- eBayes(contrasts.fit(lmFit(m_lip_ha, d_lip_ha), cm_lip_ha))
dl_ha <- do.call(rbind, lapply(names(contr_ha), function(k) {
  tt <- topTable(ef_lip_ha, coef = k, number = Inf, sort.by = "none")
  data.frame(contrast = k, lipid = rownames(tt), class = lipx_ha$Ontology, logFC = tt$logFC, t = tt$t,
             P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val)
}))
print(sapply(split(dl_ha$adj.P.Val < 0.05, dl_ha$contrast), sum))
tl_ha <- sapply(names(contr_ha), function(k) dl_ha$t[dl_ha$contrast == k])
rl_ha <- restore_ha(tl_ha, dl_ha$adj.P.Val[dl_ha$contrast == "sham_sex"]); print(rl_ha, digits = 3)
# Retired 2026-12-24, as the two writes of Data 3. Table S10b's three vehicle-only
# contrasts are fitted on all 22 vehicle mice by Workflow 19; this 38-mouse fit
# can only check the four hormone contrasts. Note that the canonical table is
# built from the Workflow 49 compound list, not from this MS-DIAL merge, so the
# check is on the lipids the two have in common.
check_canonical_s10(dl_ha, "TableS10b_hormone_replacement_lipids.csv", "lipid", "Data 4", compare = FALSE)


### Fig. S8 - Hormone replacement restores the sex axis (S8C-D) ###
#
# One panel per data set (C hepatocyte genes, D lipids), from Data 3 and 4: for
# each contrast, Spearman rho between its t and the sham male-vs-female t over
# the features sex-biased in the shams; positive = shifts towards the male
# pattern (blue), negative = towards the female pattern (red). Label: % of those
# features moving towards male. Rows grouped by the sex of the animals.

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

dir_ha <- "fcgl_paper/gdx_sci/hormone_arms"  # old-path key; files resolved by fcgl_path()
lab_ha <- c(m_gdx_vs_sham = "GDX vs sham", m_testo_vs_veh = "GDX + T vs GDX", m_e2_vs_veh = "GDX + E2 vs GDX",
            f_gdx_vs_sham = "GDX vs sham", f_testo_vs_veh = "GDX + T vs GDX", f_e2_vs_veh = "GDX + E2 vs GDX")
panel_ha <- function(file, what, out) {
  # Retired 2026-12-24 with Data 3 and Data 4 above. This panel reads
  # restoration_genes.csv / restoration_lipids.csv, which are no longer written,
  # and whose two GDX-vs-sham rows were the 38-mouse answer to a rule-B question.
  # Figures S8C and S8D are rendered by scripts/reports/cohort_panels_gdx.R
  # through Workflow 19, which fits those two rows on all 22 vehicle mice.
  stop(sprintf(paste("Figure S8%s is no longer drawn here: %s holds the superseded 38-mouse",
                     "GDX-vs-sham rows. Render it with\n  Rscript scripts/workflows/19_manuscript_cohort_panels.R",
                     "--cohort=gdx --input=GDX_HANDOFF --output=FRESH_DIR"),
               if (grepl("genes", file)) "C" else "D", file), call. = FALSE)
  r <- read.csv(fcgl_path(dir_ha, file))
  r$sex <- factor(ifelse(substr(r$contrast, 1, 1) == "m", "Males", "Females"), levels = c("Males", "Females"))
  r$lab <- factor(lab_ha[r$contrast], levels = rev(unique(lab_ha)))
  r$dir <- ifelse(r$rho_with_sex > 0, "male", "female")
  p <- ggplot(r, aes(rho_with_sex, lab)) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_segment(aes(x = 0, xend = rho_with_sex, yend = lab, colour = dir), linewidth = 0.6) +
    geom_point(aes(colour = dir), size = 1.6) +
    geom_text(aes(x = 1.02, label = sprintf("%.0f%%", pct_towards_male)), hjust = 0, family = "Arial",
              size = pt(FCG$annot_small)) +
    facet_grid(sex ~ ., switch = "y") +
    scale_colour_manual(values = c(male = "#4173d8", female = "#e54141"), guide = "none") +
    scale_x_continuous(limits = c(-1, 1.3), breaks = c(-1, -0.5, 0, 0.5, 1),
                       labels = c("−1", "−0.5", "0", "0.5", "1")) +
    geom_text(data = data.frame(sex = factor("Males", levels = c("Males", "Females"))),
              aes(x = 1.02, y = Inf, label = "% to male"), inherit.aes = FALSE, hjust = 0, vjust = -0.4,
              family = "Arial", size = pt(FCG$annot_small)) +
    labs(x = "ρ with sham sex bias", y = NULL,
         title = sprintf("%s (%d sex-biased)", what, r$n_sex_biased[1])) +
    coord_cartesian(clip = "off") +
    fcgl_theme_supp() +
    theme(
      axis.text = element_text(size = FCG$axis_text, colour = "black"),
      axis.title = element_text(size = FCG$axis_title),
      axis.line.x = element_line(linewidth = 0.3), axis.ticks.x = element_line(linewidth = 0.3, colour = "black"),
      axis.ticks.y = element_blank(),
      strip.text.y.left = element_text(size = FCG$axis_text, angle = 90),
      strip.placement = "outside", strip.background = element_blank(),
      plot.title = element_text(size = FCG$axis_text, hjust = 0, margin = margin(0, 0, 6, 0)),
      plot.title.position = "plot",
      plot.margin = margin(10, 16, 2, 2)
    )
  ggsave(fcgl_path("fcgl_paper/supp_figures/.build/panels", out),
         plot = p, width = SUPP$half / 25.4, height = 52 / 25.4, units = "in", device = cairo_pdf)
}
# Not called since 2026-12-24: panel_ha() now stops with the reason. The calls are
# left here so the block still reads as the record of how S8C-D used to be drawn.
#   panel_ha("restoration_genes.csv", "Hepatocyte genes", "FigS8C_hormone_replacement_genes.pdf")
#   panel_ha("restoration_lipids.csv", "Lipids", "FigS8D_hormone_replacement_lipids.pdf")
cat("Figures S8C-D are drawn by Workflow 19 (--cohort=gdx), not by this script.\n")


### Fig. S8 - Supplementary table ###
#
# The per-gene basis of both panels: manuscript Table S9 (file renamed
# TableS27_* -> TableS7_* on 2026-12-01 and TableS7_* -> TableS9_* on
# 2026-12-02, each time with the other source-data tables, to follow the
# manuscript's supplementary table list).

tab <- read.csv(file.path(dir_p14, "gene_sets.csv"), stringsAsFactors = FALSE)
pwr <- read.csv(file.path(dir_p14, "power_and_effect_size.csv"), stringsAsFactors = FALSE)
tab <- merge(tab,
             pwr[, c("gene", "adult_logFC", "p14_se", "ci_lo", "ci_hi",
                     "min_detectable_logFC", "powered", "ci_excludes_adult")],
             by = "gene", all.x = TRUE)
write.csv(tab,
          fcgl_path("fcgl_paper/figure_source_data", "TableS9_p14_gonad_dependent_sex_bias.csv"),
          row.names = FALSE)
cat(sprintf("Table S9 (file TableS9_*): %d genes (%d gonad-dependent)\n", nrow(tab), sum(tab$gonad_dependent)))


### Fig. S8 - Assemble full figure (supp_figures/FigureS8.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S8"))
