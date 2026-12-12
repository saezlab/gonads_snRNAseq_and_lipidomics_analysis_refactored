### Figure S9 panels ###
#
# Human bulk-hepatocyte sex-bias agreement and correlation with the mouse contrasts.
#
# Sections in this file:
#   S9A
#   S9B
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS9*.pdf, assembled into
# supp_figures/FigureS9.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S9 - Human sex-bias direction agreement, bulk hepatocytes (S9A) ###

# Of the mouse genes with |t| > 5.4 in the gonadal sex contrast, the fraction
# whose human sex statistic (limma t, + = male) has the same sign; exact
# binomial test against 50% with Clopper-Pearson 95% CI. Mouse statistics are
# Table S10 (overall: testes_vs_ova; PC: centraltestes_vs_centralova; PP:
# portaltestes_vs_portalova), matched to human sex_overall / sex_in_pc /
# sex_in_pp. Autosomal, reciprocal one-to-one orthologues only, exactly as
# written by preprocessing_04_human_snrnaseq.R (human_rahman_mousehuman_sex_*_<run>.csv).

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

hdir <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/human/rahman"
runs  <- c("≤50 y" = "age_le50_min20", ">50 y" = "age_gt50_min20")
# Bulk hepatocytes only; the per-compartment rows are S21B.
comps <- c(Overall = "sex_overall")
MOUSE_SIG_T <- 5.4

res <- do.call(rbind, lapply(names(runs), function(r) do.call(rbind, lapply(names(comps), function(cm) {
  d <- read.csv(file.path(hdir, sprintf("human_rahman_mousehuman_%s_%s.csv", comps[[cm]], runs[[r]])))
  k <- abs(d$mouse_t) > MOUSE_SIG_T & !is.na(d$human_t)
  a <- sum(sign(d$mouse_t[k]) == sign(d$human_t[k])); bt <- binom.test(a, sum(k), 0.5)
  data.frame(cohort = r, compartment = cm, n_orth = nrow(d), n = sum(k), agree = a / sum(k),
             lo = bt$conf.int[1], hi = bt$conf.int[2], p = bt$p.value)
}))))
print(res, digits = 4)

fmt_p <- function(p) {
  if (p >= 0.001) return(sprintf("italic(P) == '%s'", formatC(p, digits = 2, format = "fg")))
  e <- floor(log10(p)); m <- p / 10^e
  sprintf("italic(P) == '%.1f' %%*%% 10^'%s'", m, sub("-", "−", as.character(e)))
}
res$plab <- vapply(res$p, fmt_p, "")
res$cohort <- factor(res$cohort, levels = names(runs))
res$compartment <- factor(res$compartment, levels = names(comps))

pd <- position_dodge(width = 0.72)
p <- ggplot(res, aes(compartment, 100 * agree, group = cohort)) +
  geom_hline(yintercept = 50, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
  geom_errorbar(aes(ymin = 100 * lo, ymax = 100 * hi, colour = compartment), position = pd,
                width = 0.2, linewidth = 0.4) +
  geom_point(aes(colour = compartment, shape = cohort), position = pd, size = 2,
             fill = "white", stroke = 0.6) +
  geom_text(aes(y = 100 * hi + 1, label = plab), position = pd, parse = TRUE, vjust = 0,
            family = "Arial", size = pt(FCG$annot_small)) +
  geom_text(aes(y = 44.2, label = paste0("n = ", n)), position = pd,
            family = "Arial", size = pt(FCG$annot_small), colour = "grey30") +
  scale_colour_manual(values = c(Overall = "black", Pericentral = "#4d4d4d", Periportal = "#a6a6a6"),
                      guide = "none") +
  scale_shape_manual(values = c("≤50 y" = 16, ">50 y" = 21), name = "Donors") +
  scale_y_continuous(limits = c(43.5, 71), breaks = seq(45, 70, 5)) +
  labs(x = NULL, y = "Mouse sex-biased genes with\nsame direction in human (%)") +
  fcgl_theme_supp() +
  theme(axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(colour = "black"), legend.position = "top",
        legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0))
ggsave("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels/FigS9A_human_sexbias_direction_agreement.pdf",
       p, width = 69.63, height = 45.28, units = "mm", device = cairo_pdf)


### Fig. S9 - Human sex bias vs mouse gonadal and chromosomal (S9B) ###

# Human hepatocyte sex statistic (limma t, sex_overall, + = male) against the
# mouse FCG hepatocyte pseudobulk t for Testes vs Ovaries (gonadal) and XY vs XX
# (chromosomal), Spearman rho over autosomal reciprocal one-to-one orthologues.
# Mouse t are taken from ttop_full_list.RData (identical to the Table S3
# columns that preprocessing_04_human_snrnaseq.R reads) and mapped to human with that
# script's ortholog table and sex-linked gene filter, reproduced below; the
# gonadal mapping is checked against the file it wrote. Scatters: <= 50 y cohort
# (age_le50_min20); right: rho for both cohorts. Points coloured by mouse bias
# where |mouse t| > 5.4.

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(patchwork)

hdir <- "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/human/rahman"
load("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData")
mt <- function(ct) { h <- ttop_full_list[[ct]]$Hepatocytes; setNames(h$t_Hepatocytes, h$ID) }
mouse <- list(gonadal = mt("Testes vs Ovaries"), chromosomal = mt("XY vs XX"))

# ortholog map and sex-linked filter as in preprocessing_04_human_snrnaseq.R (o1s, to_human)
X_ESCAPE <- c("KDM5C","ZFX","ZRSR2","PUDP","HDHD1","EDA","OPHN1","JPX","FTX",
              "KDM6A","EIF1AX","DDX3X","USP9X","STS","RPS4X","SMC1A","CA5B",
              "TXLNG","ARSD","ARSL","ARSE","PRKX","NLGN4X","TBL1X","ZBED1",
              "CD99","SHOX","ASMTL","P2RY8","AKAP17A","GTPBP6","PLCXD1","DHRSX",
              "ZFX-AS1","XIST","TSIX")
Y_GENES  <- c("USP9Y","DDX3Y","UTY","KDM5D","EIF1AY","RPS4Y1","RPS4Y2","NLGN4Y",
              "PRKY","TBL1Y","ZFY","TXLNGY","PCDH11Y","TMSB4Y","AMELY","SRY")
is_sex_linked <- function(sym)
  grepl("Y$|^TTTY|^LINC00278$|^ZFY|^UTY$|^PRKY$|^TBL1Y$", sym) |
  sym %in% X_ESCAPE | sym %in% Y_GENES
orth <- read.csv(file.path(hdir, "human_rahman_orthologs_resolved.csv"), stringsAsFactors = FALSE)
o1s <- orth[!is.na(orth$human) & orth$in_data & orth$reciprocal, c("mouse", "human")]
o1s <- o1s[!duplicated(o1s$human) & !duplicated(o1s$mouse), ]
o1s <- o1s[!is_sex_linked(o1s$human), ]

pair <- function(run) {
  lim <- read.csv(file.path(hdir, sprintf("human_rahman_limma_all_contrasts_%s.csv", run)))
  lim <- lim[lim$contrast == "sex_overall", ]
  d <- data.frame(mouse = o1s$mouse, human = o1s$human,
                  gonadal = unname(mouse$gonadal[o1s$mouse]),
                  chromosomal = unname(mouse$chromosomal[o1s$mouse]),
                  human_t = lim$t[match(o1s$human, lim$gene)])
  d[complete.cases(d), ]
}
d50 <- pair("age_le50_min20"); dall <- pair("age_gt50_min20")

# check against the per-gene gonadal file preprocessing_04 wrote
chk <- read.csv(file.path(hdir, "human_rahman_mouse_human_sexbias_age_le50_min20.csv"))
stopifnot(nrow(chk) == nrow(d50), setequal(chk$human, d50$human),
          max(abs(chk$mouse_t - d50$gonadal[match(chk$human, d50$human)])) < 1e-8,
          max(abs(chk$human_t - d50$human_t[match(chk$human, d50$human)])) < 1e-8)

rho <- do.call(rbind, lapply(list("≤50 y" = d50, ">50 y" = dall), function(d)
  data.frame(contrast = c("Gonadal", "Chromosomal"), n = nrow(d),
             rho = c(cor(d$gonadal, d$human_t, method = "spearman"),
                     cor(d$chromosomal, d$human_t, method = "spearman")))))
rho$cohort <- rep(c("≤50 y", ">50 y"), each = 2)
print(rho, digits = 4)

umin <- function(x) gsub("-", "−", format(x, trim = TRUE))
th <- fcgl_theme_supp() +
  theme(axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(colour = "black"), plot.title = element_text(size = FCG$plot_title, hjust = 0.5))

scat <- function(col, xlab, ttl) {
  d <- d50; d$x <- d[[col]]
  d$bias <- ifelse(abs(d$x) <= 5.4, "ns", ifelse(d$x > 0, "male", "female"))
  d <- d[order(d$bias != "ns"), ]
  r <- rho$rho[rho$cohort == "≤50 y" & rho$contrast == ttl]
  xl <- 25
  d$x <- pmin(pmax(d$x, -xl), xl)
  ggplot(d, aes(x, human_t)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey70") +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey70") +
    geom_point(aes(colour = bias), size = 0.5, stroke = 0, alpha = 0.6) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.4) +
    annotate("text", x = -xl, y = 7.4, hjust = 0, vjust = 1, family = "Arial", size = pt(FCG$annot_small),
             label = sprintf("ρ = %s\nn = %s", umin(sprintf("%.2f", r)),
                             format(nrow(d), big.mark = ","))) +
    scale_colour_manual(values = c(ns = "grey75", female = "#e54141", male = "#4173d8"), guide = "none") +
    scale_x_continuous(labels = umin, breaks = c(-20, -10, 0, 10, 20)) +
    scale_y_continuous(labels = umin) +
    coord_cartesian(xlim = c(-xl, xl), ylim = c(-7.5, 7.5)) +
    labs(x = xlab, y = "Human sex bias, t (≤50 y)", title = ttl) + th
}
pG1 <- scat("gonadal", "Mouse gonadal male vs female, t", "Gonadal")
pG2 <- scat("chromosomal", "Mouse XY vs XX, t", "Chromosomal")

rho$contrast <- factor(rho$contrast, levels = c("Gonadal", "Chromosomal"))
rho$cohort <- factor(rho$cohort, levels = c("≤50 y", ">50 y"))
pG3 <- ggplot(rho, aes(cohort, rho, fill = contrast)) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = umin(sprintf("%.2f", rho)), y = rho + 0.004),
            position = position_dodge(width = 0.75), vjust = 0, family = "Arial", size = pt(FCG$annot_small)) +
  scale_fill_manual(values = c(Gonadal = "grey25", Chromosomal = "grey70"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), labels = umin, limits = c(0, 0.22)) +
  labs(x = NULL, y = "Spearman ρ with human sex t") + th +
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98),
        legend.justification = c(1, 1), legend.key.size = unit(3, "mm"))

p <- pG1 + pG2 + pG3 + plot_layout(widths = c(1, 1, 0.6))
ggsave("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels/FigS9B_human_sexbias_vs_mouse_gonadal_chromosomal.pdf",
       p, width = 148.26, height = 57.24, units = "mm", device = cairo_pdf)


### Fig. S9 - Assemble full figure (supp_figures/FigureS9.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S9"))
