### Pnpla3, the field's obvious candidate (Figure 3A, Figure 5K) ###
#
# Added 20 December 2026. Why this script exists: PNPLA3 is the top human
# steatosis risk gene and the human disease is sex-dimorphic, so a liver sex-
# dimorphism paper that never mentions it leaves the reader's first question
# unanswered. Figure 3 therefore opens with it (James, 20 December 2026: "consider
# adding a 4th block, first: Pnpla3 as the most obvious candidate in the field").
#
#   3A  Pnpla3's hepatocyte sex bias is GONADAL, not chromosomal; it is absent
#       before puberty, it is reversed by gonadectomy in both sexes, and the two
#       hormone-replacement arms move it in the matching directions.
#   5K  Pnpla3 is periportal, and its sex bias is concentrated in that zone:
#       the portal-central gradient is steep in gonadal females and shallow in
#       gonadal males, so the sexes separate periportally and barely pericentrally.
#
#       5K was drawn as Figure 3B on 20 December 2026 and moved the same day, because
#       Figure 3 would then have introduced zonation two figures before Figure 5
#       establishes how zones are assigned (James: "is it a problem that i bring in
#       zonation long before the first zonation figure"). The panel is unchanged; only
#       its destination is. Pnpla3 is therefore a thread: the candidate in Figure 3,
#       and periportal in Figure 5 where the zones have been defined.
#
# What this block does NOT claim, deliberately: that Pnpla3 explains the lipid
# phenotype. It does not. Total TG is not sex-biased at all, TG species track
# Pnpla3 less well than lipids in general, and both Pnpla3 knockout arms are
# null - as the Basantani et al. 2011 (J Lipid Res 52:318-29) description of this
# allele predicts. Those negatives belong in the supplement; this block is the
# regulation result that motivates looking elsewhere, which Figure 3 then does.
#
# Inputs are saved supplementary tables only; nothing is refitted.
#   TableS3_FCG_sciRNAseq_as_run.csv              gonadal and chromosomal sex, per cell type
#   TableS4_GDX_sciRNAseq.csv                     gonadectomy, each sex
#   TableS9_p14_gonad_dependent_sex_bias.csv      the sex effect before puberty
#   TableS10_zonation_differential_results.csv    zone, sex, and zone-within-sex contrasts
#
# Run:
#   Rscript scripts/reports/pnpla3_candidate_panels.R
#
# Writes results/figure_panels/Figure3/Figure3A.pdf and results/figure_panels/Figure5/
# Figure5K.pdf, and source tables to
# results/current/03_sphingolipid_chain_length_and_sex_bias/pnpla3/tables/.

## ---- locate this script's own directory ------------------------------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
SCRIPT_DIR <- if (length(.f)) dirname(normalizePath(.f[1])) else getwd()
FCGL_FIGDIR <- Sys.getenv("FCGL_FIGDIR", file.path(SCRIPT_DIR, "..", "figures"))
FCGL_FIGDIR <- normalizePath(FCGL_FIGDIR, mustWork = TRUE)
Sys.setenv(FCGL_FIGDIR = FCGL_FIGDIR)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))   # sources fcgl_paths.R, defines FCGL_REPO
## ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(ggplot2))

repo <- function(...) file.path(FCGL_REPO, ...)
out_tab <- repo("results/current/03_sphingolipid_chain_length_and_sex_bias", "pnpla3/tables")
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
panel_main <- repo("results/figure_panels/Figure3")
panel_zone <- repo("results/figure_panels/Figure5")
for (d in c(panel_main, panel_zone)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
source(repo("scripts/reports/manuscript_panel_io.R"))   # msp_theme, manuscript_panel_graphics

MALE   <- "#4173d8"
FEMALE <- "#e54141"
msp_fs <- 7 / ggplot2::.pt                        # 7 pt in-panel labels

GENE <- "Pnpla3"
s2 <- repo("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables")
s5 <- repo("results/current/05_pericentral_and_periportal_hepatocyte_bias/supplementary_tables")

one <- function(path, key, value) {
  x <- read.csv(path)
  r <- x[x[[key]] == GENE, , drop = FALSE]
  if (nrow(r) != 1L) stop(sprintf("expected one %s row in %s, got %d", GENE, basename(path), nrow(r)))
  r[[value]]
}

## ---- 3A: the sex bias is gonadal, post-pubertal and gonad-dependent --------
##
## Five contrasts, three saved fits, one statistic: the hepatocyte limma t. They
## are not from one model and the panel does not pretend otherwise - the axis is
## labelled as the t of each fit and the legend names the three tables.

fcg <- read.csv(file.path(s2, "TableS3_FCG_sciRNAseq_as_run.csv"))
fcg <- fcg[fcg$ID == GENE, , drop = FALSE]
if (nrow(fcg) != 1L) stop("expected one Pnpla3 row in Table S3")

hrt <- read.csv(file.path(s2, "TableS10a_hormone_replacement_hepatocyte_genes.csv"))
hrt <- hrt[hrt$gene == GENE, ]
hrt_t <- function(con) {
  r <- hrt[hrt$contrast == con, ]
  if (nrow(r) != 1L) stop(sprintf("expected one %s / %s row in Table S10a", GENE, con))
  r$t
}

reg <- data.frame(
  contrast = c("Gonadal sex, adult", "Chromosomal sex", "Gonadal sex, P14",
               "Gonadectomy, male", "Gonadectomy, female",
               "Testosterone in females", "Oestradiol in males"),
  t = c(fcg$`Testes.vs.Ovaries_tval_Hepatocytes`,
        fcg$`XY.vs.XX_tval_Hepatocytes`,
        one(file.path(s2, "TableS9_p14_gonad_dependent_sex_bias.csv"), "gene", "p14_t"),
        -one(file.path(s2, "TableS4_GDX_sciRNAseq.csv"), "ID", "testes_gonadosectomy"),
        one(file.path(s2, "TableS4_GDX_sciRNAseq.csv"), "ID", "ova_gonadosectomy"),
        hrt_t("f_testo_vs_veh"), -hrt_t("m_e2_vs_veh")),
  stringsAsFactors = FALSE)
reg$contrast <- factor(reg$contrast, levels = rev(reg$contrast))
## One direction for all seven rows (James, 20 December 2026). Each contrast is drawn
## as the more-male condition minus the more-female one, so that a negative t always
## means less Pnpla3 in the more-male condition and the colour can carry the sex:
##   gonadal and chromosomal sex and P14 are already male minus female;
##   the male gonadectomy arm is negated, to intact minus castrated;
##   the female gonadectomy arm is kept as gonadectomised minus intact (losing ovaries
##     is the more-male condition), which is why it points the other way - both gonads
##     lower Pnpla3, and that cannot be made to agree on a male-female axis;
##   testosterone in females is already treated minus vehicle;
##   oestradiol in males is negated, to vehicle minus oestradiol.
## Two rows (P14 and the female gonadectomy) therefore run against the adult gonadal
## contrast, and the panel shows that rather than hiding it.
## Red is the female side and blue the male side, as everywhere else in the paper; the
## chromosomal contrast is null (|t| < 2) and stays grey so that it does not read as a
## weak effect in one direction.
reg$direction <- ifelse(abs(reg$t) < 2, "null", ifelse(reg$t > 0, "male", "female"))
write.csv(reg, file.path(out_tab, "pnpla3_regulation_contrasts.csv"), row.names = FALSE)

p_a <- ggplot(reg, aes(t, contrast)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey50") +
  geom_segment(aes(xend = 0, yend = contrast, colour = direction), linewidth = 0.35) +
  geom_point(aes(colour = direction), shape = 16, size = 1.5) +
  scale_colour_manual(values = c(male = MALE, female = FEMALE, null = "grey70"), guide = "none") +
  scale_x_continuous(limits = c(-5.2, 5.2), breaks = seq(-4, 4, 2),
                     labels = msp_sparse_labels(c(-4, 0, 4))) +
  labs(x = "Hepatocyte sex effect (t)", y = NULL) +
  msp_theme() +
  theme(axis.text.y = element_text(size = 6.5), plot.margin = margin(2, 3, 2, 2, "mm"))

manuscript_panel_graphics(p_a, file.path(panel_main, "Figure3A"), 58, 50)

## ---- 5K: periportal, and the sex difference lives there --------------------
##
## Table S10 gives contrasts, not group means, so the four zone x sex cells are
## reconstructed from three of them with central-ovaries as the reference. The
## fourth contrast (portal testes vs portal ovaries) is not used to build the
## cells; it is recomputed from them as a check, and must match the saved value.

z <- read.csv(file.path(s5, "TableS10_zonation_differential_results.csv"))
z <- z[z$gene == GENE, ]
get <- function(con) {
  r <- z[z$contrast == con, ]
  if (nrow(r) != 1L) stop(sprintf("expected one %s / %s row", GENE, con))
  r
}
pp_ova  <- get("portalova_vs_centralova")
pc_sex  <- get("centraltestes_vs_centralova")
pp_test <- get("portaltestes_vs_centraltestes")
pp_sex  <- get("portaltestes_vs_portalova")

cells <- data.frame(
  zone = factor(c("Pericentral", "Periportal", "Pericentral", "Periportal"),
                levels = c("Pericentral", "Periportal")),
  sex  = factor(c("Gonadal female", "Gonadal female", "Gonadal male", "Gonadal male"),
                levels = c("Gonadal female", "Gonadal male")),
  logFC = c(0, pp_ova$logFC, pc_sex$logFC, pc_sex$logFC + pp_test$logFC))

check <- (cells$logFC[4] - cells$logFC[2]) - pp_sex$logFC
if (abs(check) > 1e-8) stop("zone x sex cells do not reproduce the saved periportal sex contrast")
write.csv(cells, file.path(out_tab, "pnpla3_zone_by_sex_cells.csv"), row.names = FALSE)
write.csv(z[, c("gene", "contrast", "logFC", "t", "P.Value", "adj.P.Val")],
          file.path(out_tab, "pnpla3_zonation_contrasts.csv"), row.names = FALSE)

lab <- function(fdr) if (fdr < 1e-4) sprintf("FDR %.0e", fdr) else sprintf("FDR %.3g", fdr)
gap <- data.frame(zone = c("Pericentral", "Periportal"),
                  y = c(mean(cells$logFC[c(1, 3)]), mean(cells$logFC[c(2, 4)])),
                  label = c(lab(pc_sex$adj.P.Val), lab(pp_sex$adj.P.Val)))

p_b <- ggplot(cells, aes(zone, logFC, colour = sex, group = sex)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey50") +
  geom_line(linewidth = 0.4) +
  geom_point(shape = 16, size = 1.6) +
  geom_text(data = gap, aes(zone, y, label = label), inherit.aes = FALSE,
            size = msp_fs, family = manuscript_panel_font, hjust = c(-0.12, 1.12),
            colour = "grey25") +
  annotate("text", x = c(1.5, 1.5), y = c(1.52, 1.22), label = c("gonadal female", "gonadal male"),
           colour = c(FEMALE, MALE), size = msp_fs, family = manuscript_panel_font) +
  scale_colour_manual(values = c("Gonadal female" = FEMALE, "Gonadal male" = MALE), guide = "none") +
  scale_y_continuous(limits = c(-0.75, 1.75), breaks = c(-0.5, 0, 0.5, 1, 1.5),
                     labels = msp_sparse_labels(c(-0.5, 0, 1.5))) +
  labs(x = NULL, y = "Pnpla3 (log2, relative to\npericentral gonadal female)") +
  msp_theme() +
  theme(plot.margin = margin(2, 2, 2, 2, "mm"))

manuscript_panel_graphics(p_b, file.path(panel_zone, "Figure5K"), 58, 48)

cat(sprintf("Figure 3A: gonadal t %.2f, chromosomal t %.2f, P14 t %.2f, gdx male %.2f, female %.2f\n",
            reg$t[1], reg$t[2], reg$t[3], reg$t[4], reg$t[5]))
cat(sprintf("Figure 5K: portal-central ovaries %.2f (FDR %.2g), testes %.2f (FDR %.2g); ",
            pp_ova$logFC, pp_ova$adj.P.Val, pp_test$logFC, pp_test$adj.P.Val))
cat(sprintf("sex gap PC %.2f (FDR %.2g), PP %.2f (FDR %.2g)\n",
            pc_sex$logFC, pc_sex$adj.P.Val, pp_sex$logFC, pp_sex$adj.P.Val))
