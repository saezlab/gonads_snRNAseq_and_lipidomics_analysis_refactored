### Pnpla3, the field's obvious candidate (Figure 3A, Figure 5K) ###
#
# Added 20 December 2026. Why this script exists: PNPLA3 is the top human
# steatosis risk gene and the human disease is sex-dimorphic, so a liver sex-
# dimorphism paper that never mentions it leaves the reader's first question
# unanswered. Figure 3 therefore opens with it (James, 20 December 2026: "consider
# adding a 4th block, first: Pnpla3 as the most obvious candidate in the field").
#
#   3A  Pnpla3's hepatocyte sex bias is GONADAL: higher in gonadal females, raised
#       by gonadectomy in both sexes, unmoved by testosterone add-back and raised
#       further by estradiol. Mice are drawn as points (James, 20 December 2026).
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
# Nothing is refitted. Every statistic printed on a panel comes from a saved fit:
#   ttop_full_long.csv                            the FCG fit behind Table S3 (p values)
#   TableS3_FCG_sciRNAseq_as_run.csv              gonadal and chromosomal sex, per cell type
#   TableS10a_hormone_replacement_hepatocyte_genes.csv  gonadectomy and hormone add-back
#   TableS10_zonation_differential_results.csv    zone, sex, and zone-within-sex contrasts
# 3A also reads two cohort pseudobulk objects for the per-mouse points; they are too
# large to track and stay in misc/data, as for the figure scripts:
#   fcg_sci/fcg_pseudobulks.rds                   43 FCG mice
#   gdx_sci/hormone_arms/gdx_pseudobulks_8group.rds  38 csb177 mice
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

## ---- 3A: Pnpla3 expression in the mice themselves --------------------------
##
## Rewritten 20 December 2026 (James: "i want to show biological replicates as
## points, and i dont want to show so many datasets. drop the chromosomal sex and
## P14"). The panel was a forest of seven limma t statistics from four fits; it is
## now five two-group comparisons drawn from the mice, from two cohorts only:
##   Gonadal sex   FCG hepatocyte pseudobulks, 43 mice (fcg_sci/fcg_pseudobulks.rds)
##   the other four  the 38-mouse hormone replacement cohort csb177
##                   (gdx_sci/hormone_arms/gdx_pseudobulks_8group.rds): sham against
##                   gonadectomised in each sex, and testosterone or estradiol
##                   add-back against vehicle in gonadectomised males.
## Points are mice (log2-free: CPM of the hepatocyte pseudobulk, scaled to the
## largest mouse of its own cohort so the two cohorts share one axis). The p values
## printed on the panel are the SAVED fits, not new ones computed here: the FCG p
## comes from the limma fit behind Table S3 (ttop_full_long.csv) and the four csb177
## p values from Table S10a. Nothing is refitted, so the panel cannot drift from the
## tables.
##
## Red and blue are the sex of the animal, as everywhere else in the paper. The two
## gonadectomy facets are therefore a block of one colour each: what changes inside
## them is the gonad, not the sex.

suppressPackageStartupMessages({
  library(SeuratObject)
})

## Cohort pseudobulk objects are too large to track; they stay in misc/data, like
## the objects the figure scripts read (scripts/figures/README.md). Everything this
## panel asserts is written back into the repository as source data below.
local_rds <- function(...) {
  path <- fcgl_path(file.path("fcgl_paper", ...))
  if (!file.exists(path)) {
    stop(sprintf("missing cohort object: %s\n  set FCGL_ROOT if it lives elsewhere", path), call. = FALSE)
  }
  path
}

hepatocyte_cpm <- function(path, gene) {
  object <- readRDS(path)
  meta <- object@meta.data[object@meta.data$cell_type == "Hepatocytes", , drop = FALSE]
  counts <- as.matrix(SeuratObject::LayerData(object, assay = "RNA", layer = "counts"))[, rownames(meta), drop = FALSE]
  rm(object)
  if (!gene %in% rownames(counts)) stop(sprintf("%s is not in %s", gene, basename(path)))
  stopifnot(all(colSums(counts) > 0))
  data.frame(sample = meta$sample_name, group = gsub("-", "_", meta$group %||% NA_character_),
             gonad = meta$gonadal_type %||% NA_character_,
             cpm = 1e6 * counts[gene, ] / colSums(counts), row.names = NULL, stringsAsFactors = FALSE)
}
`%||%` <- function(x, y) if (is.null(x)) y else x

fcg_cpm <- hepatocyte_cpm(local_rds("fcg_sci", "fcg_pseudobulks.rds"), GENE)
hrt_cpm <- hepatocyte_cpm(local_rds("gdx_sci", "hormone_arms", "gdx_pseudobulks_8group.rds"), GENE)
stopifnot(nrow(fcg_cpm) == 43L, nrow(hrt_cpm) == 38L,
          setequal(fcg_cpm$gonad, c("Ovaries", "Testes")))
stopifnot(identical(as.integer(table(factor(hrt_cpm$group,
            levels = c("f_g_e", "f_g_t", "f_g_v", "f_s_v", "m_g_e", "m_g_t", "m_g_v", "m_s_v")))),
          c(6L, 6L, 5L, 6L, 3L, 4L, 4L, 4L)))

## Facets: one per comparison, two boxes each. The gonadectomised male vehicle group
## is the reference of three of them and so appears three times; it is labelled the
## same way each time.
## Stacked vertically, one comparison per row (James, 20 December 2026: "i like the
## new 3A... can you pls make it vertical instead of horizontal").
## Facet keys are unique; the strips they print are not quite, because the two
## gonadectomy facets are the same experiment in the two sexes.
FACETS <- c("Gonadal sex", "Gonadectomy, female", "Gonadectomy, male",
            "Testosterone", "Estradiol")
## The strips carry the sex, because the boxes no longer do: every box is red.
STRIPS <- stats::setNames(c("Gonadal sex", "Gonadectomy \u2640", "Gonadectomy \u2642",
                            "Testosterone \u2642", "Estradiol \u2642"), FACETS)
pick <- function(cohort, keys, labels, facet, sex) {
  rows <- do.call(rbind, Map(function(key, label) {
    d <- cohort[cohort$key == key, , drop = FALSE]
    if (!nrow(d)) stop(sprintf("no mice in group %s", key))
    d$group_label <- label
    d
  }, keys, labels))
  rows$facet <- facet
  rows$sex <- sex
  rows$group_label <- factor(rows$group_label, levels = labels)
  rows
}
fcg_cpm$key <- fcg_cpm$gonad
hrt_cpm$key <- hrt_cpm$group
fcg_cpm$cohort <- "FCG"
hrt_cpm$cohort <- "csb177"

points <- rbind(
  transform(pick(fcg_cpm, c("Ovaries", "Testes"), c("\u2640", "\u2642"), FACETS[1], NA), sex = NA),
  pick(hrt_cpm, c("f_s_v", "f_g_v"), c("Sham", "GDX"), FACETS[2], "Female"),
  pick(hrt_cpm, c("m_s_v", "m_g_v"), c("Sham", "GDX"), FACETS[3], "Male"),
  pick(hrt_cpm, c("m_g_v", "m_g_t"), c("GDX", "+T"), FACETS[4], "Male"),
  pick(hrt_cpm, c("m_g_v", "m_g_e"), c("GDX", "+E2"), FACETS[5], "Male"))
points$sex[is.na(points$sex)] <- ifelse(points$key[is.na(points$sex)] == "Ovaries", "Female", "Male")
points$facet <- factor(points$facet, levels = FACETS)
## Each cohort is scaled to the largest of the mice this panel draws, so that both
## cohorts use the whole axis. The hormone cohort also contains testosterone and
## estradiol arms in females, which this panel does not show and does not scale to.
shown <- !duplicated(points[, c("cohort", "sample")])
tops <- tapply(points$cpm[shown], points$cohort[shown], max)
points$scaled <- points$cpm / tops[points$cohort]

## The five p values, all read from saved fits.
fcg_fit <- read.csv(repo("results/current/02_gonadal_sex_and_hepatocyte_gene_expression",
                         "pseudobulk/ttop_full_long.csv"))
fcg_fit <- fcg_fit[fcg_fit$gene == GENE & fcg_fit$cell_type == "Hepatocytes" &
                     fcg_fit$contrast == "Testes vs Ovaries", ]
if (nrow(fcg_fit) != 1L) stop("expected one Pnpla3 hepatocyte row for Testes vs Ovaries")
## ttop_full_long.csv carries the p value; Table S3 carries the t of the same fit.
fcg_s3 <- read.csv(file.path(s2, "TableS3_FCG_sciRNAseq_as_run.csv"), check.names = TRUE)
fcg_s3 <- fcg_s3[fcg_s3$ID == GENE, , drop = FALSE]
if (nrow(fcg_s3) != 1L) stop("expected one Pnpla3 row in Table S3")

hrt <- read.csv(file.path(s2, "TableS10a_hormone_replacement_hepatocyte_genes.csv"))
hrt <- hrt[hrt$gene == GENE, ]
hrt_stat <- function(con, what) {
  r <- hrt[hrt$contrast == con, ]
  if (nrow(r) != 1L) stop(sprintf("expected one %s / %s row in Table S10a", GENE, con))
  r[[what]]
}

tests <- data.frame(
  facet = factor(FACETS, levels = FACETS),
  contrast = c("Testes vs Ovaries", "f_gdx_vs_sham", "m_gdx_vs_sham", "m_testo_vs_veh", "m_e2_vs_veh"),
  source = c("Table S3 fit (ttop_full_long.csv)", rep("Table S10a", 4L)),
  t = c(fcg_s3$`Testes.vs.Ovaries_tval_Hepatocytes`, hrt_stat("f_gdx_vs_sham", "t"), hrt_stat("m_gdx_vs_sham", "t"),
        hrt_stat("m_testo_vs_veh", "t"), hrt_stat("m_e2_vs_veh", "t")),
  p_value = c(fcg_fit$P.Value, hrt_stat("f_gdx_vs_sham", "P.Value"), hrt_stat("m_gdx_vs_sham", "P.Value"),
              hrt_stat("m_testo_vs_veh", "P.Value"), hrt_stat("m_e2_vs_veh", "P.Value")),
  stringsAsFactors = FALSE)
tests$label <- ifelse(tests$p_value < 0.001, msp_p_plotmath(tests$p_value),
                      sprintf('italic(p) == "%s"', formatC(tests$p_value, format = "f", digits = 2)))

write.csv(points[, c("facet", "group_label", "sample", "key", "cpm", "scaled", "sex")],
          file.path(out_tab, "pnpla3_per_mouse_expression.csv"), row.names = FALSE)
write.csv(tests[, c("facet", "contrast", "source", "t", "p_value")],
          file.path(out_tab, "pnpla3_regulation_contrasts.csv"), row.names = FALSE)

## Every box is red, and so is the gene name in the axis title: the colour says that
## Pnpla3 is a female-biased gene, not which sex each box came from (James, 20 December
## 2026: "make all bars red, because female biased gene... you can also bold and red the
## gene name in the axis title"). The sex of each group is in the strip and the labels.
p_a <- ggplot(points, aes(group_label, scaled)) +
  geom_boxplot(fill = FEMALE, width = 0.62, outlier.shape = NA, linewidth = 0.2, median.linewidth = 0.2) +
  geom_point(position = position_jitter(width = 0.08, height = 0, seed = 1L), shape = 16, size = 0.9) +
  msp_box_bracket(tests$facet, tests$label, y = 1.14, drop = 0.04,
                  size = if (any(tests$p_value < 0.001)) 6.2 else 7) +
  scale_y_continuous(breaks = c(0, 0.5, 1), labels = msp_sparse_labels(c(0, 1))) +
  coord_cartesian(ylim = c(0, 1.3), clip = "off") +
  facet_wrap(vars(facet), ncol = 1, scales = "free_x", strip.position = "right",
             labeller = as_labeller(STRIPS)) +
  labs(x = NULL, y = sprintf("<span style='color:%s'>***Pnpla3***</span> expression<br>(max-normalised)", FEMALE)) +
  msp_theme() + msp_markdown_titles("y") +
  theme(strip.background = element_blank(), strip.placement = "outside",
        strip.text.y.right = element_text(size = 6.5, angle = 0, hjust = 0,
                                          margin = margin(0, 0, 0, 1, "mm")),
        panel.spacing.y = grid::unit(1.2, "mm"))

manuscript_panel_graphics(p_a, file.path(panel_main, "Figure3A"), 54, 104)

cat(sprintf("Figure 3A: %d FCG mice and %d csb177 mice; p = %s\n", nrow(fcg_cpm), nrow(hrt_cpm),
            paste(sprintf("%s %.3g", FACETS, tests$p_value), collapse = ", ")))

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

cat(sprintf("Figure 5K: portal-central ovaries %.2f (FDR %.2g), testes %.2f (FDR %.2g); ",
            pp_ova$logFC, pp_ova$adj.P.Val, pp_test$logFC, pp_test$adj.P.Val))
cat(sprintf("sex gap PC %.2f (FDR %.2g), PP %.2f (FDR %.2g)\n",
            pc_sex$logFC, pc_sex$adj.P.Val, pp_sex$logFC, pp_sex$adj.P.Val))
