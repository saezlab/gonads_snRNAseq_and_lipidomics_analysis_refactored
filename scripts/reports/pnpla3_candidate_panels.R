### Pnpla3 the obvious candidate, the two chain-length enzymes, and Pnpla3 by zone ###
### (Figure S10A, Figure S10E, Figure S10D)                                        ###
#
# Added 20 December 2026. Why this script exists: PNPLA3 is the top human
# steatosis risk gene and the human disease is sex-dimorphic, so a liver sex-
# dimorphism paper that never mentions it leaves the reader's first question
# unanswered. Supplementary Figure S10 therefore opens with it (James, 20 December 2026:
# "consider adding a 4th block, first: Pnpla3 as the most obvious candidate in the field").
#
#   S10A  Pnpla3's hepatocyte sex bias is GONADAL: higher in gonadal females, raised
#         by gonadectomy in both sexes, unmoved by testosterone add-back and raised
#         further by estradiol. Mice are drawn as points (James, 20 December 2026).
#   S10E  The two chain-length enzymes carry their own gonadal sex bias in vivo:
#         Cers6 female-biased, Elovl1 male-biased, each in the direction of the end
#         of the N-acyl axis it makes.
#   S10D  Pnpla3 is periportal, and its sex bias is concentrated in that zone:
#         the portal-central gradient is steep in gonadal females and shallow in
#         gonadal males, so the sexes separate periportally and barely pericentrally.
#
# These panels spent the afternoon of 20 December 2026 on a main figure of their own and
# half an hour of that evening spread across Figures 3 and 5. James then reversed the
# split ("i have decided to not have this new Figure 3 on lipids after all. All the new
# content can go to the Supp"), so all four Pnpla3 panels are together in Figure S10,
# which is where a reader who asks the PNPLA3 question will look. Nothing they plot
# changed at any point; only their destination did.
#
# What this block does NOT claim, deliberately: that Pnpla3 explains the lipid
# phenotype. It does not. Total TG is not sex-biased at all, TG species track
# Pnpla3 less well than lipids in general, and both Pnpla3 heterozygous knockout arms are
# null - as the Basantani et al. 2011 (J Lipid Res 52:318-29) description of this
# allele predicts. This block is the regulation result that motivates looking
# elsewhere, which the rest of Figure S10 then does.
#
# Nothing is refitted. Every statistic printed on a panel comes from a saved fit:
#   ttop_full_long.csv                            the FCG fit behind Table S3 (p values)
#   TableS3_FCG_sciRNAseq_as_run.csv              gonadal and chromosomal sex, per cell type
#   TableS10a_hormone_replacement_hepatocyte_genes.csv  gonadectomy and hormone add-back
#   TableS10_zonation_differential_results.csv    zone, sex, and zone-within-sex contrasts
# S10A also reads cohort pseudobulks for the per-mouse points. The two objects are too
# large to track and stay in misc/data, as for the figure scripts; the vehicle counts are
# the tracked transport:
#   fcg_sci/fcg_pseudobulks.rds                   43 FCG mice
#   gdx_sci/hormone_arms/gdx_pseudobulks_8group.rds  38 csb177 mice (hormone pairs)
#   data/RNA/cell_type_counts/gdx_cell_types/     22 csb177 vehicle mice (the two
#                                                 sham-versus-GDX pairs, rule B)
#
# Run:
#   Rscript scripts/reports/pnpla3_candidate_panels.R
#
# Writes results/figure_panels/FigureS10/FigureS10A.pdf, FigureS10E.pdf and
# FigureS10D.pdf, and source tables to
# results/current/03_gonadal_sex_biased_regulatory_circuitry/pnpla3/tables/.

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
out_tab <- repo("results/current/03_gonadal_sex_biased_regulatory_circuitry", "pnpla3/tables")
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
panel_main <- repo("results/figure_panels/FigureS10")
panel_zone <- panel_main
for (d in c(panel_main, panel_zone)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
source(repo("scripts/reports/manuscript_panel_io.R"))   # msp_theme, manuscript_panel_graphics

MALE   <- "#4173d8"
FEMALE <- "#e54141"
msp_fs <- 7 / ggplot2::.pt                        # 7 pt in-panel labels

GENE <- "Pnpla3"
s2 <- repo("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables")
s5 <- repo("results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables")

one <- function(path, key, value) {
  x <- read.csv(path)
  r <- x[x[[key]] == GENE, , drop = FALSE]
  if (nrow(r) != 1L) stop(sprintf("expected one %s row in %s, got %d", GENE, basename(path), nrow(r)))
  r[[value]]
}

## ---- S10A: Pnpla3 expression in the mice themselves ------------------------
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

## One or more genes, so that an object this large is read once per cohort.
hepatocyte_cpm <- function(path, genes) {
  object <- readRDS(path)
  meta <- object@meta.data[object@meta.data$cell_type == "Hepatocytes", , drop = FALSE]
  counts <- as.matrix(SeuratObject::LayerData(object, assay = "RNA", layer = "counts"))[, rownames(meta), drop = FALSE]
  rm(object)
  missing <- setdiff(genes, rownames(counts))
  if (length(missing)) stop(sprintf("%s is not in %s", paste(missing, collapse = ", "), basename(path)))
  stopifnot(all(colSums(counts) > 0))
  do.call(rbind, lapply(genes, function(gene)
    data.frame(gene = gene, sample = meta$sample_name,
               group = gsub("-", "_", meta$group %||% NA_character_),
               gonad = meta$gonadal_type %||% NA_character_,
               cpm = 1e6 * counts[gene, ] / colSums(counts), row.names = NULL,
               stringsAsFactors = FALSE)))
}
`%||%` <- function(x, y) if (is.null(x)) y else x

## ENZYMES are for Figure S10E below; they ride on the same read of the FCG object.
ENZYMES <- c("Cers6", "Elovl1")
fcg_all <- hepatocyte_cpm(local_rds("fcg_sci", "fcg_pseudobulks.rds"), c(GENE, ENZYMES))
hrt_cpm <- hepatocyte_cpm(local_rds("gdx_sci", "hormone_arms", "gdx_pseudobulks_8group.rds"), GENE)
fcg_cpm <- fcg_all[fcg_all$gene == GENE, , drop = FALSE]
stopifnot(nrow(fcg_all) == 43L * 3L, nrow(fcg_cpm) == 43L, nrow(hrt_cpm) == 38L,
          setequal(fcg_cpm$gonad, c("Ovaries", "Testes")))
stopifnot(identical(as.integer(table(factor(hrt_cpm$group,
            levels = c("f_g_e", "f_g_t", "f_g_v", "f_s_v", "m_g_e", "m_g_t", "m_g_v", "m_s_v")))),
          c(6L, 6L, 5L, 6L, 3L, 4L, 4L, 4L)))

## Rule B (James, 24 December 2026; docs/handoffs/2026-12-24_csb177_deposit_scope.md):
## a sham-versus-gonadectomy comparison is between vehicle animals, for which no hormone
## was intended, so the three males whose cage-mates pulled out their pumps stay in. The
## two gonadectomy pairs therefore come from the 22-mouse VEHICLE cohort (6 sham, 5 GDX
## per sex) and not from the 38-mouse hormone object, which is missing those three. The
## counts are the tracked gdx_cell_types transport, i.e. the fit every other vehicle-only
## GDX number in the paper rests on; the testosterone and estradiol pairs, which are
## hormone comparisons, keep the 38-mouse object.
source(repo("scripts/core/cell_type_counts.R"))
veh_src <- local({
  owd <- setwd(FCGL_REPO); on.exit(setwd(owd), add = TRUE)
  ctc_read("gdx_cell_types")
})
veh_keep <- veh_src$profiles$cell_type == "Hepatocytes"
veh_counts <- veh_src$counts[, veh_keep, drop = FALSE]
veh_cpm <- data.frame(gene = GENE, sample = gsub("-", "_", veh_src$profiles$sample_name[veh_keep]),
                      group = gsub("-", "_", veh_src$profiles$group[veh_keep]), gonad = NA_character_,
                      cpm = 1e6 * veh_counts[GENE, ] / colSums(veh_counts),
                      row.names = NULL, stringsAsFactors = FALSE)
stopifnot(nrow(veh_cpm) == 22L, identical(as.integer(table(factor(veh_cpm$group,
            levels = c("f_g_v", "f_s_v", "m_g_v", "m_s_v")))), c(5L, 6L, 5L, 6L)))

## Facets: one per comparison, two boxes each. The gonadectomised male vehicle group
## is the reference of three of them and so appears three times; it is labelled the
## same way each time.
## One plot, not five: the five comparisons run down the left axis and each is a pair
## of horizontal boxes (James, 20 December 2026: "i dont want 5 separate plots. i want
## one plot, with 5 groups along the left axis. basically the previous version
## rotation"). The group of each box is its own axis tick; the comparison it belongs to
## is written outside the axis, against the middle of the pair.
FACETS <- c("Gonadal sex", "Gonadectomy, female", "Gonadectomy, male",
            "Testosterone", "Estradiol")
## Printed beside each pair. The sex rides here, because every box is red.
STRIPS <- stats::setNames(c("Gonadal sex", "Gonadectomy \u2640", "Gonadectomy \u2642",
                            "Testosterone \u2642", "Estradiol \u2642"), FACETS)
## Short forms for the two facets the panel draws: a strip has one facet's width to fit in,
## so "Gonadectomy, male" is carried by the strip's sex symbol and the ticks stay Sham/GDX.
PANEL_STRIPS <- c("Gonadal sex", "Gonadectomy \u2642")
pick <- function(cohort, keys, labels, facet, sex) {
  rows <- do.call(rbind, Map(function(key, label, member) {
    d <- cohort[cohort$key == key, , drop = FALSE]
    if (!nrow(d)) stop(sprintf("no mice in group %s", key))
    d$group_label <- label
    ## First or second box of this pair. It has to be recorded here: rbind pools the
    ## factor levels of all five pairs, so the level number is not the position.
    d$member <- member
    d
  }, keys, labels, seq_along(labels)))
  rows$facet <- facet
  rows$sex <- sex
  rows$group_label <- factor(rows$group_label, levels = labels)
  rows
}
fcg_cpm$key <- fcg_cpm$gonad
hrt_cpm$key <- hrt_cpm$group
veh_cpm$key <- veh_cpm$group
fcg_cpm$cohort <- "FCG"
hrt_cpm$cohort <- "csb177"
## The same mice, scored in the earlier alignment of the cohort; it carries its own
## maximum, so it is a cohort of its own for the max-normalisation below.
veh_cpm$cohort <- "csb177 vehicle"

points <- rbind(
  transform(pick(fcg_cpm, c("Ovaries", "Testes"), c("\u2640", "\u2642"), FACETS[1], NA), sex = NA),
  pick(veh_cpm, c("f_s_v", "f_g_v"), c("Sham", "GDX"), FACETS[2], "Female"),
  pick(veh_cpm, c("m_s_v", "m_g_v"), c("Sham", "GDX"), FACETS[3], "Male"),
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
  source = c("Table S3 fit (ttop_full_long.csv)",
             sprintf("Table S10a (%s)", c(hrt_stat("f_gdx_vs_sham", "fit"), hrt_stat("m_gdx_vs_sham", "fit"),
                                          hrt_stat("m_testo_vs_veh", "fit"), hrt_stat("m_e2_vs_veh", "fit")))),
  t = c(fcg_s3$`Testes.vs.Ovaries_tval_Hepatocytes`, hrt_stat("f_gdx_vs_sham", "t"), hrt_stat("m_gdx_vs_sham", "t"),
        hrt_stat("m_testo_vs_veh", "t"), hrt_stat("m_e2_vs_veh", "t")),
  p_value = c(fcg_fit$P.Value, hrt_stat("f_gdx_vs_sham", "P.Value"), hrt_stat("m_gdx_vs_sham", "P.Value"),
              hrt_stat("m_testo_vs_veh", "P.Value"), hrt_stat("m_e2_vs_veh", "P.Value")),
  stringsAsFactors = FALSE)
## One formatter, the shared one: a two-decimal fallback printed "p = 0.00" for the
## rule-B male gonadectomy p of 0.0026 (24 December 2026). msp_p_plotmath() writes two
## significant figures above 0.001 and plain exponent notation below it, on one baseline.
tests$label <- msp_p_plotmath(tests$p_value)

## Both tables keep all five comparisons; `in_figure` marks the two the panel draws.
points$in_figure <- points$facet %in% c(FACETS[1], FACETS[3])
tests$in_figure <- tests$facet %in% c(FACETS[1], FACETS[3])
write.csv(points[, c("facet", "group_label", "sample", "key", "cpm", "scaled", "sex", "in_figure")],
          file.path(out_tab, "pnpla3_per_mouse_expression.csv"), row.names = FALSE)
write.csv(tests[, c("facet", "contrast", "source", "t", "p_value", "in_figure")],
          file.path(out_tab, "pnpla3_regulation_contrasts.csv"), row.names = FALSE)

## ---- what the panel draws ---------------------------------------------------
##
## James, 20 December 2026: "i want B to show just gonadal male vs gonadal female, male
## sham vs gdx and be formatted as in 4D". Two of the five comparisons are drawn, in the
## geometry of Figure 4E: two boxes per facet with the groups on the x axis, the p value
## bracketed above them, and the facet named under the axis. This supersedes the portrait
## layout of an hour earlier ("rotate B ... groups down the left"), which held all five.
## The other three comparisons are not lost: they stay in both source tables, flagged
## `in_figure`, so the gonadectomy-in-females, testosterone and estradiol numbers the text
## and Table S10a use are still written from this script.
SHOWN <- c(FACETS[1], FACETS[3])
points$in_figure <- points$facet %in% SHOWN
tests$in_figure <- tests$facet %in% SHOWN

panel <- points[points$in_figure, , drop = FALSE]
panel$facet <- factor(PANEL_STRIPS[match(as.character(panel$facet), SHOWN)], levels = PANEL_STRIPS)
panel$group_label <- droplevels(panel$group_label)
## As in Figure 4E, each facet is scaled to its own largest mouse rather than to its cohort:
## with one comparison per cohort the two are the same thing for gonadal sex, and for the
## gonadectomy pair it is the eight males of that comparison.
panel$scaled <- stats::ave(panel$cpm, panel$facet, FUN = function(x) x / max(x))
panel_tests <- tests[tests$in_figure, , drop = FALSE]
panel_tests$facet <- factor(PANEL_STRIPS[match(as.character(panel_tests$facet), SHOWN)],
                            levels = PANEL_STRIPS)
stopifnot(nrow(panel_tests) == 2L, !anyNA(panel$facet), !anyNA(panel_tests$facet))

## The bracket and its p value are drawn here rather than with msp_box_bracket(), because
## the p value is turned on its side (James, 20 December 2026: "rotate the pvalues so they
## are vertical, then shrink the x axis"). Upright, "p = 7.5 x 10^-4" is wider than the
## facet it belongs to and sets the width of the whole panel; vertical it costs headroom
## instead, which is cheaper here. msp_box_bracket() still draws every other boxed panel.
BR_Y <- 1.16
bracket <- data.frame(facet = rep(panel_tests$facet, each = 4L),
                      x = rep(c(1, 1, 2, 2), nrow(panel_tests)),
                      y = rep(BR_Y + c(-0.05, 0, 0, -0.05), nrow(panel_tests)))
p_labels <- data.frame(facet = panel_tests$facet, x = 1.5, y = BR_Y + 0.06,
                       label = panel_tests$label)

## The boxes are red, and so is the gene name in the axis title: the colour says that
## Pnpla3 is a female-biased gene, not which sex each box came from (James, 20 December
## 2026: "make all bars red, because female biased gene... you can also bold and red the
## gene name in the axis title").
p_a <- ggplot(panel, aes(group_label, scaled)) +
  geom_boxplot(fill = FEMALE, width = 0.62, outlier.shape = NA, linewidth = 0.2,
               median.linewidth = 0.2) +
  geom_point(position = position_jitter(width = 0.08, height = 0, seed = 1L),
             shape = 16, size = 1) +
  geom_path(data = bracket, aes(x, y, group = facet), inherit.aes = FALSE, linewidth = 0.2) +
  geom_text(data = p_labels, aes(x, y, label = label), inherit.aes = FALSE, parse = TRUE,
            angle = 90, hjust = 0, family = manuscript_panel_font, size = 7,
            size.unit = "pt") +
  scale_y_continuous(breaks = c(0, 0.5, 1), labels = msp_sparse_labels(c(0, 1))) +
  coord_cartesian(ylim = c(0, 1.95), clip = "off") +
  facet_wrap(vars(facet), nrow = 1, scales = "free_x", strip.position = "bottom") +
  labs(x = NULL, y = sprintf("<span style='color:%s'>***Pnpla3***</span> expression<br>(max-normalised)", FEMALE)) +
  msp_theme() + msp_markdown_titles("y") +
  theme(axis.text.x = element_text(size = 7),
        strip.background = element_blank(), strip.placement = "outside",
        strip.text = element_text(size = 7, margin = margin(0.5, 0, 0, 0, "mm")),
        panel.spacing.x = unit(1.5, "mm"))

## Figure 4E's geometry, but narrower and taller than 3E's 44 x 42 mm: the x axis holds
## two pairs of boxes in as little width as they need, and the height carries the upright
## p values.
manuscript_panel_graphics(p_a, file.path(panel_main, "FigureS10A"), 50, 58)

cat(sprintf("Figure S10A: %d FCG mice, %d csb177 vehicle mice (rule B) and %d csb177 hormone mice; p = %s\n",
            nrow(fcg_cpm), nrow(veh_cpm), nrow(hrt_cpm),
            paste(sprintf("%s %.3g", FACETS, tests$p_value), collapse = ", ")))

## ---- S10E: the two chain-length enzymes are themselves sex-biased in vivo ---
##
## Added 20 December 2026 (James: "i need a 4th panel for the middle row of fig 3").
## The middle row is the enzyme block - the siRNA design, how deep the knockdowns went
## and what each one does to the chain axis - and its premise was only ever in the text:
## the enzyme at each end of the N-acyl axis carries the sex bias of the end it makes.
## This panel puts that premise in the figure, in the same mice as S10A and in the geometry
## of Figure 4E, the knockdown-efficiency panel of the main Cyp figure it is built to echo.
##
## Red and blue are the sex of the animal, which is what they mean everywhere in this
## paper; the gene name above each pair is coloured by that gene's own direction, as it
## is in Figure 3F and in the legend of Figure 3E.
##
## Nothing is refitted: the p values are the saved FCG hepatocyte fit (ttop_full_long.csv,
## the fit behind Table S3), the same source as S10A's gonadal p value.
## One home for these two tables: the in_vitro_validation folder that
## docs/manuscript_index.json cites (23 December 2026; the second, identical copy
## directly under the section folder was removed).
enz_tab <- repo("results/current/03_gonadal_sex_biased_regulatory_circuitry",
                "in_vitro_validation/chain_specificity/tables")
dir.create(enz_tab, recursive = TRUE, showWarnings = FALSE)

enz <- fcg_all[fcg_all$gene %in% ENZYMES, , drop = FALSE]
enz$facet <- factor(enz$gene, levels = ENZYMES)
enz$sex <- ifelse(enz$gonad == "Ovaries", "Female", "Male")
enz$group_label <- factor(ifelse(enz$sex == "Female", "\u2640", "\u2642"),
                          levels = c("\u2640", "\u2642"))
## Each gene is scaled to its own largest mouse, as S10A and Figure 4E scale each facet.
enz$scaled <- stats::ave(enz$cpm, enz$facet, FUN = function(x) x / max(x))
stopifnot(nrow(enz) == 86L, all(table(enz$facet, enz$group_label) == c(21L, 21L, 22L, 22L)))

enz_fit <- read.csv(repo("results/current/02_gonadal_sex_and_hepatocyte_gene_expression",
                         "pseudobulk/ttop_full_long.csv"))
enz_fit <- enz_fit[enz_fit$gene %in% ENZYMES & enz_fit$cell_type == "Hepatocytes" &
                     enz_fit$contrast == "Testes vs Ovaries", ]
if (nrow(enz_fit) != 2L) stop("expected one hepatocyte gonadal row per enzyme")
enz_tests <- data.frame(facet = factor(ENZYMES, levels = ENZYMES),
                        contrast = "Testes vs Ovaries",
                        source = "Table S3 fit (ttop_full_long.csv)",
                        logFC = enz_fit$logFC[match(ENZYMES, enz_fit$gene)],
                        p_value = enz_fit$P.Value[match(ENZYMES, enz_fit$gene)],
                        stringsAsFactors = FALSE)
enz_tests$label <- ifelse(enz_tests$p_value < 0.001, msp_p_plotmath(enz_tests$p_value),
                          sprintf('italic(p) == "%s"', formatC(enz_tests$p_value, format = "f", digits = 2)))
## The direction the colour of the gene name stands for; negative logFC is female-biased
## because the contrast is testes against ovaries.
enz_tests$colour <- ifelse(enz_tests$logFC < 0, FEMALE, MALE)

write.csv(enz[, c("gene", "sample", "gonad", "sex", "cpm", "scaled")],
          file.path(enz_tab, "enzyme_sex_bias_per_mouse.csv"), row.names = FALSE)
write.csv(enz_tests[, c("facet", "contrast", "source", "logFC", "p_value")],
          file.path(enz_tab, "enzyme_sex_bias_contrasts.csv"), row.names = FALSE)

enz_strips <- stats::setNames(sprintf("<span style='color:%s'>***%s***</span>",
                                      enz_tests$colour, ENZYMES), ENZYMES)
enz$facet_label <- factor(enz_strips[as.character(enz$facet)], levels = unname(enz_strips))
enz_tests$facet_label <- factor(enz_strips[as.character(enz_tests$facet)], levels = unname(enz_strips))

BR_E <- 1.16
enz_bracket <- data.frame(facet_label = rep(enz_tests$facet_label, each = 4L),
                          x = rep(c(1, 1, 2, 2), nrow(enz_tests)),
                          y = rep(BR_E + c(-0.05, 0, 0, -0.05), nrow(enz_tests)))
enz_labels <- data.frame(facet_label = enz_tests$facet_label, x = 1.5, y = BR_E + 0.06,
                         label = enz_tests$label)

p_e <- ggplot(enz, aes(group_label, scaled, fill = sex)) +
  geom_boxplot(width = 0.62, outlier.shape = NA, linewidth = 0.2, median.linewidth = 0.2) +
  geom_point(position = position_jitter(width = 0.08, height = 0, seed = 1L),
             shape = 16, size = 1) +
  geom_path(data = enz_bracket, aes(x, y, group = facet_label), inherit.aes = FALSE,
            linewidth = 0.2) +
  ## Vertical, as in S10A: upright these p values are wider than the facets they belong to.
  geom_text(data = enz_labels, aes(x, y, label = label), inherit.aes = FALSE, parse = TRUE,
            angle = 90, hjust = 0, family = manuscript_panel_font, size = 7,
            size.unit = "pt") +
  scale_fill_manual(values = c(Female = FEMALE, Male = MALE), guide = "none") +
  scale_y_continuous(breaks = c(0, 0.5, 1), labels = msp_sparse_labels(c(0, 1))) +
  coord_cartesian(ylim = c(0, 1.95), clip = "off") +
  facet_wrap(vars(facet_label), nrow = 1, strip.position = "bottom") +
  labs(x = NULL, y = "Hepatocyte expression<br>(max-normalised)") +
  msp_theme() + msp_markdown_titles("y") +
  theme(axis.text.x = element_text(size = 7),
        strip.background = element_blank(), strip.placement = "outside",
        strip.text = ggtext::element_markdown(size = 7, margin = margin(0.5, 0, 0, 0, "mm")),
        panel.spacing.x = unit(1.5, "mm"))

manuscript_panel_graphics(p_e, file.path(panel_main, "FigureS10E"), 50, 58)

cat(sprintf("Figure S10E: Cers6 logFC %.2f (p = %.2g), Elovl1 logFC %.2f (p = %.2g), %d FCG mice each\n",
            enz_tests$logFC[1], enz_tests$p_value[1], enz_tests$logFC[2], enz_tests$p_value[2],
            sum(enz$facet == ENZYMES[1])))

## ---- S10D: periportal, and the sex difference lives there ------------------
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

manuscript_panel_graphics(p_b, file.path(panel_zone, "FigureS10D"), 58, 48)

cat(sprintf("Figure S10D: portal-central ovaries %.2f (FDR %.2g), testes %.2f (FDR %.2g); ",
            pp_ova$logFC, pp_ova$adj.P.Val, pp_test$logFC, pp_test$adj.P.Val))
cat(sprintf("sex gap PC %.2f (FDR %.2g), PP %.2f (FDR %.2g)\n",
            pc_sex$logFC, pc_sex$adj.P.Val, pp_sex$logFC, pp_sex$adj.P.Val))
