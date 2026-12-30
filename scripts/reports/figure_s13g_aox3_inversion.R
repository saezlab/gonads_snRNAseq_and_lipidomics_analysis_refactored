# Figure S13G: Aox3's zonation inverts between the sexes in every cohort that can test it.
#
#   Rscript scripts/reports/figure_s13g_aox3_inversion.R                 # to results/figure_panels/FigureS13/
#   Rscript scripts/reports/figure_s13g_aox3_inversion.R --output=DIR    # to a scratch directory
#
# James, 29 December 2026, with the new Aox3 panel (Figure 5E): "and then a Supp one showing the full inversion evidence
# across cohorts". Each row is one analysis; the two points are its zonation estimate in each gonadal sex,
# periportal minus pericentral, so an inversion is a row whose two points lie on opposite sides of zero.
#
# AOX1 IS THE CONTROL AND IS DRAWN UNDER EVERY ROW THAT HAS IT. It is pericentral in BOTH sexes (FCG t
# -15.78 female, -13.90 male, interaction 1.57, adjusted p 0.39), so its two points stay on one side of
# zero wherever Aox3's cross. It is not on the 100-gene Xenium panel, so that row has Aox3 only.
#
# WHAT THE PANEL MAY NOT BE READ AS SAYING. Aox3 is not one of the 173 sex-polarised zonation genes: 71 of
# those have opposite signs in the two sexes but none reaches |t| > 4 in both, so they are genes zonated in
# ONE sex, not inverted genes. Of 20,123 genes in Table S10 exactly four are zonated |t| > 4 in both sexes
# with opposite signs - Aox3 (-11.52 / +14.72, interaction 18.52), Spred1, Gstt3 and Eda - and Aox3's
# interaction statistic is more than twice the next one's. The legend must say inversion, not polarisation.
#
# UNITS. Four analyses report a log fold change and two report a t statistic, so the panel has two facets
# with their own x axes rather than one axis mixing them. Nothing is rescaled to make rows comparable.
#
# EIGHT COHORTS, IN THREE PLOTS. Six give a zonation estimate in each sex; the Pnpla3 knockout controls
# and the external young multiome give only the sex difference inside each zone, so they have their own
# plot and their own axis. ONE analysis is still not drawn and belongs in the legend: hormone
# replacement, which gives neither - its sham sex x zone interaction is -1.828 (adjusted p 1.7e-7) and
# -1.759 (3.4e-9) in the two fits, and male gonadectomy reverses it (+1.179 and +1.142).
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")

# The page. The width keeps the three panels of Figure S13's row 3 inside the 577.98 pt text block with
# room to spare: 168.2 + 17.01 + 168.2 + 17.01 + 196 = 566.42. At 205 pt the row cleared it by 2.56 pt,
# and a row that overflows is not scaled - the packer moves the last panel to a new row, which would add
# about 178 pt to a page that may not pass 946.45 (tests/test_supplementary_figure_pages.py).
# The height is 220 pt, not the 166.1 of Figures S13E and S13F, because the third plot came with the
# Pnpla3 cohort on 29 December 2026. Row 3 is then 228 pt tall rather than 166.1, and Figure S13's page
# goes from 818.6 to about 880 pt: inside the 930 pt build target and the 946.45 pt limit.
S13G_PAGE_PT <- c(width = 196.0, height = 220.0)
S13G_GENES <- c("Aox3", "Aox1")
S13G_SOURCES <- list(
  fcg = "results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS10_zonation_differential_results.csv",
  assignment = "results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS23_per_gene_t.csv",
  gdx = "results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_zonation/new_results.csv",
  sorted = file.path("results/current/04_pericentral_and_periportal_hepatocyte_bias/sorted_fractions",
    "nuclei_vs_sorted_cells/nuclei_vs_sorted_per_gene.csv"),
  xenium = file.path("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium",
    "xenium_manuscript_statistics.csv"),
  pnpla3 = file.path("results/current/04_pericentral_and_periportal_hepatocyte_bias/pnpla3_zonation",
    "sex_contrast_controls_by_zone.csv"),
  multiome = file.path("results/current/04_pericentral_and_periportal_hepatocyte_bias/external_validation",
    "ncb_young_multiome/ncb_young_sex_contrast_%s.csv"))

# The cohorts, top to bottom, with the facet each belongs to. The order is the order of the Results:
# the FCG atlas first, then the two spatial assays, then the two interventions' controls, then the
# robustness of the zone assignment itself.
S13G_ROWS <- c("FCG sci-RNA-seq", "Xenium", "Sorted hepatocytes", "Gonadectomy sham",
  "Zones, original", "Zones, alternate", "Pnpla3 controls", "Young multiome")
S13G_FACETS <- c("log fold change", "t statistic", "sex bias")
# Each plot's own x axis title. The third measures something else - the sex difference INSIDE each zone,
# which is all the last two cohorts can give - so it cannot share the zonation axis.
S13G_AXIS <- c("log fold change" = "**Zonation**, PP \u2212 PC (log fold change)",
  "t statistic" = "**Zonation**, PP \u2212 PC (t statistic)",
  "sex bias" = "**Sex bias**, male \u2212 female (log fold change)")
# The third plot is coloured by ZONE, and not in the paper's zonation blue and brown: its pericentral
# blue (#4169E1) is within a few per cent of the male blue (#4173d8) the two plots above use, so the two
# keys would read as one. These are the zone colours Figures S13C and S13D already print.
S13G_ZONE_COLOURS <- c(Pericentral = "#c25a80", Periportal = "#a67c10")

s13g_row <- function(cohort, gene, female, male, groups = c("Ovaries", "Testes")) {
  data.frame(cohort = cohort, gene = gene, sex = groups, value = c(female, male),
    stringsAsFactors = FALSE)
}

# SIGN CONVENTION: every value is PERIPORTAL MINUS PERICENTRAL, so negative is pericentral. The sorted
# table is the one that stores the opposite (its *_lfc columns are PC - PP: Aox1 reads +1.25 there where
# Table S10 reads -1.25), so it is flipped here, which the assertion on Aox1 below pins down.
s13g_values <- function(sources = S13G_SOURCES) {
  fcg <- utils::read.csv(sources$fcg)
  take <- function(d, contrast, gene, column = "logFC")
    d[[column]][d$gene == gene & d$contrast == contrast]
  assignment <- utils::read.csv(sources$assignment)
  gdx <- utils::read.csv(sources$gdx)
  gdx <- gdx[gdx$family == "simple_zonation", ]
  sorted <- utils::read.csv(sources$sorted)
  xenium <- utils::read.csv(sources$xenium)
  xen <- function(sex) {
    v <- xenium$value[xenium$statistic == sprintf("Aox3 portal vs central, %s", sex)]
    stopifnot("The Xenium within-sex statistic is not in xenium_manuscript_statistics.csv" = length(v) == 1L)
    as.numeric(v)
  }
  rows <- list()
  for (gene in S13G_GENES) {
    rows[[length(rows) + 1L]] <- s13g_row("FCG sci-RNA-seq", gene,
      take(fcg, "portalova_vs_centralova", gene), take(fcg, "portaltestes_vs_centraltestes", gene))
    rows[[length(rows) + 1L]] <- s13g_row("Sorted hepatocytes", gene,
      -sorted$sorted_female_lfc[sorted$gene == gene], -sorted$sorted_male_lfc[sorted$gene == gene])
    rows[[length(rows) + 1L]] <- s13g_row("Gonadectomy sham", gene,
      take(gdx, "zone_female_sham", gene, "effect"), take(gdx, "zone_male_sham", gene, "effect"))
    rows[[length(rows) + 1L]] <- s13g_row("Zones, original", gene,
      take(assignment, "zonation_Ovaries", gene, "t_original"),
      take(assignment, "zonation_Testes", gene, "t_original"))
    rows[[length(rows) + 1L]] <- s13g_row("Zones, alternate", gene,
      take(assignment, "zonation_Ovaries", gene, "t_alternate"),
      take(assignment, "zonation_Testes", gene, "t_alternate"))
  }
  rows[[length(rows) + 1L]] <- s13g_row("Xenium", "Aox3", xen("female"), xen("male"))
  # The last two cohorts measure the SEX DIFFERENCE INSIDE EACH ZONE, male minus female, which is not a
  # zonation estimate and goes in its own plot. In the Pnpla3 controls the inversion is carried by the
  # male periportal side alone - pericentral is flat (-0.135, p 0.55), periportal +1.599 (adjusted
  # 3.3e-5) - so the panel must not be read as a symmetric inversion in that cohort.
  pnpla3 <- utils::read.csv(sources$pnpla3)
  multiome <- lapply(c(pc = "pc", pp = "pp"), function(z) utils::read.csv(sprintf(sources$multiome, z)))
  zones <- c("Pericentral", "Periportal")
  for (gene in S13G_GENES) {
    rows[[length(rows) + 1L]] <- s13g_row("Pnpla3 controls", gene,
      pnpla3$logFC[pnpla3$gene == gene & pnpla3$contrast == "sex_pericentral"],
      pnpla3$logFC[pnpla3$gene == gene & pnpla3$contrast == "sex_periportal"], groups = zones)
    rows[[length(rows) + 1L]] <- s13g_row("Young multiome", gene,
      multiome$pc$logFC[multiome$pc$gene == gene], multiome$pp$logFC[multiome$pp$gene == gene],
      groups = zones)
  }
  d <- do.call(rbind, rows)
  d$facet <- factor(ifelse(d$cohort %in% c("Pnpla3 controls", "Young multiome"), S13G_FACETS[3L],
    ifelse(startsWith(d$cohort, "Zones"), S13G_FACETS[2L], S13G_FACETS[1L])), levels = S13G_FACETS)
  stopifnot(
    "A Figure S13G value is missing or not finite" = nrow(d) == 30L && all(is.finite(d$value)),
    # The published numbers, so that a change upstream fails here instead of being redrawn quietly.
    "Figure S13G: the FCG Aox3 pair is not -0.920 and +1.149" =
      isTRUE(all.equal(d$value[d$cohort == "FCG sci-RNA-seq" & d$gene == "Aox3"],
        c(-0.919793, 1.148650), tolerance = 1e-5)),
    "Figure S13G: the Xenium Aox3 pair is not -1.729 and +0.651" =
      isTRUE(all.equal(d$value[d$cohort == "Xenium"], c(-1.729, 0.651), tolerance = 1e-3)),
    "Figure S13G: the sorted Aox3 pair is not -0.192 and +0.641" =
      isTRUE(all.equal(d$value[d$cohort == "Sorted hepatocytes" & d$gene == "Aox3"],
        c(-0.192381, 0.640857), tolerance = 1e-5)),
    "Figure S13G: the gonadectomy sham Aox3 pair is not -1.233 and +0.934" =
      isTRUE(all.equal(d$value[d$cohort == "Gonadectomy sham" & d$gene == "Aox3"],
        c(-1.232950, 0.933964), tolerance = 1e-5)),
    "Figure S13G: the two zone assignments do not give Aox3 -14.70/+14.76 and -13.28/+14.60" =
      isTRUE(all.equal(d$value[d$cohort == "Zones, original" & d$gene == "Aox3"],
        c(-14.696209, 14.758119), tolerance = 1e-5)) &&
      isTRUE(all.equal(d$value[d$cohort == "Zones, alternate" & d$gene == "Aox3"],
        c(-13.277074, 14.600152), tolerance = 1e-5)),
    "Figure S13G: the Pnpla3 control pair is not -0.135 pericentral and +1.599 periportal" =
      isTRUE(all.equal(d$value[d$cohort == "Pnpla3 controls" & d$gene == "Aox3"],
        c(-0.135469, 1.598706), tolerance = 1e-5)),
    # The Pnpla3 interaction is the difference between those two, and the cohort's own table says so.
    "Figure S13G: the Pnpla3 sex x zone contrast is not the difference between its two zones" =
      isTRUE(all.equal(abs(diff(d$value[d$cohort == "Pnpla3 controls" & d$gene == "Aox3"])),
        abs(utils::read.csv(sources$pnpla3)$logFC[utils::read.csv(sources$pnpla3)$gene == "Aox3" &
          utils::read.csv(sources$pnpla3)$contrast == "sex_by_zone"]), tolerance = 1e-5)),
    "Figure S13G: the young multiome pair is not +0.900 pericentral and +2.369 periportal" =
      isTRUE(all.equal(d$value[d$cohort == "Young multiome" & d$gene == "Aox3"],
        c(0.899939, 2.369435), tolerance = 1e-5)),
    # The claim the panel makes, stated as a test rather than drawn and hoped for.
    "Figure S13G: Aox3 is not pericentral in females and periportal in males in every row drawn" =
      all(d$value[d$gene == "Aox3" & d$sex == "Ovaries"] < 0) &&
      all(d$value[d$gene == "Aox3" & d$sex == "Testes"] > 0),
    "Figure S13G: Aox1 is not pericentral in both sexes in every zonation row drawn" =
      all(d$value[d$gene == "Aox1" & d$facet != S13G_FACETS[3L]] < 0),
    # The two sex-bias cohorts: Aox3's male bias is bigger periportally, and Aox1's is not.
    "Figure S13G: the male bias of Aox3 is not periportal-weighted in both sex-bias cohorts" =
      all(vapply(c("Pnpla3 controls", "Young multiome"), function(cohort)
        diff(d$value[d$cohort == cohort & d$gene == "Aox3"]) > 1, logical(1L))),
    "Figure S13G: Aox1 is not flat between the zones in the two sex-bias cohorts" =
      all(abs(vapply(c("Pnpla3 controls", "Young multiome"), function(cohort)
        diff(d$value[d$cohort == cohort & d$gene == "Aox1"]), numeric(1L))) < .5))
  d$cohort <- factor(d$cohort, levels = rev(S13G_ROWS))
  d$sex <- factor(d$sex, levels = c("Ovaries", "Testes", "Pericentral", "Periportal"))
  d$gene <- factor(d$gene, levels = S13G_GENES)
  d
}

# The two units are drawn as two plots stacked by patchwork rather than as two facets of one plot:
# facet_wrap is the only facetting that gives a free x AND a free y, and it makes every panel the same
# height, which would spread the two rows of the lower unit over the space the four rows above need.
# The heights below give both plots the same distance between sub-rows: PLOT_OVERHEAD_PT is the axis and
# its title under each panel, measured on the rendered page.
# The two plots carry no titles of their own - the unit is in the axis title - because two 7 pt titles
# cost 20 pt of the 166 this page has and the rows need it. patchwork's heights divide the PANEL area,
# the axes and their titles being taken out first, so they are the two y spans and nothing else: that is
# what makes one row the same number of points in both plots.

# Every sub-row is one line of 6.4 pt type and carries its own label, so the two steps are nearly equal:
# a cohort and its Aox1 control are 8.2 pt apart and the next cohort starts 9.3 pt lower. The pair was
# 1.0 against 1.3 until the page was measured - that grouped them better but left only 1.7 pt of white
# between "Gonadectomy sham" and the "Aox1" under it, and a label needs about 3.
S13G_PAIR_STEP <- 1.1
S13G_COHORT_STEP <- 1.25

# Top to bottom: each cohort's Aox3 row, then its Aox1 row where there is one.
s13g_order <- function(sub) {
  order <- do.call(rbind, lapply(rev(levels(sub$cohort)), function(cohort) {
    genes <- S13G_GENES[S13G_GENES %in% as.character(sub$gene[sub$cohort == cohort])]
    data.frame(cohort = cohort, gene = genes, stringsAsFactors = FALSE)
  }))
  step <- c(0, ifelse(order$cohort[-1L] == order$cohort[-nrow(order)], S13G_PAIR_STEP, S13G_COHORT_STEP))
  order$y <- -cumsum(step)
  order
}

# What the y axis of a plot spans, rows and expansion together: the two plots' heights are divided in
# this ratio so that one row is the same number of points in both.
S13G_EXPANSION <- list(key = c(.42, 1.15), plain = c(.42, .42))

s13g_span <- function(sub, key) {
  diff(range(s13g_order(sub)$y)) + sum(if (key) S13G_EXPANSION$key else S13G_EXPANSION$plain)
}

s13g_one <- function(d, facet, colours, key = NULL, x_title = FALSE) {
  sub <- d[d$facet == facet, , drop = FALSE]
  sub$cohort <- droplevels(sub$cohort)
  order <- s13g_order(sub)
  sub$y <- order$y[match(paste(sub$cohort, sub$gene), paste(order$cohort, order$gene))]
  stopifnot("A Figure S13G point has no row" = !anyNA(sub$y))
  breaks <- rev(order$y)
  labels <- rev(ifelse(order$gene == "Aox3", order$cohort, "Aox1"))
  plot <- ggplot2::ggplot(sub, ggplot2::aes(value, y, colour = sex, shape = gene)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = msp_pt_to_linewidth(.2),
      colour = "grey40") +
    ggplot2::geom_point(size = 1.2, stroke = .35, fill = "white") +
    ggplot2::scale_shape_manual(values = c(Aox3 = 16, Aox1 = 21), guide = "none") +
    ggplot2::scale_colour_manual(values = colours, guide = "none", drop = FALSE) +
    ggplot2::scale_y_continuous(breaks = breaks, labels = labels,
      expand = ggplot2::expansion(add = if (is.null(key)) S13G_EXPANSION$plain else S13G_EXPANSION$key)) +
    ggplot2::scale_x_continuous(labels = msp_minus, expand = ggplot2::expansion(mult = .08)) +
    # Markdown, not plotmath: bquote puts a space before the comma in "Zonation, PP - PC".
    ggplot2::labs(x = unname(S13G_AXIS[[facet]]), y = NULL) +
    msp_theme() + ggplot2::theme(
      axis.text = ggplot2::element_text(size = 6.4, colour = "black"),
      axis.title.x = ggtext::element_markdown(size = 7, margin = ggplot2::margin(t = 1.5)),
      plot.margin = ggplot2::margin(0, 1.5, 0, 0, "mm"))
  if (!is.null(key)) {
    # The colour key stands over the rows on ONE line, its two words at the two ends of the plot. Stacked
    # they were 6.4 pt apart in the shortest plot, which overlapped: the distance between two rows is not
    # the same number of points in each plot, and a key that depends on it cannot be set once.
    span <- range(sub$value)
    top <- max(sub$y)
    plot <- plot + ggplot2::geom_text(data = data.frame(x = span, y = top + .72, label = names(key),
        hjust = c(0, 1)),
      ggplot2::aes(x, y, label = label, hjust = hjust), inherit.aes = FALSE, size = 6.4, size.unit = "pt",
      family = manuscript_panel_font, fontface = "bold", colour = unname(key), vjust = .5)
  }
  plot
}

s13g_panel <- function(sources = S13G_SOURCES) {
  d <- s13g_values(sources)
  # Two palettes: the first two plots are the two gonadal sexes, the third the two zones.
  colours <- c(get_color_palette("gonadal")[c("Ovaries", "Testes")], S13G_ZONE_COLOURS)
  keys <- list(stats::setNames(unname(colours[c("Ovaries", "Testes")]), c("Female", "Male")), NULL,
    stats::setNames(unname(S13G_ZONE_COLOURS), names(S13G_ZONE_COLOURS)))
  spans <- vapply(seq_along(S13G_FACETS), function(i) {
    sub <- d[d$facet == S13G_FACETS[i], , drop = FALSE]
    sub$cohort <- droplevels(sub$cohort)
    s13g_span(sub, key = !is.null(keys[[i]]))
  }, numeric(1L))
  heights <- spans
  plot <- patchwork::wrap_plots(
    s13g_one(d, S13G_FACETS[1L], colours, key = keys[[1L]]),
    s13g_one(d, S13G_FACETS[2L], colours),
    s13g_one(d, S13G_FACETS[3L], colours, key = keys[[3L]]),
    ncol = 1L, heights = unname(heights)) +
    patchwork::plot_annotation(theme = ggplot2::theme(plot.margin = ggplot2::margin(2, 1, 1, 1, "mm")))
  list(plot = plot, data = list(zonation_by_cohort = d),
    width = S13G_PAGE_PT[["width"]] / 72 * 25.4, height = S13G_PAGE_PT[["height"]] / 72 * 25.4,
    bg = "transparent")
}

s13g_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_s13g_aox3_inversion.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/FigureS13"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  panel <- s13g_panel()
  manuscript_panel_graphics(panel$plot, file.path(output, "FigureS13G"), panel$width, panel$height, panel$bg)
  d <- panel$data$zonation_by_cohort
  message(sprintf("FigureS13G  %g x %g pt; %d cohorts in %d plots, %d of them with the Aox1 control",
    S13G_PAGE_PT[["width"]], S13G_PAGE_PT[["height"]], length(unique(d$cohort)),
    length(unique(d$facet)), length(unique(d$cohort[d$gene == "Aox1"]))))
  print(stats::reshape(d[, c("cohort", "gene", "sex", "value")], idvar = c("cohort", "gene"),
    timevar = "sex", direction = "wide"))
  invisible(panel)
}

if (sys.nframe() == 0L) s13g_run()
