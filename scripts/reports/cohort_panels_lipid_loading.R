# Loading of the applied lipids in the CSB335 primary-hepatocyte treatment, per well: Figure 4I.
#
# The experiment applied four ceramides - C16:0, C18:0, C22:0 and C24:1 - and one sphingomyelin,
# and Figure 4J counts the genes each arm changed: 1,749 for C22:0 and none for the rest. That
# count only means anything if every arm was delivered, which is what this panel shows. One row
# per applied lipid, each well drawn, the dashed line at 0 standing for the vehicle wells the row
# is measured against.
#
# HISTORY. Until 29 December 2026 the panel plotted abundance as a percentage of the total ion
# current, one trace per ceramide from vehicle to treated, with a 95% confidence band behind each
# trace. James replaced that on 30 December 2026, in three steps and for three reasons:
#   * "show replicates in I instead of error bands" - at n = 4 the wells themselves are the
#     honest mark, and the band hid them;
#   * "try with fold change relative to ctrl shown on y" - the panel's statement is how far each
#     lipid went IN, which is the ratio, and on the ratio scale C18:0 is visibly the arm that
#     was delivered hardest (40-fold) and changed nothing, against C22:0's 24-fold and 1,749
#     genes. Abundance put that comparison on a log axis the reader had to do arithmetic on;
#   * "dont show controls, simply put a dashed line where they would be" - every control row sat
#     at 0 by construction, so drawing it spent half the panel's height saying nothing.
# The applied sphingomyelin was added the same evening ("add the SM that was included in the
# experiment"), and the rows are named by their full lipid names rather than by chain, so the
# panel names the same species as Figure 4J's axis and the legend.
#
# Every value is read from tracked files: the deduplicated Workflow 49 intake of the CSB335
# lipidomics delivery, the sample sheet (treatment and replicate block per well), the saved
# Workflow 07 uptake table, which supplies the blocked limma fold change and FDR drawn as stars,
# and the saved chain axis, which supplies each chain's sex bias and so each row's colour.
# Nothing is refitted here, and every well is read and written to the panel's source data.

# The species each arm applies, by the canonical name applied_species_uptake.csv records, so a
# mislabelled arm fails here instead of being confirmed. The applied LPS arm of the same
# experiment is deliberately absent: it was detected only tentatively (1.26-fold, FDR 0.66), so
# it is a delivery this panel cannot vouch for, and it is reported in Figure S11D instead.
LOADING_ARMS <- c("C16-Cer" = "Cer(18:1;O2/16:0)", "C18-Cer" = "Cer(18:1;O2/18:0)",
  "C22-Cer" = "Cer(18:1;O2/22:0)", "C24-Cer" = "Cer(18:1;O2/24:1)",
  "SM" = "SM(18:0;O2/16:0)")

# The FCG sex bias of each N-acyl chain, as Workflow 50's chain axis saved it. A row is coloured
# by the SIGN of its own chain's median moderated t, never by the lipid's name, so a change in the
# lipidome recolours the panel through this file or fails the assertion below. The applied
# sphingomyelin carries a C16:0 N-acyl chain and is therefore red, like the C16:0 ceramide.
LOADING_CHAIN_AXIS <- file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
  "in_vitro_validation/chain_specificity/tables/chain_axis_replication_fcg_vs_cf453.csv")

LOADING_SAMPLES <- file.path("../misc/data/metabolomics",
  "lipid_treatment_csb335_exp3_20261113/raw/samples.csv")
LOADING_UPTAKE <- file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
  "in_vitro_validation/lipid_treatment/tables/applied_species_uptake.csv")

# The page, in points, of the slot Figure 4I occupies in the third row of the assembled figure
# (results/figure_panels/main_figure_layout.csv). It is drawn at that size and placed at 100%, so
# its 7 and 8 pt type prints at 7 and 8 pt. James set the width on 30 December 2026 ("make I a bit
# wider", twice) and the height when the control rows went ("make I shorter").
if (!exists("LOADING_PAGE_PT")) LOADING_PAGE_PT <- c(162, 150)
LOADING_PAGE_MM <- LOADING_PAGE_PT / 72 * 25.4

# N-acyl carbons of a sphingolipid written as class(backbone/N-acyl), by the rule the published
# chain panels use (scripts/reports/c22_ceramide_chain_specificity.R::n_acyl_carbons): the second
# of exactly two chains, stripped of its ";O" and unsaturation suffixes.
loading_n_acyl <- function(species) {
  inner <- sub("^[^(]*[(](.*)[)]$", "\\1", species)
  chains <- strsplit(inner, "/", fixed = TRUE)
  stopifnot("An applied lipid is not written as backbone/N-acyl" = all(lengths(chains) == 2L))
  carbons <- suppressWarnings(as.integer(vapply(chains,
    function(x) sub(":.*", "", sub(";.*", "", x[2L])), character(1L))))
  stopifnot("An applied lipid has no readable N-acyl chain length" = !anyNA(carbons))
  carbons
}

# Figure 4I. One row per applied lipid: the four treated wells of that arm, as log2 of their own
# arm's fold change over the four vehicle wells, with a box across them and the saved FDR as stars.
assay_applied_loading <- function(arms = LOADING_ARMS) {
  stopifnot(length(arms) == 5L, !is.null(names(arms)), !anyDuplicated(arms))
  lipids <- lipid_intake_wf49("lipid_treatment_csb335_exp3_20261113")
  rows <- match(unname(arms), lipids$canonical_lipid)
  stopifnot("An applied lipid is not one row of the deduplicated intake" = !anyNA(rows),
    "The applied ceramides are measured in negative mode" =
      all(lipids$ion_mode[rows[names(arms) != "SM"]] == "neg"))

  samples <- utils::read.csv(LOADING_SAMPLES, stringsAsFactors = FALSE)
  stopifnot(all(c("VO", names(arms)) %in% samples$treatment),
    all(samples$sample_id %in% attr(lipids, "samples")))

  carbons <- loading_n_acyl(unname(arms))
  chain_axis <- utils::read.csv(LOADING_CHAIN_AXIS, stringsAsFactors = FALSE)
  at <- match(carbons, chain_axis$C)
  stopifnot("An applied chain is missing from the saved FCG chain axis" = !anyNA(at))
  male <- chain_axis$median_t_fcg[at] > 0
  # The encoding is the panel's content, so it is asserted rather than assumed: one applied chain,
  # C22:0, is male-biased in the FCG liver and the rest are female-biased. If the lipidome ever
  # changes that, the panel stops drawing one blue row against four red and must be reconsidered.
  stopifnot("Exactly one applied lipid carries a male-biased chain" = sum(male) == 1L)
  gonadal <- get_color_palette("gonadal")
  colours <- stats::setNames(unname(ifelse(male, gonadal[["Testes"]], gonadal[["Ovaries"]])),
    unname(arms))

  uptake <- utils::read.csv(LOADING_UPTAKE, stringsAsFactors = FALSE)
  statistics <- uptake[match(names(arms), uptake$treatment), ]
  stopifnot(nrow(statistics) == 5L, all(statistics$detected), !any(statistics$tentative),
    identical(statistics$applied_species, unname(arms)))

  # Each arm against the mean of the SAME run's four vehicle wells, per cent of the total ion
  # current cancelling in the ratio. The four wells of an arm are four transfections, not four
  # measurements of one well, so they are the biological replicates this panel draws.
  points <- do.call(rbind, lapply(seq_along(arms), function(i) {
    arm <- names(arms)[i]
    well <- samples[samples$treatment %in% c("VO", arm),
      c("sample_id", "treatment", "replicate_block")]
    well$pct <- as.numeric(lipids[rows[i], well$sample_id]) * 100
    stopifnot("Expected four vehicle and four treated wells" = nrow(well) == 8L,
      all(table(well$treatment) == 4L), !anyNA(well$pct), all(well$pct > 0))
    vehicle <- mean(well$pct[well$treatment == "VO"])
    treated <- well[well$treatment == arm, ]
    treated$species <- unname(arms[i])
    treated$fold_change <- treated$pct / vehicle
    treated$log2_fold_change <- log2(treated$fold_change)
    treated$vehicle_mean_pct <- vehicle
    treated
  }))
  points$species <- factor(points$species, unname(arms))
  stopifnot(nrow(points) == 20L)

  # The fits are not redone here, but the plotted wells are checked against them: it is how we
  # know the saved blocked limma and the drawn boxes are the same measurement.
  measured <- vapply(split(points$fold_change, points$species), mean, numeric(1L))
  stopifnot("A fitted fold change does not match the plotted wells" =
    all(abs(measured - statistics$fold_change) / statistics$fold_change < .05),
    "An applied-lipid FDR is no longer below 0.001" = all(statistics$adj.P.Val < .001))

  # Fixed geometry, asserted against the data: the wells run from 1.9 to 5.7 in log2 today, and
  # the dashed line at 0 is the vehicle every row is measured against, so it must stay on the page.
  limits <- c(-.3, 6.2)
  breaks <- c(0, 2, 4, 6)
  stopifnot("A well of Figure 4I lies outside its axis" =
    all(points$log2_fold_change > limits[1L] & points$log2_fold_change < limits[2L]),
    "Figure 4I's axis no longer contains the vehicle line" =
      limits[1L] < 0 && limits[2L] > 0,
    "Figure 4I's axis no longer contains its breaks" =
      all(breaks >= limits[1L] & breaks <= limits[2L]))

  # Stars past the highest well of each row, in the manner of Figures 4D and 4E, and turned with
  # the row so they read across it. * p < 0.05, ** p < 0.01, *** p < 0.001; the exact FDRs are in
  # the legend and in the panel's source data.
  tests <- data.frame(species = factor(unname(arms), unname(arms)),
    p_value = statistics$adj.P.Val,
    text = ifelse(statistics$adj.P.Val < .001, "***",
      ifelse(statistics$adj.P.Val < .01, "**", "*")))
  tests$at <- as.numeric(tapply(points$log2_fold_change, points$species, max)[
    as.character(tests$species)]) + .37
  stopifnot("A Figure 4I star lies outside its axis" = all(tests$at < limits[2L]))

  row_of <- function(x) factor(as.character(x), rev(unname(arms)))
  points$row <- row_of(points$species)
  tests$row <- row_of(tests$species)
  # Each lipid name is written over two lines, breaking after the backbone, so the rows can carry
  # full names rather than chain abbreviations without eating the plot's width.
  row_label <- function(v) sprintf("<span style='color:%s'>%s/<br>%s</span>",
    colours[v], sub("/.*", "", v), sub(".*/", "", v))

  plot <- ggplot2::ggplot(points, ggplot2::aes(log2_fold_change, row)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = msp_pt_to_linewidth(.5)) +
    ggplot2::geom_boxplot(ggplot2::aes(fill = row), orientation = "y", width = .5,
      outlier.shape = NA, linewidth = .2, median.linewidth = .2) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0, height = .12, seed = 1L),
      shape = 16, size = 1) +
    ggplot2::geom_text(data = tests, ggplot2::aes(at, row, label = text), inherit.aes = FALSE,
      hjust = .5, vjust = .35, angle = -90, size = 9, size.unit = "pt",
      family = manuscript_panel_font) +
    ggplot2::scale_fill_manual(values = colours, guide = "none") +
    ggplot2::scale_y_discrete(labels = row_label) +
    ggplot2::scale_x_continuous(breaks = breaks) +
    ggplot2::coord_cartesian(xlim = limits, clip = "off") +
    ggplot2::labs(x = "Lipid abundance<br>(log2FC vs Ctrl)", y = NULL) +
    msp_theme() + msp_markdown_titles("x") +
    ggplot2::theme(axis.text.y = ggtext::element_markdown(),
      plot.margin = ggplot2::margin(2, 4.1, 2, 2, "mm"))

  msp_panel(plot, list(
    wells = points[c("sample_id", "species", "treatment", "replicate_block", "pct",
      "vehicle_mean_pct", "fold_change", "log2_fold_change")],
    statistics = statistics,
    lipids = data.frame(species = unname(arms), arm = names(arms), n_acyl_carbons = carbons,
      fcg_median_t = chain_axis$median_t_fcg[at], fcg_n_species = chain_axis$n_fcg[at],
      bias = ifelse(male, "Male", "Female"), colour = unname(colours[unname(arms)]))),
    LOADING_PAGE_MM[[1L]], LOADING_PAGE_MM[[2L]])
}

assay_applied_loading_panel <- function() assay_applied_loading()
