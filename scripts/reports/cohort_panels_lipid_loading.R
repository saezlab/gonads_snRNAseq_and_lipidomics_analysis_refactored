# Loading of an applied lipid in the CSB335 primary-hepatocyte treatment, per well.
#
# Added 24 December 2026 for the right-hand half of Figure 3E (James: "we can get rid of teh
# Cyp2d9 from E as well, to make space for a new panel to the right, with Cer22 loading"), and
# its own panel, Figure 3F, from the evening of the same day ("please split E into E+F and
# renumber everything accordingly"). Figure 3D describes two perturbations, an siRNA transfection
# and a lipid treatment, and Figures 3E and 3F show that each one landed: the knockdown took the
# transcript down, and the applied ceramide went in. The two are drawn to the same size so they
# read as one measurement made twice.
#
# Every value is read from tracked files: the deduplicated Workflow 49 intake of the CSB335
# lipidomics delivery, the sample sheet (treatment and replicate block per well) and the saved
# Workflow 07 uptake table, which supplies the blocked limma fold change and FDR. Nothing is
# refitted here. Wells of one replicate set are joined by a line, so the within-set comparison
# the model makes is visible, and every well is a point: this panel has no bar.
#
# Greyscale throughout; red and blue are reserved for female and male.

# The applied species of each arm, by canonical name, as applied_species_uptake.csv records it.
# Looked up by name rather than by taking the top mover, so a mislabelled arm fails here instead
# of being confirmed.
LOADING_ARMS <- c("C22-Cer" = "Cer 18:1;O2/22:0")

# The two groups are named as the knockdown half beside them names its own, "Ctrl" against the
# perturbation, so the halves read in parallel and the labels fit a 30 mm panel. Which ceramide was
# applied is on the y-axis title and in the legend; spelling it out under the axis as well put the
# two tick labels on top of each other.
assay_applied_loading <- function(arm = "C22-Cer", label = "Cer", gene_title = "Cer 22:0") {
  stopifnot(arm %in% names(LOADING_ARMS))
  lipids <- lipid_intake_wf49("lipid_treatment_csb335_exp3_20261113")
  row <- lipids[lipids$workflow49_lipid == LOADING_ARMS[[arm]], , drop = FALSE]
  stopifnot("The applied species is not one row of the deduplicated intake" = nrow(row) == 1L,
    "The applied ceramide is measured in negative mode" = row$ion_mode == "neg")

  samples <- utils::read.csv("data/metabolomics/lipid_treatment/samples.csv", stringsAsFactors = FALSE)
  points <- samples[samples$treatment %in% c("VO", arm), c("sample_id", "treatment", "replicate_block")]
  stopifnot(all(points$sample_id %in% attr(lipids, "samples")))
  # Thousands of parts per million of the total ion current: the raw ppm run to six figures and
  # the tick labels would not fit a 30 mm panel.
  points$value <- as.numeric(row[1L, points$sample_id]) * 1e3
  stopifnot("Expected four vehicle and four treated wells" = nrow(points) == 8L,
    all(table(points$treatment) == 4L), !anyNA(points$value), all(points$value > 0))
  points$arm <- factor(ifelse(points$treatment == "VO", "Ctrl", label), levels = c("Ctrl", label))

  uptake <- utils::read.csv(file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
    "in_vitro_validation/lipid_treatment/tables/applied_species_uptake.csv"))
  stats <- uptake[uptake$treatment == arm, ]
  stopifnot(nrow(stats) == 1L, isTRUE(stats$detected), !isTRUE(stats$tentative))
  # The panel prints the fold change only. The FDR is 1.3e-18 on four wells of one hepatocyte
  # preparation; it belongs in the legend, where it can be said what it is a test of, and not
  # inside a 30 mm panel (James, on in-panel text: less of it).
  measured <- mean(points$value[points$arm != "Ctrl"]) / mean(points$value[points$arm == "Ctrl"])
  stopifnot("The printed fold change does not match the fitted one" =
    abs(measured - stats$fold_change) / stats$fold_change < 0.05)

  means <- stats::aggregate(value ~ arm, points, mean)
  ymax <- max(points$value) * 1.22
  plot <- ggplot2::ggplot(points, ggplot2::aes(arm, value)) +
    ggplot2::geom_line(ggplot2::aes(group = replicate_block), colour = "grey60",
      linewidth = msp_pt_to_linewidth(0.5)) +
    ggplot2::geom_errorbar(data = means, ggplot2::aes(ymin = value, ymax = value), width = .45,
      colour = "black", linewidth = msp_pt_to_linewidth(0.75)) +
    ggplot2::geom_point(size = 1.4, shape = 21, fill = "white", colour = "black", stroke = .35) +
    ggplot2::annotate("text", x = 1.5, y = ymax, label = sprintf("%.1f-fold", stats$fold_change),
      size = 7, size.unit = "pt", family = manuscript_panel_font, vjust = 1) +
    ggplot2::scale_y_continuous(limits = c(0, ymax), breaks = c(0, 50, 100),
      labels = msp_sparse_labels(c(0, 100)), expand = ggplot2::expansion(mult = c(0, .02))) +
    # Markdown rather than plotmath: this panel is placed in Illustrator, which opens a plotmath
    # title as loose pieces. Figure 3E beside it sets its title the same way.
    ggplot2::labs(x = NULL, y = msp_axis_title(gene_title, "(thousand ppm of TIC)", second_line = TRUE)) +
    msp_theme() + msp_markdown_titles("y")
  list(plot = plot, points = points[c("sample_id", "arm", "replicate_block", "value")], stats = stats)
}

# Figure 3F. The two perturbations of Figure 3D are each shown to have landed, and from the
# evening of 24 December 2026 each has its own letter: James, "please split E into E+F and
# renumber everything accordingly". E is the Cyp2c38 knockdown, F this loading plot. They shared
# one letter for a few hours earlier that day and were drawn as two halves of a 60 x 42 mm page;
# the drawing is unchanged by the split, so F keeps the 30 x 42 mm of the knockdown panel beside
# it -- the single-gene page of 18 December 2026 (commit d4553ec) -- and the two panels still
# print at the same size, as a measurement made twice should.
assay_applied_loading_panel <- function() {
  loading <- assay_applied_loading()
  msp_panel(loading$plot, list(points = loading$points, statistics = loading$stats), 30, 42)
}
