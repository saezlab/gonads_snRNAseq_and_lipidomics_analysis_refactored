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
# refitted here, and every well is drawn.
#
# The panel is blue, which in this paper means male: the species it measures, Cer 18:1;O2/22:0, is
# the male-biased one in the FCG mice (James, 25 December 2026). That is the only colour in it.

# The applied species of each arm, by canonical name, as applied_species_uptake.csv records it.
# Looked up by name rather than by taking the top mover, so a mislabelled arm fails here instead
# of being confirmed.
LOADING_ARMS <- c("C22-Cer" = "Cer 18:1;O2/22:0")

# The two groups are named as the knockdown panel beside them names its own, "Ctrl" against the
# perturbation, so the two read in parallel and the labels fit a 30 mm panel. Bare "Cer" named a
# lipid CLASS where Figure 3E's "KD" names a MANIPULATION (James, 25 December 2026: "come up with a
# better Cer group name than Cer... analogous to KD"). "+Cer" names the manipulation - ceramide
# added - and cannot be read as a class because of the sign. It is four characters, so the two tick
# labels still fit. Which ceramide was applied is on the y-axis title and in the legend; spelling it
# out under the axis as well put the two tick labels on top of each other.
assay_applied_loading <- function(arm = "C22-Cer", label = "+Cer", species = "Cer 22:0") {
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
  points$group <- factor(ifelse(points$treatment == "VO", "Ctrl", label), levels = c("Ctrl", label))
  points$facet <- factor(species, levels = species)
  # Min-normalised, not max-normalised (James, 25 December 2026). Figure 3E's perturbation takes its
  # measurement DOWN, so dividing by the maximum puts the control at 1 and the knockdown below it.
  # This perturbation takes its measurement UP: dividing by the maximum would put the applied
  # ceramide at 1 and press all four vehicle wells onto the axis. Dividing by the minimum is the
  # mirror image - the vehicle wells sit at 1 and the loading is read upwards from them - so the two
  # panels show the same thing in the same way, each in its own direction.
  stopifnot("A well of the loading panel is not above zero" = min(points$value) > 0)
  points$scaled <- points$value / min(points$value)

  uptake <- utils::read.csv(file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
    "in_vitro_validation/lipid_treatment/tables/applied_species_uptake.csv"))
  stats <- uptake[uptake$treatment == arm, ]
  stopifnot(nrow(stats) == 1L, isTRUE(stats$detected), !isTRUE(stats$tentative))
  # The panel used to print the fold change; from 25 December 2026 it prints the significance
  # instead (James: "for 3F show a pvalue instead of fold"), which is what Figure 3E prints and is
  # the reason the two now read as one measurement made twice. The test is not refitted here: it is
  # the blocked limma FDR that Workflow 07 saved, across the replicate sets, which is the test the
  # manuscript makes of this comparison. A Wilcoxon on the plotted wells, as Figure 3E runs, cannot
  # go below p = 0.029 with four against four and would understate it by sixteen orders of
  # magnitude. It is printed as a bound because the exact value, 1.3e-18, would need a plotmath
  # exponent in the panel; the legend carries the exact FDR and says what it is a test of.
  stopifnot("The applied-ceramide FDR is no longer below the bound the panel prints" =
    stats$adj.P.Val < .001)
  # The fold change is no longer drawn, but it is still checked against the wells: it is how we know
  # the saved fit and the plotted data are the same measurement.
  measured <- mean(points$value[points$group != "Ctrl"]) / mean(points$value[points$group == "Ctrl"])
  stopifnot("The fitted fold change does not match the plotted wells" =
    abs(measured - stats$fold_change) / stats$fold_change < 0.05)

  tests <- data.frame(facet = factor(species, levels = species), p_value = stats$adj.P.Val,
    label = "p < 0.001")
  # Blue because the species itself is male-biased in the FCG mice (James: "blue to reflect male
  # bias in the lipid"). It is Figure 3E's own blue, the one that was Cyp2d9's when the two panels
  # shared a letter, rather than the gonadal palette's, so the pair still looks like one pair.
  # The top of the data decides the axis: the applied ceramide reaches about 24 times the lowest
  # vehicle well, so the breaks are fixed at 0, 10 and 20 and asserted to still span it.
  top <- max(points$scaled)
  stopifnot("Figure 3F's axis breaks no longer span its data" = top > 20)
  panel <- assay_scaled_box(points, tests, stats::setNames("#526FB1", species),
    "abundance\n(min-normalised)", 30, 42, italic = FALSE, fold_gene = TRUE,
    top = top, breaks = c(0, 10, 20))
  panel$data$points <- points[c("sample_id", "group", "replicate_block", "value", "scaled")]
  panel$data$statistics <- stats
  panel
}

# Figure 3F. The two perturbations of Figure 3D are each shown to have landed, and from the
# evening of 24 December 2026 each has its own letter: James, "please split E into E+F and
# renumber everything accordingly". E is the Cyp2c38 knockdown, F this loading plot. They shared
# one letter for a few hours earlier that day and were drawn as two halves of a 60 x 42 mm page;
# the drawing is unchanged by the split, so F keeps the 30 x 42 mm of the knockdown panel beside
# it -- the single-gene page of 18 December 2026 (commit d4553ec) -- and the two panels still
# print at the same size, as a measurement made twice should.
# From 25 December 2026 the drawing is Figure 3E's, not its own: James, "pls can you format F
# exactly as in E, except blue to reflect male bias in the lipid". It therefore goes through the
# same assay_scaled_box() the knockdown uses - a box per group with every well on it and a
# significance bracket over the pair - rather than the paired-well plot it carried for a day. What
# that costs is the replicate-set lines: the wells are still all drawn and still all in the source
# data, but which vehicle well pairs with which treated well is no longer visible in the panel.
# The blocked limma the bracket reports is the model that uses the pairing, and the legend says so.
assay_applied_loading_panel <- function() assay_applied_loading()
