# Loading of the applied ceramides in the CSB335 primary-hepatocyte treatment, per well.
#
# Added for the right-hand half of Figure 4E, in the space freed by dropping Cyp2d9 from E, and
# then split out into its own panel, Figure 4F. Figure 4D describes two perturbations, an siRNA transfection
# and a lipid treatment, and Figures 4E and 4F show that each one landed: the knockdown took the
# transcript down, and the applied ceramide went in.
#
# From 25 December 2026 the panel shows the WHOLE applied ceramide ladder rather than the C22:0
# arm alone: one trace per applied lipid species, connecting control and +Cer. Four ceramides
# were applied - C16:0, C18:0, C22:0 and C24:1 - so the
# panel carries four traces, each running from the vehicle wells to that ceramide's own arm. It
# therefore says two things where it used to say one: every ceramide of the ladder was delivered,
# and the one that acted was not the one delivered hardest. C18:0 went in at 39.8-fold against
# C22:0's 23.8-fold and changed no gene; C22:0 changed 1,749.
#
# The eight wells of each trace are summarised by an error band behind the trace rather than
# drawn as eight points, and the y-axis title says in plain words what it measures and that it
# is a log scale.
#
# Every value is read from tracked files: the deduplicated Workflow 49 intake of the CSB335
# lipidomics delivery, the sample sheet (treatment and replicate block per well), the saved
# Workflow 07 uptake table, which supplies the blocked limma fold change and FDR, and the saved
# chain axis, which supplies each chain's sex bias. Nothing is refitted here, and every well is
# still read, summarised into the band and written to the panel's source data.

# The species each arm applies, by the canonical name applied_species_uptake.csv records, so a
# mislabelled arm fails here instead of being confirmed. The applied sphingomyelin and LPS arms of
# the same experiment are deliberately absent: this panel is about the ceramides.
LOADING_ARMS <- c("C16-Cer" = "Cer(18:1;O2/16:0)", "C18-Cer" = "Cer(18:1;O2/18:0)",
  "C22-Cer" = "Cer(18:1;O2/22:0)", "C24-Cer" = "Cer(18:1;O2/24:1)")

# The FCG sex bias of each N-acyl chain, as Workflow 50's chain axis saved it. The panel colours a
# trace by the SIGN of its chain's median moderated t, never by the chain's name, so a change in
# the lipidome recolours the panel through this file or fails the assertion below.
LOADING_CHAIN_AXIS <- file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
  "in_vitro_validation/chain_specificity/tables/chain_axis_replication_fcg_vs_cf453.csv")

# Figure 4F is drawn at the size of the slot it occupies, so that it goes in at 100% and its type
# prints at the size it is set in. FCGL_Fig3.ai scaled this link to 94.8628%
# (results/figure_panels/main_figure_layout.csv, measured 25 December 2026), which printed 7 pt
# type at 6.64 pt and broke the rule that type must print at more than 7 pt with sufficient
# white space between panels. The slot is therefore 98 x 119 pt at 94.8628% =
# 92.9655 x 112.8867 pt, and the page is that rounded to the nearest point, 93 x 113 pt: cairo_pdf
# writes a whole number of points, so 0.0345 pt of width and 0.1133 pt of height - a fifth of a
# printer's dot - is the closest the page can come to the slot. The panel's printed footprint on
# the artboard is unchanged, 93 pt against the 92.97 pt the scaled link gave it; what changes is
# what that footprint is spent on. The type is unchanged on the page and so gains 5.4% in print,
# 6.64 -> 7 pt and 7.59 -> 8 pt, and the plot area gives up the same 5.1% to pay for it. Most of
# the extra width added when the panel was widened by 15% survives: the page
# is 5.1% narrower than the 34.6 mm it was drawn on and still 9.4% wider than the 30 mm page of
# 18 December 2026. Type, line weights and the label margin are unchanged.
LOADING_PAGE_WIDTH_MM <- 32.81   # 93.0047 pt -> a 93 pt page
# HEIGHT, 28 December 2026. James: "4E-F: please make the plots a bit shorter so that their bottom
# can be aligned with the bottom of G-H". The page comes down from 113 pt to 111, and no further:
# 111 pt is this panel's floor and it is MEASURED, not chosen. The y-axis title is two rotated
# lines and the longer of them, "% of lipid signal (log scale)", runs the length of the plot, so
# the plot cannot be shorter than that line is long. Rendered and measured at 600 dpi, the ink
# clears the top of the page by 2.16 pt at 113, by 1.92 at 109 and by 0.60 at 101, and at 105 and
# 93 the title is CLIPPED by the page edge. 111 keeps about 2 pt of clearance, which is the margin
# the panel was drawn with. The alignment James asked for therefore cannot be reached by shortening
# this panel: 4G and 4H are dropped onto 4E and 4F's x-axis rule instead, which is the alignment
# he asked for on 25 December and the queue's standing assumption.
LOADING_PAGE_HEIGHT_MM <- 39.1583  # a 111 pt page
# The WIDTH has to stay the slot FCGL_Fig3.ai gave this panel, to the point cairo can write, or the
# column 4F stands in moves under the panels above it. The height is now set by the row instead.
stopifnot("Figure 4F's page is no longer the 92.9655 pt wide slot its column is set by" =
  abs(floor(LOADING_PAGE_WIDTH_MM / 25.4 * 72) - 98 * 0.948628) < 0.5,
  "Figure 4F's page is no longer the 111 pt tall page its row is set by" =
    abs(round(LOADING_PAGE_HEIGHT_MM / 25.4 * 72) - 111) < 0.5)
# Drawn plot height: the page less msp_theme()'s 2 mm top and bottom margins, the x-axis tick
# labels and their tick. Used only to size the gap between chain labels in data units. The page
# lost 2.13 mm of height on 25 December (36.3 - 2.13 = 34.17) and a further 0.71 mm on
# 28 December, and all of it comes off the plot: 34.17 - 0.71 = 33.46.
LOADING_PLOT_HEIGHT_MM <- 33.46
# Right margin. The four chain labels hang past the end of the x axis rather than sitting inside
# it, so the margin and not the scale expansion is what keeps them on the page. "C22" is three
# Arial glyphs at 7 pt - 0.722 em for the cap and 0.556 em for each digit - so 1.834 em = 12.84 pt
# = 4.53 mm; the margin is that rounded up, which also covers the 0.1 x-units between the label
# anchor and the end of the axis.
LOADING_LABEL_MARGIN_MM <- 4.8

# N-acyl carbons of a sphingolipid written as class(backbone/N-acyl), by the rule the published
# chain panels use (scripts/reports/c22_ceramide_chain_specificity.R::n_acyl_carbons): the second
# of exactly two chains, stripped of its ";O" and unsaturation suffixes.
loading_n_acyl <- function(species) {
  inner <- sub("^[^(]*[(](.*)[)]$", "\\1", species)
  chains <- strsplit(inner, "/", fixed = TRUE)
  stopifnot("An applied ceramide is not written as backbone/N-acyl" = all(lengths(chains) == 2L))
  carbons <- suppressWarnings(as.integer(vapply(chains,
    function(x) sub(":.*", "", sub(";.*", "", x[2L])), character(1L))))
  stopifnot("An applied ceramide has no readable N-acyl chain length" = !anyNA(carbons))
  carbons
}

# Labels pushed apart to `gap` on the drawn page, keeping their order and their mean position, so
# two traces that end close together still get two readable labels. Deterministic: the same data
# always gives the same page, which is what a linked panel needs.
loading_spread <- function(y, gap) {
  order_in <- order(y)
  spread <- sort(y)
  for (i in seq_along(spread)[-1L]) spread[i] <- max(spread[i], spread[i - 1L] + gap)
  spread <- spread - (mean(spread) - mean(y))
  out <- numeric(length(y))
  out[order_in] <- spread
  out
}

# Figure 4F. One trace per applied ceramide, from the four vehicle wells to the four wells of that
# ceramide's own arm, each trace on a band of its own 95% confidence interval.
#
# The y axis is log10 abundance as a percentage of the total ion current: the panel plots the
# measurement rather than a fold change, but it cannot be linear:
# the four vehicle levels run from 0.063% to 0.96% of the TIC and the loaded C22:0 reaches 9.2%, so
# on a linear axis all four controls lie in the bottom tenth of the page and the ladder reads as
# four lines rising out of the axis. Worse, a linear axis encodes the DIFFERENCE rather than the
# ratio, which inverts the panel's point: C22:0 would have much the steepest trace (+8.8 points of
# the TIC) and C18:0 much the shallowest (+2.4), where the delivery actually ran the other way,
# 23.8-fold against 39.8-fold. On a log axis the height a trace climbs IS its fold change, so
# C18:0 is visibly the steepest and the panel can be read without a number on it. This supersedes
# "pls can you format F exactly as in E" (25 December 2026), which was asked of a box panel drawn
# beside Figure 4E's box panel; the chart type has changed under it.
#
# Per cent rather than Figure S11D's ppm of the same delivery: ppm puts "100,000" under the top
# tick, and at 6.4 pt that one label is 22 pt of an 85 pt page, which leaves the two x-axis labels
# overlapping. The same numbers as per cent read "0.1", "1" and "10" and cost 7.5 pt.
#
# The axis title says the quantity and the scale in plain words, over two lines in the manner of the
# first submission's Figures 1C and 2D: "Cer abundance / % of lipid signal (log scale)". "TIC" was
# jargon, and nothing on the panel said the spacing was logarithmic, so the height a trace climbed
# could not be read. "log scale" rather than "(log10)" because the numbers at the ticks are
# percentages, not logarithms; only their spacing is logarithmic. "lipid signal" rather than "lipids"
# because the intake is TIC-normalised intensity, which is that species' share of the measured
# signal and only approximately its share of the lipid by amount; the figure legend spells that out.
# The second line is held to the 95 pt it measures at 8 pt Arial (msp_width_pt): the drawn title has
# about 103 pt of page to run along, so "% of total lipid signal (log scale)" at 112 pt would be cut
# off at the top of the page, and "% of total lipid signal" without the scale would leave the panel
# saying nothing about the axis it is drawn on.
#
# Plotting the FOLD CHANGE over vehicle instead was tried and rejected (options/I_foldchange_ci95 of
# the 25 December working set). It is the simpler axis - every trace starts at 1 and its height is
# the fold change - but it collapses the control end of all four traces onto a single point, so the
# error bands exist at one end only and the vehicle's own spread disappears; it puts C16 (5.2-fold)
# and C24 (6.2-fold) on top of each other where abundance separates them cleanly; and it throws away
# where each ceramide starts, which is how the panel shows C18:0 climbing furthest from the lowest
# base. Abundance keeps both statements; fold change keeps one.
#
# Colour is each chain's own sex bias in the FCG liver lipidome - black axis title, lines blue or
# red according to sex bias - in the paper's gonadal palette and
# no other colour: C22:0 blue because its chain is male-biased (median t +4.93 over 23 species),
# C16:0, C18:0 and C24:1 red because theirs are female-biased (-7.21, -16.34, -3.92). The single
# blue trace is the arm that changed 1,749 genes and the steepest red one is C18:0, the most
# female-biased chain, delivered hardest and inert. The four coloured chain labels are the whole
# key, in the paper's manner - coloured words, no legend box - and the only text inside the panel.
assay_applied_loading <- function(arms = LOADING_ARMS, label = "+Cer") {
  stopifnot(length(arms) == 4L, !is.null(names(arms)))
  lipids <- lipid_intake_wf49("lipid_treatment_csb335_exp3_20261113")
  rows <- match(unname(arms), lipids$canonical_lipid)
  stopifnot("An applied ceramide is not one row of the deduplicated intake" = !anyNA(rows),
    "The applied ceramides are measured in negative mode" = all(lipids$ion_mode[rows] == "neg"))

  samples <- utils::read.csv("../misc/data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/samples.csv", stringsAsFactors = FALSE)
  stopifnot(all(c("VO", names(arms)) %in% samples$treatment),
    all(samples$sample_id %in% attr(lipids, "samples")))

  carbons <- loading_n_acyl(unname(arms))
  chain_label <- paste0("C", carbons)
  stopifnot(!anyDuplicated(chain_label))
  chain_axis <- utils::read.csv(LOADING_CHAIN_AXIS, stringsAsFactors = FALSE)
  at <- match(carbons, chain_axis$C)
  stopifnot("An applied chain is missing from the saved FCG chain axis" = !anyNA(at))
  male <- chain_axis$median_t_fcg[at] > 0
  # The encoding is the panel's content, so it is asserted rather than assumed: three of the four
  # applied chains are female-biased and one, C22:0, is male-biased. If the lipidome ever changes
  # that, the panel stops drawing one blue trace against three red and must be reconsidered.
  stopifnot("Exactly one applied ceramide chain is male-biased in the FCG liver" = sum(male) == 1L)
  gonadal <- get_color_palette("gonadal")
  colours <- stats::setNames(unname(ifelse(male, gonadal[["Testes"]], gonadal[["Ovaries"]])), chain_label)

  uptake <- utils::read.csv(file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
    "in_vitro_validation/lipid_treatment/tables/applied_species_uptake.csv"), stringsAsFactors = FALSE)
  statistics <- uptake[match(names(arms), uptake$treatment), ]
  stopifnot(nrow(statistics) == 4L, all(statistics$detected), !any(statistics$tentative),
    identical(statistics$applied_species, unname(arms)))

  points <- do.call(rbind, lapply(seq_along(arms), function(i) {
    arm <- names(arms)[i]
    well <- samples[samples$treatment %in% c("VO", arm), c("sample_id", "treatment", "replicate_block")]
    # Per cent of the total ion current, which is what the TIC-normalised intake measures.
    well$pct <- as.numeric(lipids[rows[i], well$sample_id]) * 100
    stopifnot("Expected four vehicle and four treated wells" = nrow(well) == 8L,
      all(table(well$treatment) == 4L), !anyNA(well$pct), all(well$pct > 0))
    well$chain <- factor(chain_label[i], levels = chain_label)
    well$species <- unname(arms[i])
    # "Ctrl" and "+Cer" are Figure 4E's own group names, kept from the box panel this replaces:
    # "+Cer" names a manipulation as "KD" does, where a bare "Cer" would name a lipid class
    # naming the manipulation, analogous to "KD".
    well$group <- factor(ifelse(well$treatment == "VO", "Ctrl", label), levels = c("Ctrl", label))
    well
  }))
  means <- stats::aggregate(pct ~ chain + group, points, mean)
  stopifnot(nrow(means) == 8L)

  # The band behind each trace is the 95% confidence interval of that group's mean, t(3) on the four
  # wells. Three statistics were drawn at print size before this one was chosen (the working set of
  # 25 December 2026: A_sem_raw, G_sd_tint, F_ci95_tint).
  #   * Mean +/- SEM is the conventional mark at n = 4, but these wells agree too well for it to be
  #     seen: its half-height runs from 0.08 to 0.61 mm on a 36.3 mm axis, and the trace itself is
  #     0.7 pt = 0.25 mm thick, so four of the eight band ends are thinner than the line that covers
  #     them. A band nobody can see is not an error band.
  #   * Mean +/- SD is visible everywhere and never overlaps, but it describes the scatter of four
  #     wells rather than how well the mean - the quantity the line joins - is pinned down.
  #   * The 95% CI is 3.18/2 = 1.59 times the SD band here, is visible at every end, and is the mark
  #     the rest of the paper uses for uncertainty. The feared pile-up does not happen: the only
  #     contact anywhere is between C16 and C18 at the treated end, whose traces stay 1.8 mm apart.
  # Computed on the RAW percentage scale, not on log10, so the band is centred exactly on the
  # arithmetic mean the trace is drawn through. On the log axis that makes it very slightly
  # asymmetric; the symmetric alternative (geometric mean x/ 10^CI of log10) was computed and sits
  # within 0.06 mm of this one at every end, which is below print resolution, so coherence with the
  # drawn line decides it. (Were the line ever moved to the geometric mean, the plotted ratios would
  # reproduce the saved limma fold changes to 0.01% instead of 1.5%; it is left alone here because
  # only the replicate marks were asked to change.)
  band <- do.call(rbind, lapply(split(points, list(points$chain, points$group)), function(well) {
    n <- nrow(well)
    half <- stats::qt(.975, n - 1L) * stats::sd(well$pct) / sqrt(n)
    data.frame(chain = well$chain[1L], group = well$group[1L], n = n, mean = mean(well$pct),
      ci_low = mean(well$pct) - half, ci_high = mean(well$pct) + half)
  }))
  band <- band[order(band$group, band$chain), ]
  rownames(band) <- NULL
  stopifnot(nrow(band) == 8L, all(band$n == 4L), all(band$ci_low > 0))

  # The fits are not redone here, but the plotted wells are checked against them: it is how we know
  # the saved blocked limma and the drawn traces are the same measurement.
  measured <- vapply(chain_label, function(chain) {
    m <- means$pct[means$chain == chain]
    m[2L] / m[1L]
  }, numeric(1L))
  stopifnot("A fitted fold change does not match the plotted wells" =
    all(abs(measured - statistics$fold_change) / statistics$fold_change < .05),
    "The applied-ceramide FDRs are no longer all below 0.001" = all(statistics$adj.P.Val < .001))

  # Fixed geometry, asserted against the data, so a future change to the lipidome fails loudly
  # instead of drawing a trace off the page: the wells run from 0.055% to 10.3% of the TIC today.
  limits <- c(.04, 15)
  breaks <- c(.1, 1, 10)
  stopifnot("A well of Figure 4F lies outside its axis" =
    all(points$pct > limits[1L] & points$pct < limits[2L]),
    "Figure 4F's axis no longer contains its breaks" =
      all(breaks > limits[1L] & breaks < limits[2L]),
    # The band reaches further than the wells it summarises, so it needs a check of its own: its
    # lowest edge today is C18:0's vehicle interval at 0.048% against the 0.04% floor, 1.2 mm of
    # clearance. ggplot2 drops a ribbon that leaves the scale limits rather than clipping it, so a
    # future change to the lipidome has to fail here instead of silently losing a band.
    "A Figure 4F confidence band lies outside its axis" =
      all(band$ci_low > limits[1L] & band$ci_high < limits[2L]))

  # The chain labels sit beside the treated end of their own trace. Four traces end within 0.56 of
  # a decade of each other, so the labels are pushed apart to one line of 7 pt type measured on the
  # page (the 0.04-15% axis spans log10(15/0.04) = 2.57 decades over LOADING_PLOT_HEIGHT_MM =
  # 33.46 mm of drawn height) and joined to their trace only where that push moved them.
  treated <- means[means$group != "Ctrl", ]
  treated <- treated[match(chain_label, as.character(treated$chain)), ]
  decades <- log10(limits[2L] / limits[1L])
  gap <- (7.6 / 72 * 25.4) / LOADING_PLOT_HEIGHT_MM * decades
  label_y <- 10^loading_spread(log10(treated$pct), gap)
  stopifnot("A Figure 4F chain label lies outside its axis" =
    all(label_y > limits[1L] & label_y < limits[2L]))
  # LOADING_LABEL_MARGIN_MM is measured on three Arial glyphs at 7 pt; a longer label would run off
  # the page instead of merely overhanging the axis, so fail rather than draw it.
  stopifnot("A Figure 4F chain label is wider than the right margin reserved for it" =
    all(nchar(chain_label) <= 3L))
  moved <- abs(log10(label_y) - log10(treated$pct)) > .55 * gap
  leaders <- data.frame(chain = treated$chain, y = treated$pct, yend = label_y)[moved, , drop = FALSE]

  # The bands are laid down before every trace, so no band ever covers another chain's line, and
  # they are filled with a flat 30% tint of the trace colour rather than with the colour at 30%
  # alpha. The tint prints the same over the white page, keeps the PDF free of a transparency group
  # for Illustrator to flatten, and - the reason that matters here - does not darken where the C16
  # and C18 bands touch at the treated end, which with alpha would read as a third object.
  tint <- stats::setNames(vapply(colours, function(col)
    grDevices::rgb(t(255 - (255 - grDevices::col2rgb(col)) * .30), maxColorValue = 255),
    character(1L)), names(colours))
  plot <- ggplot2::ggplot(means, ggplot2::aes(group, pct, colour = chain)) +
    ggplot2::geom_ribbon(data = band, ggplot2::aes(x = group, ymin = ci_low, ymax = ci_high,
      group = chain, fill = chain), inherit.aes = FALSE, colour = NA) +
    ggplot2::geom_line(ggplot2::aes(group = chain), linewidth = msp_pt_to_linewidth(.7)) +
    ggplot2::geom_segment(data = leaders, ggplot2::aes(x = 2.04, xend = 2.16, y = y, yend = yend),
      inherit.aes = FALSE, colour = colours[as.character(leaders$chain)], linewidth = msp_pt_to_linewidth(.2)) +
    ggplot2::annotate("text", x = 2.2, y = label_y, label = chain_label, hjust = 0, vjust = .5,
      colour = unname(colours[chain_label]), family = manuscript_panel_font, size = 7, size.unit = "pt") +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_fill_manual(values = tint, guide = "none") +
    # More space to the left of Ctrl and less to the right of Cer; the four chain labels may hang
    # over the end of the x axis. The axis therefore stops just past the
    # treated group instead of carrying the labels inside it, and the room the labels need is taken
    # out of the right plot margin below, so they overhang the axis line but stay on the page.
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = c(.45, .30))) +
    ggplot2::scale_y_log10(limits = limits, breaks = breaks,
      labels = function(x) format(x, scientific = FALSE, trim = TRUE, drop0trailing = TRUE),
      expand = ggplot2::expansion(mult = 0)) +
    ggplot2::labs(x = NULL,
      y = msp_axis_title("Cer abundance", "% of lipid signal (log scale)", second_line = TRUE)) +
    msp_theme() + msp_markdown_titles("y") + ggplot2::coord_cartesian(clip = "off") +
    # The page is unchanged, so the width the old box pair spent on its margins is spent here on the
    # plot instead: 0.8 mm at the left leaves the two x-axis labels clear of each other. The right
    # margin instead holds the four chain labels, which now hang past the end of the axis.
    ggplot2::theme(plot.margin = ggplot2::margin(.8, LOADING_LABEL_MARGIN_MM, 1, .8, "mm"))

  panel <- msp_panel(plot, list(
    points = points[c("sample_id", "species", "chain", "group", "replicate_block", "pct")],
    means = means, bands = band, statistics = statistics,
    chains = data.frame(chain = chain_label, species = unname(arms), n_acyl_carbons = carbons,
      fcg_median_t = chain_axis$median_t_fcg[at], fcg_n_species = chain_axis$n_fcg[at],
      bias = ifelse(male, "Male", "Female"), colour = unname(colours[chain_label]))),
    LOADING_PAGE_WIDTH_MM, LOADING_PAGE_HEIGHT_MM)
  panel
}

assay_applied_loading_panel <- function() assay_applied_loading()
