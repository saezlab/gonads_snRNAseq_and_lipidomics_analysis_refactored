# Figure 6J: the N-acyl chain axis of Figures 4H and S7C inside each gonadal sex and zone of the
# sorted hepatocytes.
#
# Profiles: sample-median-centred log2 raw areas of both ion modes, the profiles of the lipidome-wide fits
# saved with S16E (sorted_lipid_sources), reduced to the chain-resolved sphingolipids
# (scripts/core/n_acyl_chain.R).
# Per species: limma, male against female, on the ten samples of one zone, with the empirical Bayes
# moderation over every species of that ion mode, as the within-zone metabolite fits of S16D are made.
# The chain axis is the median t of the species of each N-acyl chain length, for lengths carried by at
# least three species.
# Per chain length, with the mouse as the unit: the mean of its species in each sample. Sex inside a zone
# is a pooled-variance t-test of five male against five female mice. Zonation inside a sex is a paired
# t-test on the per-mouse log2 PC / PP. The sex x zone interaction compares the male and the female log2
# PC / PP by a pooled-variance t-test and by the exact test over all 252 relabellings of sex, as in S16E.
# BH over the chain lengths, separately for each of these tests.
# Sign: every sex effect here is male minus female, the direction of Figures 4H and S7C. The
# lipidome-wide fits saved with S16E are female minus male.
source("scripts/core/n_acyl_chain.R", local = TRUE)

SORTED_CHAIN_FCG_AXIS <- paste0("results/current/03_gonadal_sex_biased_regulatory_circuitry/",
  "in_vitro_validation/chain_specificity/tables/fcg_sex_effect_by_nacyl_chain.csv")

sorted_chain_axis <- function(path, fcg_axis = SORTED_CHAIN_FCG_AXIS) {
  order_of <- function(samples) order(samples$mouse, samples$zone)
  modes <- lapply(c("neg", "pos"), function(mode) {
    profiles <- sorted_fraction_profiles(path, mode, "RawData/RawData_curated_raw.txt", centre = TRUE,
      experiment = SORTED_LIPID_EXPERIMENT)
    at <- order_of(profiles$samples)
    samples <- profiles$samples[at, c("mouse", "sex", "zone")]
    values <- profiles$values[, at, drop = FALSE]
    colnames(values) <- paste0("M", samples$mouse, "_", samples$zone)
    fits <- dplyr::bind_rows(lapply(c("PC", "PP"), function(zone) {
      columns <- samples$zone == zone
      sex <- samples$sex[columns]
      stopifnot(identical(levels(sex), c("Female", "Male")), all(table(sex) == 5L))
      fit <- limma::eBayes(limma::lmFit(values[, columns, drop = FALSE], stats::model.matrix(~ sex)))
      transform(followup_fit_table(fit, "sexMale", "feature"), zone = zone, ion_mode = mode)
    }))
    list(samples = samples, values = values, fits = fits)
  })
  samples <- modes[[1L]]$samples
  rownames(samples) <- NULL
  stopifnot(identical(colnames(modes[[1L]]$values), colnames(modes[[2L]]$values)), nrow(samples) == 20L)
  values <- rbind(modes[[1L]]$values, modes[[2L]]$values)
  stopifnot("A lipid is kept in both ion modes of the sorted fractions" = !anyDuplicated(rownames(values)))
  fits <- dplyr::bind_rows(lapply(modes, function(x) x$fits))
  carbons <- n_acyl_carbons(rownames(values))
  chain <- n_acyl_lengths(carbons)

  species <- fits[fits$feature %in% rownames(values)[!is.na(carbons)], ]
  species$n_acyl_carbons <- carbons[match(species$feature, rownames(values))]
  names(species)[names(species) == "logFC"] <- "log2_male_minus_female"
  species <- species[order(species$zone, species$n_acyl_carbons, species$feature), ]

  axis <- dplyr::bind_rows(lapply(c("PC", "PP"), function(zone) {
    d <- fits[fits$zone == zone, ]
    d <- d[match(rownames(values), d$feature), ]
    cbind(zone = zone, n_acyl_chain_axis(d$t, carbons, effect = d$logFC, significant = d$adj.P.Val <= .05))
  }))
  names(axis)[names(axis) == "median_effect"] <- "median_log2_male_minus_female"
  fcg <- utils::read.csv(fcg_axis)
  agreement <- dplyr::bind_rows(lapply(c("PC", "PP"), function(zone) {
    both <- merge(axis[axis$zone == zone, ], fcg, by = "C", suffixes = c("", "_fcg"))
    test <- suppressWarnings(stats::cor.test(both$median_t, both$median_t_fcg, method = "spearman"))
    data.frame(zone = zone, chain_lengths = nrow(both), spearman_rho_with_fcg = unname(test$estimate), p = test$p.value)
  }))

  sets <- stats::setNames(lapply(chain, function(k) which(carbons == k)), paste0("C", chain))
  means <- crossprod(n_acyl_set_weights(sets, nrow(values)), values)
  rownames(means) <- names(sets)
  index <- function(zone) match(paste(1:10, zone), paste(samples$mouse, samples$zone))
  male <- samples$sex[index("PC")] == "Male"
  stopifnot(sum(male) == 5L, sum(!male) == 5L, identical(samples$sex[index("PC")], samples$sex[index("PP")]))
  relabellings <- utils::combn(10L, 5L)
  tests <- dplyr::bind_rows(lapply(names(sets), function(set) {
    pc <- means[set, index("PC")]
    pp <- means[set, index("PP")]
    delta <- pc - pp
    two_sample <- function(x) stats::t.test(x[male], x[!male], var.equal = TRUE)
    in_pc <- two_sample(pc); in_pp <- two_sample(pp); interaction <- two_sample(delta)
    observed <- abs(mean(delta[male]) - mean(delta[!male]))
    null <- apply(relabellings, 2L, function(i) abs(mean(delta[i]) - mean(delta[-i])))
    data.frame(set = set, C = chain[match(set, names(sets))], species = length(sets[[set]]),
      sex_PC_male_minus_female = mean(pc[male]) - mean(pc[!male]), sex_PC_t = unname(in_pc$statistic), sex_PC_p = in_pc$p.value,
      sex_PP_male_minus_female = mean(pp[male]) - mean(pp[!male]), sex_PP_t = unname(in_pp$statistic), sex_PP_p = in_pp$p.value,
      zone_female_log2_PC_vs_PP = mean(delta[!male]), zone_female_p = stats::t.test(delta[!male])$p.value,
      zone_male_log2_PC_vs_PP = mean(delta[male]), zone_male_p = stats::t.test(delta[male])$p.value,
      sex_by_zone_male_minus_female = mean(delta[male]) - mean(delta[!male]),
      sex_by_zone_t = unname(interaction$statistic), sex_by_zone_p = interaction$p.value,
      sex_by_zone_exact_p = mean(null >= observed - 1e-12), n_female = sum(!male), n_male = sum(male))
  }))
  for (test in c("sex_PC", "sex_PP", "zone_female", "zone_male", "sex_by_zone")) {
    tests[[paste0(test, "_q")]] <- stats::p.adjust(tests[[paste0(test, "_p")]], "BH")
  }
  per_mouse <- dplyr::bind_rows(lapply(names(sets), function(set) data.frame(set = set, mouse = paste0("M", 1:10),
    sex = samples$sex[index("PC")], mean_log2_PC = means[set, index("PC")], mean_log2_PP = means[set, index("PP")],
    row.names = NULL)))

  # The four drawn curves: the mean of the per-mouse means in each gonadal sex and zone. This is the
  # same quantity as the per-mouse table above, read one group at a time instead of as a contrast, so
  # the difference between the two curves of a zone is exactly the sex effect tested beside it; that
  # identity is asserted below rather than assumed.
  sem <- function(x) stats::sd(x) / sqrt(length(x))
  groups <- dplyr::bind_rows(lapply(names(sets), function(set) {
    pc <- means[set, index("PC")]
    pp <- means[set, index("PP")]
    data.frame(set = set, C = chain[match(set, names(sets))],
      sex = rep(c("Female", "Male"), each = 2L), zone = rep(c("PC", "PP"), 2L),
      mean_log2 = c(mean(pc[!male]), mean(pp[!male]), mean(pc[male]), mean(pp[male])),
      sem_log2 = c(sem(pc[!male]), sem(pp[!male]), sem(pc[male]), sem(pp[male])),
      n = c(sum(!male), sum(!male), sum(male), sum(male)), row.names = NULL)
  }))
  difference <- function(zone) {
    wide <- stats::reshape(groups[groups$zone == zone, c("set", "sex", "mean_log2")], idvar = "set",
      timevar = "sex", direction = "wide")
    wide$mean_log2.Male[match(tests$set, wide$set)] - wide$mean_log2.Female[match(tests$set, wide$set)]
  }
  stopifnot("The drawn curves no longer differ by the sex effect this panel tests" =
    max(abs(difference("PC") - tests$sex_PC_male_minus_female),
      abs(difference("PP") - tests$sex_PP_male_minus_female)) < 1e-9,
    "A drawn group of Figure 6J is not five mice" = all(groups$n == 5L))

  # What Figure 6J and the text say, so that a change in the data stops here.
  at <- function(set) tests[tests$set == set, ]
  median_t <- function(zone, k) axis$median_t[axis$zone == zone & axis$C == k]
  stopifnot("Figure 6J expects eight chain lengths, 9 C16 and 15 C22 species" =
      identical(chain, c(16L, 18L, 20L, 22L, 23L, 24L, 25L, 26L)) && at("C16")$species == 9L && at("C22")$species == 15L,
    "C16 sphingolipids are no longer female-biased in both zones of the sorted hepatocytes" =
      median_t("PC", 16L) < 0 && median_t("PP", 16L) < 0 && at("C16")$sex_PC_male_minus_female < 0 &&
      at("C16")$sex_PP_male_minus_female < 0 && max(at("C16")$sex_PC_q, at("C16")$sex_PP_q) <= .05,
    "C22 sphingolipids are no longer male-biased in both zones of the sorted hepatocytes" =
      median_t("PC", 22L) > 0 && median_t("PP", 22L) > 0 && at("C22")$sex_PC_male_minus_female > 0 &&
      at("C22")$sex_PP_male_minus_female > 0 && max(at("C22")$sex_PC_q, at("C22")$sex_PP_q) <= .05,
    "The chain axis of a zone no longer follows the FCG axis" = all(agreement$spearman_rho_with_fcg > .8))
  list(chain_axis = axis, chain_axis_vs_fcg = agreement, chain_set_group_means = groups,
    chain_set_tests = tests, chain_set_per_mouse = per_mouse, chain_species_sex_within_zone = species)
}

# The N-acyl length of the set the knockdown experiments test Cers6 on: the "C16:0 N-acyl sphingolipids"
# of ekd_tests() in scripts/core/validation_enzyme_kd.R, which selects n_acyl_chain == "16:0" and takes
# every other N-acyl-resolved sphingolipid as its reference. That is one chain length, not a range, and
# it is drawn as one: this axis resolves a species to its N-acyl carbons alone, so C16 is the unit the
# prespecified set maps onto and the panel emphasises exactly it.
SORTED_CHAIN_CERS6_CARBONS <- 16L
# The stretch of the x axis that attribution covers, which is what is tinted. C16 is the only drawn
# length inside it: the band runs from the axis's own left limit to the midpoint between C16 and the
# next measured length, so it is the half-interval C16 owns and not a box drawn round four markers.
# Asserted below against the lengths actually drawn, so a new short-chain length entering the data
# fails here rather than being tinted as though Cers6 made it.
SORTED_CHAIN_CERS6_BAND <- c(15, 17)
# Figure 1J's tint, by Figure 1J's own recipe: the sixteenth step of a white-to-colour ramp, laid as a
# solid behind the data rather than as an alpha, so nothing on the page is transparent. 1J tints with
# the colour of the points in the row; this panel carries four colours at once, so the tint is neutral
# and says only "this is the attributed range". The ramp is taken to grey50 rather than to a saturated
# hue because 1J tints single cells of a grid while this covers a twelfth of a line chart, and the same
# step off a darker base reads as a grey block behind the curves.
SORTED_CHAIN_TINT <- grDevices::colorRampPalette(c("white", "grey50"))(100L)[16L]
# One size for every mark, since 27 December 2026. Between the 1.1 pt of the de-emphasised marks and
# the 2.5 pt of the emphasised ones, so neither the tinted nor the untinted region changed weight much.
SORTED_CHAIN_POINT_PT <- 1.5
# How much of a colour the connecting lines keep. Blended solid against white rather than drawn with
# an alpha, so that nothing on the page is transparent and two curves crossing do not darken each other.
# With four curves the blend has to stay heavier than it was for two: it is asserted below that inside
# each gonadal sex the blended pericentral tone is still darker than the full periportal one, so that
# pericentral reads as the darker zone everywhere on the page. The ordering is measured as relative
# luminance, because the red pair cannot be separated on the red channel alone.
SORTED_CHAIN_CONTEXT_KEEP <- .75
sorted_chain_context <- function(colour, keep = SORTED_CHAIN_CONTEXT_KEEP) {
  grDevices::rgb(t(keep * grDevices::col2rgb(colour) + (1 - keep) * 255), maxColorValue = 255)
}

sorted_chain_luminance <- function(colour) {
  as.vector(c(.2126, .7152, .0722) %*% grDevices::col2rgb(colour))
}

# The page, in points. Narrowed from 175 pt on 27 December 2026, when a cartoon of the sorting approach
# was added to this row as its own panel; the row's four pages, its gutter and its margins are recorded
# in the Fig6J row of results/figure_panels/main_figure_layout.csv. Narrowed again to 150 pt later the
# same day, when James asked for this panel to be a bit narrower and the row to be distributed evenly.
# It is REDRAWN at 150 pt, never scaled: the type, the ticks and the marks keep their own sizes and the
# twelve carbons of the x axis are simply laid across less paper.
SORTED_CHAIN_PAGE_PT <- c(width = 150, height = 175)

# One curve for each gonadal sex and zone, in the four sex x zonation colours the paper uses throughout
# (ZONATION_GONAD_COLORS: red for ovaries, blue for testes, dark for pericentral and light for
# periportal). Figure 6H stands in the same row and names those four colours on its own x axis, so the
# reader meets the key two panels to the left.
#
# The y axis is the quantity itself and no longer a contrast. Until 27 December 2026 this panel drew the
# median male-minus-female t of each chain length, one curve per zone, which differences sex out and
# leaves two curves; drawing four means reading each group on its own, so the value is now the mean
# relative abundance of the chain length's species in that group. The sex effect tested beside it is the
# distance between the two curves of a zone, which sorted_chain_axis() asserts.
#
# THE CHAIN LENGTH ATTRIBUTED TO Cers6 IS A TINTED REGION, NOT A MARKED POINT. Until 27 December 2026
# the four C16 marks were drawn larger and at full strength while every other mark was blended towards
# white, which said "these four points are special" rather than "this stretch of the axis is the one the
# enzyme accounts for". James asked for Figure 1J's treatment instead, so the attribution is now a pale
# tint laid behind the whole C16 half-interval (SORTED_CHAIN_CERS6_BAND) and EVERY POINT IS THE SAME
# SIZE AND AT FULL STRENGTH. The tinted and untinted stretches of the axis read as two regions, and the
# reader is not invited to compare one mark with another.
#
# THREE THINGS, THREE MARKS: THE TINT, THE STAR AND THE NAME. James, later on 27 December 2026: "put a
# significance star where Cers6 currently is and move the Cers6 to the right of the grey tint". Until
# then the name stood at the tint's left edge, inside it, so that "the name and the region it names
# begin together" - and it was the only thing written over the band, which left the band carrying both
# the attribution and, by implication, whatever the reader took the emphasis to mean. The three jobs are
# now separate and each has its own mark:
#   the TINT carries the attribution - this stretch of the axis is the one the enzyme accounts for;
#   the STAR carries the test - it is centred over the band, not written from one edge of it, because
#     it belongs to the whole half-interval and not to a point in it;
#   the NAME sits beside the region rather than inside it, immediately to the right of the tint, where
#     it labels the band without standing on it or on a drawn value.
# WHAT THE STAR MEANS, and it is defined in the legend and nowhere on the page: the sex effect at C16 is
# significant in BOTH zones (q = 1.9e-4 pericentral, 1.0e-3 periportal, five female against five male
# mice). It is ONE glyph, not a ladder: a ladder would invite the reader to rank chain lengths, which is
# not what the panel is for. It is emphatically NOT a sex x zone interaction - no chain length reaches
# significance on that term, C16 included (its interaction q is 0.18, the smallest in the panel) - and
# both of those facts are asserted below so the legend cannot quietly come to disagree with the data.
#
# The connecting lines keep the blended tone, because no segment of a line lies inside a single chain
# length and a line at full strength would compete with the marks it joins. It is asserted below that
# inside each gonadal sex the blended pericentral tone is still darker than the full periportal one, so
# that pericentral reads as the darker zone everywhere on the page.
#
# Nothing is dropped or clipped - the whole axis is still drawn and all four curves can be followed.
#
# The panel writes no key. The four groups are named in the legend, as the two zones were.
sorted_chain_axis_panel <- function(path, fcg_axis = SORTED_CHAIN_FCG_AXIS) {
  result <- sorted_chain_axis(path, fcg_axis)
  d <- result$chain_set_group_means
  d$group <- paste(d$sex, d$zone)
  full <- stats::setNames(unname(ZONATION_GONAD_COLORS[paste0(c(Female = "O", Male = "T")[d$sex], d$zone)]), d$group)
  full <- full[!duplicated(names(full))]
  context <- stats::setNames(sorted_chain_context(full), names(full))
  d$emphasised <- d$C == SORTED_CHAIN_CERS6_CARBONS
  d$colour <- unname(full[d$group])
  # The enzyme of the panel two to the left, named beside the range attributed to it, so that the two
  # are read as one statement: Cers6 is the C16 ceramide synthase, it is lower in gonadal males in both
  # zones (6H), and the C16 species are lower in males in both zones here. It is set bold italic and
  # black, as Figure 6G sets the same name and Figure 6H sets it in its axis title. Since 27 December
  # 2026 it starts just RIGHT of the tint's right edge, so that the tint is left to the star.
  head <- max(d$mean_log2[d$emphasised])
  band <- SORTED_CHAIN_CERS6_BAND
  enzyme <- data.frame(C = band[2L] + .2, y = head + .45, label = "Cers6")
  # The test, over the middle of the band and not over a mark in it. One glyph, defined in the legend.
  star <- data.frame(C = mean(band), y = enzyme$y, label = "*")
  range <- c(-3.1, 3.4)
  tests <- result$chain_set_tests
  starred <- tests[tests$C == SORTED_CHAIN_CERS6_CARBONS, ]
  # How wide the name is in carbons, measured rather than guessed, so that it is known to stay inside
  # the axis it is now written beside. The conversion takes the narrowest panel the page could give:
  # the page width less 30 pt of axis furniture across the twelve carbons of the axis, which
  # understates the panel and so overstates the name.
  name_carbons <- systemfonts::string_width("Cers6", family = manuscript_panel_font, size = 7,
    italic = TRUE, weight = "bold") * 12 / (SORTED_CHAIN_PAGE_PT[["width"]] - 30)
  stopifnot("Figure 6J no longer draws all four groups at the chain length Cers6 makes" = sum(d$emphasised) == 4L,
    "Figure 6J's blended pericentral curve is no longer darker than its periportal one" =
      all(vapply(c("Female", "Male"), function(sex) {
        pc <- paste(sex, "PC"); pp <- paste(sex, "PP")
        sorted_chain_luminance(context[[pc]]) < sorted_chain_luminance(full[[pp]]) &&
          sorted_chain_luminance(full[[pc]]) < sorted_chain_luminance(context[[pp]])
      }, logical(1L))),
    # The tint is the panel's only claim about which lengths Cers6 accounts for, so it has to hold
    # exactly the one length the prespecified set maps onto and no other drawn length.
    "The tinted range of Figure 6J no longer holds exactly the chain length Cers6 makes" =
      identical(sort(unique(d$C[d$C > band[1L] & d$C < band[2L]])), SORTED_CHAIN_CERS6_CARBONS),
    "The tinted range of Figure 6J is not inside its axis" = band[1L] >= 15 && band[2L] <= 27,
    "A value of Figure 6J is outside its axis" =
      min(d$mean_log2) > range[1L] + .2 && max(d$mean_log2) < range[2L] - .2,
    # The star stands over the tint and the name beside it, so between them they cover the C16 marks
    # and the stretch of axis the name is set across. Both have to clear every value drawn under them
    # and stay under the top of the axis. The name's span is C band[2] + .2 to that plus its measured
    # width, so the lengths it can cover are the drawn ones from the tint's right edge to the end of
    # the name, rounded outwards.
    "The Cers6 label of Figure 6J sits on a drawn value" = {
      covered <- d$C >= floor(enzyme$C) & d$C <= ceiling(enzyme$C + name_carbons)
      enzyme$y + .35 < range[2L] && all(d$mean_log2[covered] < enzyme$y - .25)
    },
    "The significance star of Figure 6J sits on a drawn value" =
      star$y + .35 < range[2L] && all(d$mean_log2[d$emphasised] < star$y - .25),
    # Since 27 December 2026 the name is OUTSIDE the band, to its right, and the star has the band to
    # itself. This replaces the assertion that kept the name inside the tint, which this change undoes.
    "The Cers6 label of Figure 6J is no longer clear to the right of the range it names" =
      enzyme$C >= band[2L] && enzyme$C + name_carbons <= 27,
    "The significance star of Figure 6J is not centred over the range it names" =
      abs(star$C - mean(band)) < 1e-9,
    # What the star asserts, read from the panel's own tests rather than from the legend. If the sex
    # effect at C16 stops being significant in either zone, the glyph becomes a lie and the build stops.
    "Figure 6J stars a chain length whose sex effect is no longer significant" =
      nrow(starred) == 1L && starred$sex_PC_q < .05 && starred$sex_PP_q < .05 &&
      starred$n_female == 5L && starred$n_male == 5L,
    # The legend says, in as many words, that no sex x zone interaction is significant at any chain
    # length. If one ever is, a single star over C16 would be read as that interaction, so stop here
    # rather than let the panel and its legend drift apart.
    "A sex x zone interaction of Figure 6J is now significant, so its one star would be misread" =
      min(tests$sex_by_zone_q) > .05)
  plot <- ggplot2::ggplot(d, ggplot2::aes(C, mean_log2)) +
    # The attributed range, drawn first so that every mark, line and tick sits over it.
    ggplot2::annotate("rect", xmin = band[1L], xmax = band[2L], ymin = range[1L], ymax = range[2L],
      fill = SORTED_CHAIN_TINT, colour = NA) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .2, linetype = "dashed") +
    ggplot2::geom_line(ggplot2::aes(group = group, colour = unname(context[group])), linewidth = .3) +
    ggplot2::geom_point(ggplot2::aes(colour = colour), size = SORTED_CHAIN_POINT_PT, shape = 16) +
    ggplot2::geom_text(data = enzyme, ggplot2::aes(C, y, label = label), size = 7, size.unit = "pt",
      hjust = 0, fontface = "bold.italic", family = manuscript_panel_font) +
    # The asterisk is set at 9 pt because its ink is small for its type size, and dropped by vjust so
    # that the GLYPH, not the centre of its box, sits at the height the name does: an asterisk's ink
    # is at the top of its box, so centring the box leaves the star floating above the name it stands
    # beside. vjust .8 was settled by rendering at 400 dpi - the star's ink centre lands within half a
    # pixel of the name's - and it is the one number here that is measured rather than reasoned.
    ggplot2::geom_text(data = star, ggplot2::aes(C, y, label = label), size = 9, size.unit = "pt",
      hjust = .5, vjust = .8, family = manuscript_panel_font) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(limits = c(15, 27), breaks = seq(16, 26, 2), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = range, breaks = c(-2, 0, 2), labels = scales::label_number(style_negative = "minus"),
      expand = c(0, 0)) +
    ggplot2::labs(x = "**N-acyl chain length** (carbons)", y = "**Relative abundance** (log2)") +
    # The row's own type size: 6G and 6H set msp_theme() too, which is 8 pt titles and 6.4 pt ticks.
    # At 7 pt this panel's ticks fell to 5.6 pt, under the first submission's 6-6.4 pt band.
    msp_theme() + msp_markdown_titles(c("x", "y"))
  at <- function(sex, zone, k) d$mean_log2[d$sex == sex & d$zone == zone & d$C == k]
  message(sprintf("6J: C16 female %.2f / %.2f, male %.2f / %.2f (PC / PP); C22 female %.2f / %.2f, male %.2f / %.2f",
    at("Female", "PC", 16), at("Female", "PP", 16), at("Male", "PC", 16), at("Male", "PP", 16),
    at("Female", "PC", 22), at("Female", "PP", 22), at("Male", "PC", 22), at("Male", "PP", 22)))
  msp_panel(plot, result, msp_page_mm(SORTED_CHAIN_PAGE_PT[["width"]]), msp_page_mm(SORTED_CHAIN_PAGE_PT[["height"]]))
}
