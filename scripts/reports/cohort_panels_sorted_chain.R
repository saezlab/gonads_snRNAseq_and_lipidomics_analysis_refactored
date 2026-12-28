# Figure 6I: the N-acyl chain axis of Figures 4H and S7C inside each gonadal sex and zone of the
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
    "A drawn group of Figure 6I is not five mice" = all(groups$n == 5L))

  # What Figure 6I and the text say, so that a change in the data stops here.
  at <- function(set) tests[tests$set == set, ]
  median_t <- function(zone, k) axis$median_t[axis$zone == zone & axis$C == k]
  stopifnot("Figure 6I expects eight chain lengths, 9 C16 and 15 C22 species" =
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
# THE SECOND TINT, 28 December 2026. James: "can we explain any other segments of the x axis with
# different genes? if so, we could tint like Cers6. possibly with red or blue depending on the sex bias
# of the gene. how about N18? N22? N26?" The answer is one more tint and only one, and the reason is in
# the repository's own tables rather than in the literature:
#   N18  no. Cers1 is not expressed in hepatocytes and Cers4 is as flat as a gene can be (t = -0.02).
#   N22  no. Cers2 is the C22-C24 synthase and is NOT sex-biased (FDR 0.155). Elovl3 is strongly
#        male-biased and its reported range covers C20-C24, but Elovl3 was never knocked down here, so
#        tinting on it would assert a link this work does not have. James, 28 December 2026: leave
#        Elovl3 out entirely - no tint and no name.
#   C24+ yes. Elovl1 is male-biased in hepatocytes (t = 5.31, FDR 5.4e-05) AND is one of the four
#        knockdown arms, and Figure 3E already reports its own set as "C24+ N-acyl vs Other N-acyl,
#        p = 2e-11"; FKA_OWN_SET in scripts/figures/figure_3.R reads Elovl1 = "C24+ N-acyl
#        sphingolipid", the exact counterpart of Cers6 = "C16:0 N-acyl sphingolipid".
# WHAT A TINT MEANS, and the legend must say it in these terms: it marks the stretch of the axis that
# an enzyme THIS WORK KNOCKED DOWN acts on, coloured by that enzyme's own measured sex bias in
# hepatocytes. It does not say the enzyme explains the lipid values drawn over it. The chain-length
# specificities are prior knowledge from the literature and are cited as such; what this paper measures
# is the sex bias and, for these two genes only, the knockdown effect.
# NOTE THAT THE COLOUR IS THE ENZYME'S BIAS, NOT THE LIPIDS'. Elovl1 is male-biased, so its band is
# blue, while the C24-C26 lipids drawn over it are female-biased in these sorted hepatocytes (the male
# minus female difference is negative at C24, C25 and C26). That is not a contradiction - an elongase
# being higher in males says nothing about which sex ends up with more of the product - but it is why
# the legend has to name what the colour encodes rather than leave the reader to infer it.
SORTED_CHAIN_ELOVL1_CARBONS <- c(24L, 25L, 26L)
# The long end's band: from the midpoint between C23 and C24 to the axis's own right limit, the
# half-intervals C24, C25 and C26 own between them. Asserted below against the lengths actually drawn.
SORTED_CHAIN_ELOVL1_BAND <- c(23.5, 27)
# Figure 1J's tint, by Figure 1J's own recipe: the sixteenth step of a white-to-colour ramp, laid as a
# solid behind the data rather than as an alpha, so nothing on the page is transparent. 1J tints with
# the colour of the points in the row; until 28 December 2026 this panel carried one neutral grey tint,
# because with four coloured curves a tint could not be read as belonging to any of them. With two
# tints the neutral reading is no longer available - two grey bands would say the same thing twice -
# so each takes the gonadal colour of its own enzyme's sex bias, which is the distinction James asked
# the second tint to carry. The ramp is taken only to the sixteenth step, so both are far paler than
# any curve, line or mark laid over them; that ordering is asserted below rather than eyeballed.
sorted_chain_tint <- function(colour) grDevices::colorRampPalette(c("white", colour))(100L)[16L]
# The two attributed ranges of the page, in one table so that nothing about a tint is written twice.
# gene:    named beside its band, bold italic black 7 pt, as Figures 6G and 6H set the same names.
# carbons: the drawn chain lengths the knockdown set maps onto; checked against the band and the data.
# band:    the stretch of the x axis the tint covers.
# sex:     the enzyme's own measured sex bias in hepatocytes (Table S15), which gives the colour.
# side:    which side of its band the name stands on. Cers6's band ends at C17 with the axis running
#          to C27, so its name goes to the right, where James put it on 27 December 2026; Elovl1's
#          band runs to the axis's own right limit, so there is no right-hand side to use and its
#          name mirrors onto the left.
SORTED_CHAIN_ENZYMES <- data.frame(
  gene = c("Cers6", "Elovl1"), sex = c("Ovaries", "Testes"), side = c("right", "left"),
  from = c(SORTED_CHAIN_CERS6_BAND[1L], SORTED_CHAIN_ELOVL1_BAND[1L]),
  to = c(SORTED_CHAIN_CERS6_BAND[2L], SORTED_CHAIN_ELOVL1_BAND[2L]), stringsAsFactors = FALSE)
SORTED_CHAIN_ENZYMES$carbons <- list(SORTED_CHAIN_CERS6_CARBONS, SORTED_CHAIN_ELOVL1_CARBONS)
SORTED_CHAIN_ENZYMES$colour <- unname(GONADAL_COLORS[SORTED_CHAIN_ENZYMES$sex])
SORTED_CHAIN_ENZYMES$tint <- vapply(SORTED_CHAIN_ENZYMES$colour, sorted_chain_tint, "", USE.NAMES = FALSE)
# The heading James asked for over this panel on 28 December 2026 - "write 'Spatially sorted
# hepatocytes' above J" - and the strip of the page it is drawn in. It is paid for in HEIGHT, not
# width (James: "make the pannel a bit shorter to accomodate it"), exactly as Figure 5D carries
# XENIUM: the PAGE stays 175 pt tall, because the row shares one bottom edge, and the PLOT inside it
# gets shorter by SORTED_CHAIN_HEADING_STRIP_PT. 12 pt Arial Bold, the size Figure 5's XENIUM and
# SPATIAL LIPIDOMICS headings are set at, so the assay headings stay one size across the paper. The
# string measures 162.72 pt, which fits this page on one line; the width is measured on the device
# below rather than trusted, so a longer heading fails the build instead of running off the page.
SORTED_CHAIN_HEADING <- "Spatially sorted hepatocytes"
SORTED_CHAIN_HEADING_PT <- 12
SORTED_CHAIN_HEADING_BASELINE_PT <- 10.51
SORTED_CHAIN_HEADING_STRIP_PT <- 15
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

# The page, in points. Narrowed from 175 to 158 pt on 27 December 2026, when a cartoon of the sorting
# approach was added to this row as its own panel, and again to 150 pt later the same day when James
# asked for this panel to be a bit narrower and the row distributed evenly. WIDENED to 199 pt on
# 28 December 2026, when that cartoon left Figure 6 for Figure 5E and the row came down from four
# panels to three: the width it gives back goes into the row's spacing and into this page and 6H's.
# The row's three pages, its gutter and its margins are recorded in the Fig6I row of
# results/figure_panels/main_figure_layout.csv - this panel is Figure 6I from 28 December 2026, having
# been 6J while the cartoon stood between it and 6H.
# It is REDRAWN at every one of those widths, never scaled: the type, the ticks and the marks keep
# their own sizes and the twelve carbons of the x axis are simply laid across more or less paper.
SORTED_CHAIN_PAGE_PT <- c(width = 199, height = 175)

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
# THE CHAIN LENGTHS ATTRIBUTED TO AN ENZYME ARE A TINTED REGION, NOT MARKED POINTS. Until 27 December
# 2026 the four C16 marks were drawn larger and at full strength while every other mark was blended
# towards white, which said "these four points are special" rather than "this stretch of the axis is the
# one the enzyme acts on". James asked for Figure 1J's treatment instead, so the attribution is a pale
# tint laid behind the whole half-interval and EVERY POINT IS THE SAME SIZE AND AT FULL STRENGTH. The
# tinted and untinted stretches of the axis read as regions, and the reader is not invited to compare
# one mark with another.
#
# TWO TINTS SINCE 28 DECEMBER 2026, and only two: Cers6 over C16 and Elovl1 over C24-C26, each in the
# gonadal colour of its own measured sex bias. SORTED_CHAIN_ENZYMES above holds both and says why N18
# and N22 are not tinted and why Elovl3 is left out altogether.
#
# THREE THINGS, THREE MARKS: THE TINT, THE STAR AND THE NAME. James, on 27 December 2026: "put a
# significance star where Cers6 currently is and move the Cers6 to the right of the grey tint". Until
# then the name stood at the tint's left edge, inside it, so that "the name and the region it names
# begin together" - and it was the only thing written over the band, which left the band carrying both
# the attribution and, by implication, whatever the reader took the emphasis to mean. The three jobs are
# separate and each has its own mark, and the same three are used for both tints:
#   the TINT carries the attribution - this stretch of the axis is the one the enzyme acts on, in the
#     colour of that enzyme's own sex bias;
#   the STAR carries the test - it is centred over the band, not written from one edge of it, because
#     it belongs to the whole stretch and not to a point in it;
#   the NAME sits beside the region rather than inside it, just outside the tint, where it labels the
#     band without standing on it or on a drawn value.
# WHAT A STAR MEANS, and it is defined in the legend and nowhere on the page: the sex effect is
# significant in BOTH zones at every drawn chain length of that band - for Cers6's C16, q = 1.9e-4
# pericentral and 1.0e-3 periportal; for Elovl1's C24, C25 and C26, q from 1.4e-4 to 0.034; five female
# against five male mice throughout. It is ONE glyph per band, not a ladder: a ladder would invite the
# reader to rank chain lengths, which is not what the panel is for. It is emphatically NOT a sex x zone
# interaction - no chain length reaches significance on that term, C16 included (its interaction q is
# 0.18, the smallest in the panel) - and both of those facts are asserted below so the legend cannot
# quietly come to disagree with the data.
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
  range <- c(-3.1, 3.7)
  tests <- result$chain_set_tests
  bands <- SORTED_CHAIN_ENZYMES
  # How wide each name is in carbons, measured rather than guessed, so that it is known to stay inside
  # the axis it is written beside. The conversion takes the narrowest panel the page could give:
  # the page width less 30 pt of axis furniture across the twelve carbons of the axis, which
  # understates the panel and so overstates the name.
  bands$name_carbons <- vapply(bands$gene, function(gene) systemfonts::string_width(gene,
    family = manuscript_panel_font, size = 7, italic = TRUE, weight = "bold") * 12 /
    (SORTED_CHAIN_PAGE_PT[["width"]] - 30), 0, USE.NAMES = FALSE)
  # Each name sits just OUTSIDE its own band, on the side that side says, so the tint is left to the
  # star. Cers6's band stops at C17 and the axis runs to C27, so its name goes to the right, where
  # James put it on 27 December 2026. Elovl1's band runs to the axis's own right limit, so there is no
  # right-hand side left and its name mirrors onto the left of its band; the arrangement is otherwise
  # the same, which is what makes the two tints read as one device used twice.
  bands$name_C <- ifelse(bands$side == "right", bands$to + .2, bands$from - .2)
  bands$hjust <- ifelse(bands$side == "right", 0, 1)
  bands$name_from <- ifelse(bands$side == "right", bands$name_C, bands$name_C - bands$name_carbons)
  bands$name_to <- bands$name_from + bands$name_carbons
  # The star is centred over the band, never over a mark in it, because it belongs to the whole
  # stretch and not to a point of it. Name and star share one height inside a band, and each band
  # takes its own: the height clears every value drawn under either of them.
  bands$star_C <- (bands$from + bands$to) / 2
  covered_by <- function(i) {
    (d$C >= floor(bands$name_from[i]) & d$C <= ceiling(bands$name_to[i])) |
      (d$C > bands$from[i] & d$C < bands$to[i])
  }
  bands$y <- vapply(seq_len(nrow(bands)), function(i) max(d$mean_log2[covered_by(i)]) + .45, 0)
  # What each star asserts, read from the panel's own tests and not from the legend: the sex effect is
  # significant in BOTH zones at EVERY drawn chain length of the band. ONE glyph per band, not a
  # ladder, because a ladder would invite the reader to rank chain lengths against one another.
  starred <- lapply(bands$carbons, function(k) tests[tests$C %in% k, ])
  significant <- vapply(starred, function(rows) nrow(rows) > 0L && all(rows$sex_PC_q < .05) &&
    all(rows$sex_PP_q < .05) && all(rows$n_female == 5L) && all(rows$n_male == 5L), logical(1L))
  tint_luminance <- vapply(bands$tint, sorted_chain_luminance, 0, USE.NAMES = FALSE)
  stopifnot("Figure 6I no longer draws all four groups at the chain length Cers6 makes" = sum(d$emphasised) == 4L,
    "Figure 6I's blended pericentral curve is no longer darker than its periportal one" =
      all(vapply(c("Female", "Male"), function(sex) {
        pc <- paste(sex, "PC"); pp <- paste(sex, "PP")
        sorted_chain_luminance(context[[pc]]) < sorted_chain_luminance(full[[pp]]) &&
          sorted_chain_luminance(full[[pc]]) < sorted_chain_luminance(context[[pp]])
      }, logical(1L))),
    # A tint is the panel's only claim about which lengths its enzyme acts on, so it has to hold
    # exactly the lengths that enzyme's prespecified knockdown set maps onto and no other drawn one.
    "A tinted range of Figure 6I no longer holds exactly the chain lengths its enzyme makes" =
      all(vapply(seq_len(nrow(bands)), function(i) identical(
        sort(unique(d$C[d$C > bands$from[i] & d$C < bands$to[i]])), as.integer(bands$carbons[[i]])),
        logical(1L))),
    "A tinted range of Figure 6I is not inside its axis" = all(bands$from >= 15 & bands$to <= 27),
    "The two tinted ranges of Figure 6I overlap" = bands$to[1L] <= bands$from[2L],
    # Both tints have to stay the palest thing on the page: a band that reads as heavily as a curve
    # would be taken for data rather than for ground, and with two of them in the paper's own red and
    # blue that is the way this device fails. Measured as relative luminance against every curve
    # colour and every blended line tone the page draws.
    "A tint of Figure 6I is no longer paler than every curve drawn over it" =
      min(tint_luminance) > max(vapply(c(full, context), sorted_chain_luminance, 0)) + 40,
    "A value of Figure 6I is outside its axis" =
      min(d$mean_log2) > range[1L] + .2 && max(d$mean_log2) < range[2L] - .2,
    # The star stands over the tint and the name beside it, so between them they cover the band's own
    # marks and the stretch of axis the name is set across. Both have to clear every value drawn under
    # them and stay under the top of the axis, which is why the two bands do not share one height.
    "A name or star of Figure 6I sits on a drawn value" =
      all(vapply(seq_len(nrow(bands)), function(i) bands$y[i] + .35 < range[2L] &&
        all(d$mean_log2[covered_by(i)] < bands$y[i] - .25), logical(1L))),
    "A name of Figure 6I is no longer clear of the range it names" =
      all(ifelse(bands$side == "right", bands$name_from >= bands$to, bands$name_to <= bands$from)),
    "A name of Figure 6I runs off its axis" = all(bands$name_from >= 15 & bands$name_to <= 27),
    "The two names of Figure 6I run into each other" =
      min(bands$name_from[-1L]) - max(bands$name_to[-nrow(bands)]) > .2,
    "A star of Figure 6I is not centred over the range it names" =
      all(abs(bands$star_C - (bands$from + bands$to) / 2) < 1e-9),
    # If the sex effect of a starred band stops being significant in either zone at any of its
    # lengths, the glyph becomes a lie and the build stops rather than drawing it.
    "Figure 6I stars a range whose sex effect is no longer significant in both zones" = all(significant),
    # The legend says, in as many words, that no sex x zone interaction is significant at any chain
    # length. If one ever is, a star over a band would be read as that interaction, so stop here
    # rather than let the panel and its legend drift apart.
    "A sex x zone interaction of Figure 6I is now significant, so its stars would be misread" =
      min(tests$sex_by_zone_q) > .05)
  plot <- ggplot2::ggplot(d, ggplot2::aes(C, mean_log2)) +
    # The attributed ranges, drawn first so that every mark, line and tick sits over them.
    ggplot2::geom_rect(data = bands, ggplot2::aes(xmin = from, xmax = to, fill = tint),
      ymin = range[1L], ymax = range[2L], inherit.aes = FALSE, colour = NA) +
    ggplot2::scale_fill_identity() +
    ggplot2::geom_hline(yintercept = 0, linewidth = .2, linetype = "dashed") +
    ggplot2::geom_line(ggplot2::aes(group = group, colour = unname(context[group])), linewidth = .3) +
    ggplot2::geom_point(ggplot2::aes(colour = colour), size = SORTED_CHAIN_POINT_PT, shape = 16) +
    # The names, bold italic and black, as Figure 6G sets the same names and Figure 6H sets Cers6 in
    # its axis title. Black and not the enzyme's own colour: the colour is already carried by the band,
    # and setting the name in it too would make the gene look like one of the four drawn groups.
    ggplot2::geom_text(data = bands, ggplot2::aes(name_C, y, label = gene, hjust = hjust),
      inherit.aes = FALSE, size = 7, size.unit = "pt", fontface = "bold.italic",
      family = manuscript_panel_font) +
    # The asterisk is set at 9 pt because its ink is small for its type size, and dropped by vjust so
    # that the GLYPH, not the centre of its box, sits at the height the name does: an asterisk's ink
    # is at the top of its box, so centring the box leaves the star floating above the name it stands
    # beside. vjust .8 was settled by rendering at 400 dpi - the star's ink centre lands within half a
    # pixel of the name's - and it is the one number here that is measured rather than reasoned.
    ggplot2::geom_text(data = bands, ggplot2::aes(star_C, y), label = "*", inherit.aes = FALSE,
      size = 9, size.unit = "pt", hjust = .5, vjust = .8, family = manuscript_panel_font) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(limits = c(15, 27), breaks = seq(16, 26, 2), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = range, breaks = c(-2, 0, 2), labels = scales::label_number(style_negative = "minus"),
      expand = c(0, 0)) +
    ggplot2::labs(x = "**N-acyl chain length** (carbons)", y = "**Relative abundance** (log2)") +
    # The row's own type size: 6G and 6H set msp_theme() too, which is 8 pt titles and 6.4 pt ticks.
    # At 7 pt this panel's ticks fell to 5.6 pt, under the first submission's 6-6.4 pt band.
    msp_theme() + msp_markdown_titles(c("x", "y"))
  # The heading, in the strip the plot gives up at the top of the SAME page. Centred on the page, not
  # on the chain axis: unlike Figure 5D's XENIUM, which names the assay a single scatter was made on
  # and is therefore hung on that scatter's own zero, this heading names the whole panel, and the
  # panel is the page. string_width() rounds to whole device pixels, which at the default res = 72 is
  # a whole point, so it is asked at a hundred times that resolution for Arial Bold's true advance.
  page <- SORTED_CHAIN_PAGE_PT
  region <- c(0, SORTED_CHAIN_HEADING_STRIP_PT, page[["width"]],
    page[["height"]] - SORTED_CHAIN_HEADING_STRIP_PT)
  centre <- page[["width"]] / 2
  heading_width <- systemfonts::string_width(SORTED_CHAIN_HEADING, family = manuscript_panel_font,
    size = SORTED_CHAIN_HEADING_PT, weight = "bold", res = 7200) / 100
  edges <- centre - .5 * heading_width + c(0, heading_width)
  stopifnot(
    "Figure 6I's heading is not centred on its page" = abs(mean(edges) - centre) < .05,
    "Figure 6I's heading runs off its page; set it over two lines rather than below 12 pt" =
      edges[1L] > 0 && edges[2L] < page[["width"]],
    # The page must not change height: 6G, 6H and this panel share one top and one bottom edge in the
    # row, so the heading is paid for out of the PLOT and never out of the page.
    "Figure 6I's heading has been taken out of the page instead of out of the plot" =
      page[["height"]] == 175 && region[2L] + region[4L] == page[["height"]],
    "Figure 6I's heading does not clear the plot below it" =
      SORTED_CHAIN_HEADING_BASELINE_PT + .3 * SORTED_CHAIN_HEADING_PT <= SORTED_CHAIN_HEADING_STRIP_PT)
  heading <- msp_page_text(SORTED_CHAIN_HEADING, centre, SORTED_CHAIN_HEADING_BASELINE_PT,
    SORTED_CHAIN_HEADING_PT, face = "bold", hjust = .5)
  at <- function(sex, zone, k) d$mean_log2[d$sex == sex & d$zone == zone & d$C == k]
  message(sprintf("6I: C16 female %.2f / %.2f, male %.2f / %.2f (PC / PP); C22 female %.2f / %.2f, male %.2f / %.2f",
    at("Female", "PC", 16), at("Female", "PP", 16), at("Male", "PC", 16), at("Male", "PP", 16),
    at("Female", "PC", 22), at("Female", "PP", 22), at("Male", "PC", 22), at("Male", "PP", 22)))
  message(sprintf("6I tints: %s; heading %.2f pt wide, centred at %.2f on a %g pt page",
    paste(sprintf("%s %s %g-%g %s", bands$gene, bands$sex, bands$from, bands$to, bands$tint), collapse = "; "),
    heading_width, centre, page[["width"]]))
  msp_panel(msp_page(page[["width"]], page[["height"]], list(heading), plot, region), result,
    msp_page_mm(page[["width"]]), msp_page_mm(page[["height"]]))
}
