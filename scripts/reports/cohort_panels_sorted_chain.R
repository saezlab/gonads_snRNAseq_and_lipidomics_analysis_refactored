# Figure S17H: the N-acyl chain axis of Figures 3J and S7D inside each gonadal sex and zone of the
# sorted hepatocytes.
#
# Profiles: sample-median-centred log2 raw areas of both ion modes, the profiles of the lipidome-wide fits
# saved with S15E (sorted_lipid_sources), reduced to the chain-resolved sphingolipids
# (scripts/core/n_acyl_chain.R).
# Per species: limma, male against female, on the ten samples of one zone, with the empirical Bayes
# moderation over every species of that ion mode, as the within-zone metabolite fits of S15A are made.
# The chain axis is the median t of the species of each N-acyl chain length, for lengths carried by at
# least three species. C14 is below that rule, not undetected: one N-acyl-resolved C14 species,
# Cer(18:1;O2/14:0), is measured in all 20 fractions, so the axis starts at C16 and marks nothing at C14.
# Per chain length, with the mouse as the unit: the mean of its species in each sample. Sex inside a zone
# is a pooled-variance t-test of five male against five female mice. Zonation inside a sex is a paired
# t-test on the per-mouse log2 PC / PP. The sex x zone interaction compares the male and the female log2
# PC / PP by a pooled-variance t-test and by the exact test over all 252 relabellings of sex, as in S15E.
# BH over the chain lengths, separately for each of these tests.
# Sign: every sex effect here is male minus female, the direction of Figures 3J and S7D. The
# lipidome-wide fits saved with S15E are female minus male.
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
    "A drawn group of Figure S17H is not five mice" = all(groups$n == 5L))

  # What Figure S17H and the text say, so that a change in the data stops here.
  at <- function(set) tests[tests$set == set, ]
  median_t <- function(zone, k) axis$median_t[axis$zone == zone & axis$C == k]
  stopifnot("Figure S17H expects eight chain lengths, 9 C16 and 15 C22 species" =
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
#        knockdown arms, and old Figure 3G already reports its own set as "C24+ N-acyl vs Other N-acyl,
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
# gene:    named on its band, bold italic 7 pt, in the band's own full colour.
# carbons: the drawn chain lengths the knockdown set maps onto; checked against the band and the data.
# band:    the stretch of the x axis the tint covers.
# sex:     the enzyme's own measured sex bias in hepatocytes (Table S15), which gives the colour.
SORTED_CHAIN_ENZYMES <- data.frame(
  gene = c("Cers6", "Elovl1"), sex = c("Ovaries", "Testes"),
  from = c(SORTED_CHAIN_CERS6_BAND[1L], SORTED_CHAIN_ELOVL1_BAND[1L]),
  to = c(SORTED_CHAIN_CERS6_BAND[2L], SORTED_CHAIN_ELOVL1_BAND[2L]), stringsAsFactors = FALSE)
SORTED_CHAIN_ENZYMES$carbons <- list(SORTED_CHAIN_CERS6_CARBONS, SORTED_CHAIN_ELOVL1_CARBONS)
SORTED_CHAIN_ENZYMES$colour <- unname(GONADAL_COLORS[SORTED_CHAIN_ENZYMES$sex])
# The tint of Elovl1 is a neutral gray (James, 31 December 2026): in the blue of the enzyme's male bias it was easily
# misread, because the C24-C26 lipids drawn on it are female-biased. It says only which lengths Elovl1 makes. This
# replaces what the notes above say about its color; its name keeps the color of the enzyme's bias.
SORTED_CHAIN_ENZYMES$tint <- vapply(c(SORTED_CHAIN_ENZYMES$colour[1L], "grey40"), sorted_chain_tint, "", USE.NAMES = FALSE)
# The heading James asked for over this panel on 28 December 2026 - "write 'Spatially sorted
# hepatocytes' above J" - and the strip of the page it is drawn in. It is paid for in HEIGHT, not
# width (James: "make the pannel a bit shorter to accomodate it"), exactly as Figure 4E carries
# XENIUM: the PAGE keeps the row's height, because the row shares one bottom edge, and the PLOT inside it
# gets shorter by SORTED_CHAIN_HEADING_STRIP_PT.
# 10 pt Arial Bold since 28 December 2026: James asked for this heading to be "2pt bigger than the y axis
# title", and msp_theme()'s axis titles are 8 pt. It was 12 pt, the size Figure 4's XENIUM and SPATIAL
# LIPIDOMICS headings are set at, and the rule that assay headings are ONE size across the paper was
# dropped to answer him rather than carried to Figure 5: ANSWERED 28 December 2026, "5I alone at 10 pt",
# so Figure 4's two headings stay at 12. 8 pt since 30 December 2026 (James: "make I bold heading at top
# smaller"), the size of the axis titles and of Figure 3's headings; the plot below keeps its place. At 10 pt the string is narrower than the 162.72 pt it measured
# at 12, so it still fits this page on one line; the width is measured on the device below rather than
# trusted, so a longer heading fails the build instead of running off the page.
SORTED_CHAIN_HEADING <- "Spatially sorted hepatocytes"
SORTED_CHAIN_HEADING_PT <- 9  # the size of every heading in the figures (James, 31 December 2026)
SORTED_CHAIN_HEADING_BASELINE_PT <- 10.51
SORTED_CHAIN_HEADING_STRIP_PT <- 15
# The height both enzyme names stand at, on their tints and clear of every star, in units of the y axis.
SORTED_CHAIN_NAME_Y <- 2.1
# The key of the two curves: PC and PP, each in its own curve's grey, at the top of the plot between the two tints,
# both centered on x = 20.5 (James). PC stands on the line of the enzyme names.
SORTED_CHAIN_KEY <- data.frame(zone = c("PC", "PP"), label = c("PC", "PP"),
  C = 20.5, y = c(SORTED_CHAIN_NAME_Y, SORTED_CHAIN_NAME_Y - .5), stringsAsFactors = FALSE)
# One size for every mark, since 27 December 2026. Between the 1.1 pt of the de-emphasised marks and
# the 2.5 pt of the emphasised ones, so neither the tinted nor the untinted region changed weight much.
SORTED_CHAIN_POINT_PT <- 1.5
# The significance stars, from 28 December 2026: bigger than the 9 pt of the band stars they replace
# (James: "make the asterisks bigger"), and the fraction of that type size the glyph's ink actually
# stands, which is what the star is spaced above its mark by. An asterisk is drawn well inside its line
# box, so the ink is measured as a fraction of the size rather than taken as the line height.
SORTED_CHAIN_STAR_PT <- 11
SORTED_CHAIN_STAR_INK <- .33
# The one chain length whose sex effect is not significant in either zone (q = 0.89 pericentral and 0.86
# periportal) and therefore carries no star. It is named here because the legend names it: the gap over
# C20 is what tells the reader the stars are a test and not decoration.
SORTED_CHAIN_UNSTARRED_CARBONS <- 20L
# How much of a colour the connecting lines keep. Blended solid against white rather than drawn with
# an alpha, so that nothing on the page is transparent and two curves crossing do not darken each other.
# The blend was made heavier on 27 December 2026, when the panel drew four coloured curves; the two grey
# zone curves of 28 December keep it, so the one weight of line serves both arrangements. It is asserted
# below that the blended pericentral tone is still darker than the full periportal one, so that
# pericentral reads as the darker zone everywhere on the page. The ordering is measured as relative
# luminance, which is also what separated the red pair when the curves were coloured.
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
# 28 December 2026, when that cartoon left Figure 5 for Figure 4F and the row came down from four
# panels to three: the width it gives back goes into the row's spacing and into this page and S17G's.
# The panel was Figure 5I from 28 to 31 December 2026, when the row went to Figure S17.
# 193 x 199 pt since 29 December 2026, when Figure 5's three rows were set to one height.
# It is REDRAWN at every one of those sizes, never scaled: the type, the ticks and the marks keep
# their own sizes and the twelve carbons of the x axis are simply laid across more or less paper.
SORTED_CHAIN_PAGE_PT <- c(width = 193, height = 199)

# ONE CURVE PER ZONE ON A DIFFERENCE AXIS, SINCE 28 DECEMBER 2026. James: "change the y axis to
# male-female or whichever measure will better show off the significant m vs f differences, which are not
# super obvious right now". Between 27 and 28 December the panel drew four absolute-abundance curves, one
# per gonadal sex and zone, so that each group could be read on its own; the sex effect was then the gap
# between the two curves of a zone, which the reader had to take by eye from two near-parallel lines. The
# axis is the male-minus-female difference again, as it was before 27 December:
#   every point IS the sex effect, so an asterisk above a point says that point differs from zero and
#     needs no sentence of legend to explain what it is over;
#   the two curves cross zero - C16 and C18 are female-high, C22 male-high - so the chain-length axis
#     shows itself instead of being inferred from the distance between two curves.
# WHAT IT COSTS, and the legend has to carry it: each group's own level is no longer on the page, and
# neither is the zonation comparison inside one sex. Both are in the panel's own saved tables
# (chain_set_group_means and the zone_* columns of chain_set_tests) and S15E draws the zone contrast.
#
# THE COLOURS ARE THE TWO ZONES, NOT THE TWO SEXES, and that is forced rather than chosen: a difference
# axis has differenced the sexes away, so there is no ovaries red or testes blue left to draw. They are
# grey25 and grey62, the pair this panel used for its zones until 27 December, which cannot be mistaken
# for the paper's red and blue. Figure S17G beside it still keys the four sex x zone colours for the panels
# that draw groups; this one names its two curves on the page, SORTED_CHAIN_KEY.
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
# TWO THINGS, TWO MARKS, ON THE BAND: THE TINT AND THE NAME. James, on 27 December 2026: "put a
# significance star where Cers6 currently is and move the Cers6 to the right of the grey tint". Until
# then the name stood at the tint's left edge, inside it, so that "the name and the region it names
# begin together" - and it was the only thing written over the band, which left the band carrying both
# the attribution and, by implication, whatever the reader took the emphasis to mean. The jobs are
# separate and each has its own mark:
#   the TINT carries the attribution - this stretch of the axis is the one the enzyme acts on, in the
#     colour of that enzyme's own sex bias;
#   the NAME stands at the top of the tint, in the same red or blue at full strength, clear of every
#     mark and star (James, 28 December 2026: "move the Cers6 and Elovl1 onto the tints and red/blue
#     respectively"). Until then it stood in black beside the band.
#
# THE STARS LEFT THE BANDS FOR THE POINTS ON 28 DECEMBER 2026. James: "make the asterisks bigger and
# directly above the pink points with a significant difference (more than 2 if needed)". While the axis
# drew four absolute curves there was nothing for a star to stand over - significance is a statement
# about a difference, and no point on the page was one - so the panel carried one star per tinted band
# instead. On the difference axis every point IS the sex effect, so the star goes where the thing it
# tests is drawn, one per chain length, directly above the higher of that length's two zone points.
#   WHAT A STAR MEANS, defined in the legend and nowhere on the page: the sex effect at that chain
#     length is significant in BOTH zones, q <= 0.05, five female against five male mice. Seven of the
#     eight lengths carry one; C20 is the one that does not (q = 0.89 and 0.86), and the gap over it is
#     the panel's own control.
#   WHY ONE STAR AND NOT TWO PER LENGTH: the two zones agree at every length - either both are
#     significant or neither is - so a star per zone would print the same fact twice, 10.2 pt apart on a
#     difference of 0.3 log2. The agreement is asserted below rather than assumed: if a length is ever
#     significant in one zone alone the build stops, because this glyph would then say more than the
#     data does.
#   IT IS EMPHATICALLY NOT A SEX x ZONE INTERACTION - no chain length reaches significance on that term,
#     C16 included (its interaction q is 0.18, the smallest in the panel) - and that is asserted too, so
#     the legend cannot quietly come to disagree with the data.
# It is still not a ladder: the stars stand at the height of their own points, which is the quantity the
# panel is about, and not on a rising rail that would invite the reader to rank chain lengths.
#
# The connecting lines keep the blended tone, because no segment of a line lies inside a single chain
# length and a line at full strength would compete with the marks it joins. It is asserted below that
# the blended pericentral tone is still darker than the full periportal one, so that pericentral reads
# as the darker zone everywhere on the page.
#
# Nothing is dropped or clipped - the whole axis is still drawn and both curves can be followed.
#
# The two curves are keyed by their zone names, written in the curves' own greys.
#
# The plot without the two names and the stars, which is what the panel's rectangle is measured on: the
# rectangle is set by the axis furniture and the page, never by what is placed inside it, and the stars
# cannot be placed until it is known how many points of the y axis a point of the page is.
sorted_chain_base_plot <- function(d, bands, context, range) {
  ggplot2::ggplot(d, ggplot2::aes(C, value)) +
    # The attributed ranges, drawn first so that every mark, line and tick sits over them.
    ggplot2::geom_rect(data = bands, ggplot2::aes(xmin = from, xmax = to, fill = tint),
      ymin = range[1L], ymax = range[2L], inherit.aes = FALSE, colour = NA) +
    ggplot2::scale_fill_identity() +
    ggplot2::geom_hline(yintercept = 0, linewidth = .2, linetype = "dashed") +
    ggplot2::geom_line(ggplot2::aes(group = zone, colour = unname(context[zone])), linewidth = .3) +
    ggplot2::geom_point(ggplot2::aes(colour = colour), size = SORTED_CHAIN_POINT_PT, shape = 16) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(limits = c(15, 27), breaks = seq(16, 26, 2), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = range, breaks = c(-2, 0, 2), labels = scales::label_number(style_negative = "minus"),
      expand = c(0, 0)) +
    ggplot2::labs(x = "N-acyl chain length (carbons)", y = "Relative abundance (log2 ratio)") +
    # The row's own type size: S17F and S17G set msp_theme() too, which is 8 pt titles and 6.4 pt ticks.
    # At 7 pt this panel's ticks fell to 5.6 pt, under the first submission's 6-6.4 pt band.
    msp_theme()
}

sorted_chain_axis_panel <- function(path, fcg_axis = SORTED_CHAIN_FCG_AXIS) {
  result <- sorted_chain_axis(path, fcg_axis)
  tests <- result$chain_set_tests
  # The two drawn curves: the male-minus-female difference of the two group means in each zone. It is read
  # from the test table rather than differenced here, so the value under a star and the q the star is drawn
  # from are one number; sorted_chain_axis() asserts that this is the same quantity as the difference
  # between the group means it also saves, so neither table can drift from the page.
  d <- rbind(
    data.frame(C = tests$C, zone = "PC", value = tests$sex_PC_male_minus_female, q = tests$sex_PC_q),
    data.frame(C = tests$C, zone = "PP", value = tests$sex_PP_male_minus_female, q = tests$sex_PP_q))
  full <- c(PC = "grey25", PP = "grey62")
  context <- stats::setNames(sorted_chain_context(full), names(full))
  d$emphasised <- d$C == SORTED_CHAIN_CERS6_CARBONS
  d$colour <- unname(full[d$zone])
  d$significant <- d$q <= .05
  range <- c(-3.1, 2.5)
  bands <- SORTED_CHAIN_ENZYMES
  # Each name is centred on its own band. How wide it is in carbons is measured on the page's own
  # rectangle below, so that it is known to stay inside the tint.
  bands$name_C <- (bands$from + bands$to) / 2
  key <- SORTED_CHAIN_KEY
  key$colour <- unname(full[key$zone])
  # The page, and the plot's own rectangle inside it, measured on the device rather than guessed: the star
  # above a point and the clearance under a name are settled in PAGE POINTS - the rise of a star is a
  # property of the mark it stands over, not of the axis it is drawn on - and `per_unit` is what converts
  # them into the units of the y axis. The plot is built once without its text for the measurement; the
  # rectangle cannot depend on marks placed inside it.
  page <- SORTED_CHAIN_PAGE_PT
  region <- c(0, SORTED_CHAIN_HEADING_STRIP_PT, page[["width"]],
    page[["height"]] - SORTED_CHAIN_HEADING_STRIP_PT)
  base <- sorted_chain_base_plot(d, bands, context, range)
  rect <- msp_panel_rect_pt(base, region[3L], region[4L])
  per_unit <- rect$height / diff(range)
  per_carbon <- rect$width / 12
  text_carbons <- function(label, italic) systemfonts::string_width(label, family = manuscript_panel_font,
    size = 7, italic = italic, weight = "bold", res = 7200) / 100 / per_carbon
  bands$name_carbons <- text_carbons(bands$gene, TRUE)
  key$from <- key$C - text_carbons(key$label, FALSE) / 2
  key$to <- key$C + text_carbons(key$label, FALSE) / 2
  half_line <- .5 * 7 / per_unit
  # ONE STAR PER CHAIN LENGTH, over the higher of its two zone points, when the sex effect is significant
  # in both zones. The rise is the mark's own radius - geom_point sizes a mark in millimetres - plus a
  # point and a half of air and half the ink of the glyph, so the star clears the mark it belongs to by
  # the same amount everywhere on the axis. vjust .8 puts the GLYPH, not the centre of its box, at that
  # height: an asterisk's ink sits at the top of its box, so a centred box would leave it floating.
  star_ink <- SORTED_CHAIN_STAR_INK * SORTED_CHAIN_STAR_PT
  star_rise <- (SORTED_CHAIN_POINT_PT * 72 / 25.4 / 2 + 1.5 + star_ink / 2) / per_unit
  agree <- tapply(d$significant, d$C, function(x) length(unique(x)) == 1L)
  starred <- stats::aggregate(list(value = d$value), list(C = d$C), max)
  starred$significant <- tapply(d$significant, d$C, all)[as.character(starred$C)]
  starred <- starred[starred$significant, , drop = FALSE]
  starred$y <- starred$value + star_rise
  # The top of the ink at each chain length - the mark, or the star over it - so that a name written
  # over this stretch of the axis can be shown to clear both.
  d$ink_top <- d$value + ifelse(d$C %in% starred$C, star_rise + star_ink / 2 / per_unit,
    SORTED_CHAIN_POINT_PT * 72 / 25.4 / 2 / per_unit)
  # Where a curve or a star comes closest under the key, taken along its straight segments and not only at its points.
  under_key <- unlist(lapply(names(full), function(zone) {
    one <- d[d$zone == zone, ]
    stats::approx(one$C, one$value, seq(min(key$from) - .3, max(key$to) + .3, .05))$y
  }))
  # What each starred length asserts, read from the panel's own tests and not from the legend: the sex
  # effect is significant in BOTH zones, over five female against five male mice.
  starred_rows <- tests[tests$C %in% starred$C, ]
  significant <- nrow(starred_rows) > 0L && all(starred_rows$sex_PC_q <= .05) &&
    all(starred_rows$sex_PP_q <= .05) && all(starred_rows$n_female == 5L) && all(starred_rows$n_male == 5L)
  tint_luminance <- vapply(bands$tint, sorted_chain_luminance, 0, USE.NAMES = FALSE)
  stopifnot("Figure S17H no longer draws both zones at the chain length Cers6 makes" = sum(d$emphasised) == 2L,
    "Figure S17H's blended pericentral curve is no longer darker than its periportal one" =
      sorted_chain_luminance(context[["PC"]]) < sorted_chain_luminance(full[["PP"]]) &&
      sorted_chain_luminance(full[["PC"]]) < sorted_chain_luminance(context[["PP"]]),
    # A tint is the panel's only claim about which lengths its enzyme acts on, so it has to hold
    # exactly the lengths that enzyme's prespecified knockdown set maps onto and no other drawn one.
    "A tinted range of Figure S17H no longer holds exactly the chain lengths its enzyme makes" =
      all(vapply(seq_len(nrow(bands)), function(i) identical(
        sort(unique(d$C[d$C > bands$from[i] & d$C < bands$to[i]])), as.integer(bands$carbons[[i]])),
        logical(1L))),
    "A tinted range of Figure S17H is not inside its axis" = all(bands$from >= 15 & bands$to <= 27),
    "The two tinted ranges of Figure S17H overlap" = bands$to[1L] <= bands$from[2L],
    # Both tints have to stay the palest thing on the page: a band that reads as heavily as a curve
    # would be taken for data rather than for ground, and with two of them in the paper's own red and
    # blue that is the way this device fails. Measured as relative luminance against every curve
    # colour and every blended line tone the page draws.
    "A tint of Figure S17H is no longer paler than every curve drawn over it" =
      min(tint_luminance) > max(vapply(c(full, context), sorted_chain_luminance, 0)) + 40,
    "A value of Figure S17H is outside its axis" =
      min(d$value) > range[1L] + .2 && max(d$ink_top) < range[2L] - .2,
    "A name of Figure S17H does not fit inside its own tint" =
      all(bands$name_carbons < bands$to - bands$from - .2),
    "A name of Figure S17H sits on a drawn value or runs off the top of its axis" =
      SORTED_CHAIN_NAME_Y + half_line < range[2L] &&
      max(d$ink_top[d$C > bands$from[1L] & d$C < bands$to[1L] | d$C > bands$from[2L]]) <
        SORTED_CHAIN_NAME_Y - half_line,
    "The key of Figure S17H touches a curve, a tint or the top of its axis" =
      max(under_key, d$ink_top[d$C > min(key$from) - .3 & d$C < max(key$to) + .3]) < min(key$y) - half_line &&
      min(key$from) > bands$to[1L] && max(key$to) < bands$from[2L] && max(key$y) + half_line < range[2L],
    # If a starred length stops being significant in either zone, the glyph becomes a lie and the build
    # stops rather than drawing it.
    "Figure S17H stars a chain length whose sex effect is no longer significant in both zones" = significant,
    # One star per length says "significant in both zones", so the two zones have to agree at every
    # length. If one ever disagrees, the glyph would claim more than the tests support.
    "The two zones of Figure S17H no longer agree on which chain lengths are significant" = all(agree),
    "Figure S17H no longer stars the seven chain lengths its legend names" = nrow(starred) == 7L &&
      !(SORTED_CHAIN_UNSTARRED_CARBONS %in% starred$C),
    # The legend says, in as many words, that no sex x zone interaction is significant at any chain
    # length. If one ever is, a star over a point would be read as that interaction, so stop here
    # rather than let the panel and its legend drift apart.
    "A sex x zone interaction of Figure S17H is now significant, so its stars would be misread" =
      min(tests$sex_by_zone_q) > .05)
  plot <- base +
    # The names, bold italic, on their tints and in the full colour each tint is a wash of: the colour is
    # the enzyme's own sex bias, and no curve of this panel is red or blue.
    ggplot2::geom_text(data = bands, ggplot2::aes(name_C, SORTED_CHAIN_NAME_Y, label = gene, colour = colour),
      inherit.aes = FALSE, size = 7, size.unit = "pt", fontface = "bold.italic",
      family = manuscript_panel_font) +
    ggplot2::geom_text(data = key, ggplot2::aes(C, y, label = label, colour = colour), hjust = .5,
      inherit.aes = FALSE, size = 7, size.unit = "pt", fontface = "bold", family = manuscript_panel_font) +
    # One star per starred chain length, over the higher of its two points. It is set at
    # SORTED_CHAIN_STAR_PT, bigger than the 9 pt the band stars were (James, 28 December 2026: "make the
    # asterisks bigger"), because its ink is small for its type size; vjust .8 puts the ink, not the box,
    # at the height placed above.
    ggplot2::geom_text(data = starred, ggplot2::aes(C, y), label = "*", inherit.aes = FALSE,
      size = SORTED_CHAIN_STAR_PT, size.unit = "pt", hjust = .5, vjust = .8,
      family = manuscript_panel_font)
  # The heading, in the strip the plot gives up at the top of the SAME page. CENTRED OVER THE X AXIS,
  # since 28 December 2026 (James: "make it smaller... and centred above the x axis"). It was centred on
  # the PAGE until then, on the argument that the heading names the whole panel and the panel is the
  # page, unlike Figure 4E's XENIUM, which names the assay one scatter was made on and is hung on that
  # scatter's own zero. The page is not what the reader sees, though: the y axis title and its tick
  # labels take 25 pt off the left of it and nothing balances them on the right, so a heading centred on
  # the page stands visibly right of the plot it names. It is centred on the plotting rectangle measured
  # above, which is the x axis's own extent, so the inset is the real axis furniture and not a guess.
  # string_width() rounds to whole device pixels, which at the default res = 72 is a whole point, so it
  # is asked at a hundred times that resolution for Arial Bold's true advance.
  centre <- region[1L] + rect$left + rect$width / 2
  heading_width <- systemfonts::string_width(SORTED_CHAIN_HEADING, family = manuscript_panel_font,
    size = SORTED_CHAIN_HEADING_PT, weight = "bold", res = 7200) / 100
  edges <- centre - .5 * heading_width + c(0, heading_width)
  stopifnot(
    "Figure S17H's heading is not centred over its x axis" =
      abs(mean(edges) - (region[1L] + rect$left + rect$width / 2)) < .05,
    "Figure S17H's heading runs off its page; set it over two lines rather than below its 9 pt" =
      edges[1L] > 0 && edges[2L] < page[["width"]],
    # The page must not change height: S17F, S17G and this panel share one top and one bottom edge in the
    # row, so the heading is paid for out of the PLOT and never out of the page.
    "Figure S17H's heading has been taken out of the page instead of out of the plot" =
      page[["height"]] == 199 && region[2L] + region[4L] == page[["height"]],
    "Figure S17H's heading does not clear the plot below it" =
      SORTED_CHAIN_HEADING_BASELINE_PT + .3 * SORTED_CHAIN_HEADING_PT <= SORTED_CHAIN_HEADING_STRIP_PT)
  heading <- msp_page_text(SORTED_CHAIN_HEADING, centre, SORTED_CHAIN_HEADING_BASELINE_PT,
    SORTED_CHAIN_HEADING_PT, face = "bold", hjust = .5)
  # Which end of the y axis is which sex: the drawn value is the male minus the female mean (asserted in
  # sorted_chain_axis()), so male stands at the top end and female at the bottom end, left of the tick labels, their
  # ink level with the ends of the axis. 9.5 pt, the size of every sex symbol set with type.
  symbol_x <- rect$left - 2.27 - 1.76 - msp_width_pt("\u22122", 7) - 4.6
  axis_top <- region[2L] + rect$top
  sexes <- list(
    msp_page_text("\u2642", symbol_x, axis_top + 1441 / 2048 * MSP_INLINE_SEX_PT, MSP_INLINE_SEX_PT, GONADAL_COLORS[["Testes"]], hjust = .5),
    msp_page_text("\u2640", symbol_x, axis_top + rect$height - 439 / 2048 * MSP_INLINE_SEX_PT, MSP_INLINE_SEX_PT, GONADAL_COLORS[["Ovaries"]], hjust = .5))
  stopifnot("A sex symbol of Figure S17H runs off its page" = symbol_x > 4)
  at <- function(zone, k) d$value[d$zone == zone & d$C == k]
  message(sprintf("S17H: male minus female %.2f / %.2f at C16, %.2f / %.2f at C22 (PC / PP); stars at %s",
    at("PC", 16), at("PP", 16), at("PC", 22), at("PP", 22), paste0("C", starred$C, collapse = ", ")))
  message(sprintf("S17H: star %g pt, %.2f pt above its mark; plot rectangle %.2f pt wide from %.2f, %.2f pt per log2",
    SORTED_CHAIN_STAR_PT, star_rise * per_unit, rect$width, rect$left, per_unit))
  message(sprintf("S17H tints: %s; heading %.2f pt wide, centred at %.2f on a %g pt page",
    paste(sprintf("%s %s %g-%g %s", bands$gene, bands$sex, bands$from, bands$to, bands$tint), collapse = "; "),
    heading_width, centre, page[["width"]]))
  msp_panel(msp_page(page[["width"]], page[["height"]], c(list(heading), sexes), plot, region), result,
    msp_page_mm(page[["width"]]), msp_page_mm(page[["height"]]))
}
