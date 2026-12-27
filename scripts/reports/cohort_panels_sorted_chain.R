# Figure 6I: the N-acyl chain axis of Figures 4H and S12C inside each zone of the sorted hepatocytes.
#
# Profiles: sample-median-centred log2 raw areas of both ion modes, the profiles of the lipidome-wide fits
# saved with S22D (sorted_lipid_sources), reduced to the chain-resolved sphingolipids
# (scripts/core/n_acyl_chain.R).
# Per species: limma, male against female, on the ten samples of one zone, with the empirical Bayes
# moderation over every species of that ion mode, as the within-zone metabolite fits of S22C are made.
# The chain axis is the median t of the species of each N-acyl chain length, for lengths carried by at
# least three species.
# Per chain length, with the mouse as the unit: the mean of its species in each sample. Sex inside a zone
# is a pooled-variance t-test of five male against five female mice. Zonation inside a sex is a paired
# t-test on the per-mouse log2 PC / PP. The sex x zone interaction compares the male and the female log2
# PC / PP by a pooled-variance t-test and by the exact test over all 252 relabellings of sex, as in S22D.
# BH over the chain lengths, separately for each of these tests.
# Sign: every sex effect here is male minus female, the direction of Figures 4H and S12C. The
# lipidome-wide fits saved with S22D are female minus male.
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
  list(chain_axis = axis, chain_axis_vs_fcg = agreement, chain_set_tests = tests, chain_set_per_mouse = per_mouse,
    chain_species_sex_within_zone = species)
}

# One curve for each zone, in the four colours of the zonation panels: dark for pericentral and light for
# periportal, red where the species of a chain length are higher in females and blue where they are higher
# in males.
sorted_chain_axis_panel <- function(path, fcg_axis = SORTED_CHAIN_FCG_AXIS) {
  result <- sorted_chain_axis(path, fcg_axis)
  palette <- get_color_palette("zonation_gonad")
  d <- result$chain_axis
  d$zone <- factor(d$zone, levels = c("PC", "PP"))
  d$colour <- unname(palette[paste0(ifelse(d$median_t > 0, "T", "O"), d$zone)])
  line <- c(PC = "grey25", PP = "grey62")
  named <- data.frame(C = c(16, 22), label = c("C16", "C22"),
    y = c(min(d$median_t[d$C == 16]) - 1.5, max(d$median_t[d$C == 22]) + 1.5))
  # The enzyme of the panel beside this one, named under the chain length it makes, so that the two
  # panels are read as one statement: Cers6 is the C16 ceramide synthase, it is lower in gonadal
  # males in both zones (6H), and the C16 species are lower in males in both zones here.
  enzyme <- data.frame(C = 16, y = named$y[named$C == 16] - 1.5, label = "Cers6")
  range <- c(-11.5, 9)
  stopifnot("A value or label of Figure 6I is outside its axis" =
    min(d$median_t, named$y, enzyme$y) > range[1L] + .5 && max(d$median_t, named$y) < range[2L] - .5)
  plot <- ggplot2::ggplot(d, ggplot2::aes(C, median_t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .2, linetype = "dashed") +
    ggplot2::geom_line(ggplot2::aes(group = zone, colour = unname(line[as.character(zone)])), linewidth = .3) +
    ggplot2::geom_point(ggplot2::aes(colour = colour), shape = 16, size = 1.5) +
    ggplot2::geom_text(data = named, ggplot2::aes(C, y, label = label), size = 7, size.unit = "pt", fontface = "bold",
      family = manuscript_panel_font) +
    ggplot2::geom_text(data = enzyme, ggplot2::aes(C, y, label = label), size = 7, size.unit = "pt",
      fontface = "bold.italic", family = manuscript_panel_font) +
    ggplot2::annotate("text", x = 26.8, y = c(7.9, 6.2), hjust = 1, size = 7, size.unit = "pt", family = manuscript_panel_font,
      colour = unname(line), label = c("pericentral", "periportal")) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(limits = c(15, 27), breaks = seq(16, 26, 2), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = range, breaks = c(-10, -5, 0, 5), labels = scales::label_number(style_negative = "minus"),
      expand = c(0, 0)) +
    ggplot2::labs(x = "**N-acyl chain length** (carbons)", y = "**Male \u2212 female** (median t)") +
    msp_theme(7) + msp_markdown_titles(c("x", "y"))
  message(sprintf("6I: C16 median t %.2f pericentral, %.2f periportal; C22 %.2f, %.2f",
    d$median_t[d$zone == "PC" & d$C == 16], d$median_t[d$zone == "PP" & d$C == 16],
    d$median_t[d$zone == "PC" & d$C == 22], d$median_t[d$zone == "PP" & d$C == 22]))
  msp_panel(plot, result, 62, 61.74)
}
