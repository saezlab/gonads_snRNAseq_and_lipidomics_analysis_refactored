# Figures 1J and S2F, and the Figure 3A chain panel, from the rebuilt human plasma
# lipid comparison.
# Figure 1 ends at the class panel, 1J; the sphingolipid chain panel this file also draws is
# Figure 3A. Figure S2F carries both scatters and the bar form of the class panel.
# Every sex contrast drawn here is labelled "male / female", singular and without "gonadal": sex
# rather than gender throughout the paper, and the legend carries the gonadal/chromosomal
# distinction. The menopause columns keep their own wording.
suppressPackageStartupMessages(source("scripts/core/beyene_plasma_lipidomics.R", local = TRUE))
source("scripts/core/lipid_classes.R", local = TRUE)  # lipid_class_min_species

plasma_scatter_data <- function(matched, contrast, supplementary = FALSE) {
  points <- data.frame(lipid = matched$lipid, fcg_log2FC = matched$fcg_log2FC,
    human_log2FC = matched[[paste0("human_", contrast, "_log2")]],
    agree = matched[[paste0("agree_", contrast)]], contrast = contrast)
  points$direction <- ifelse(points$agree & points$fcg_log2FC != 0,
    ifelse(points$fcg_log2FC > 0, "positive", "negative"), "discordant")
  # Retain the original S2F test for untied ranks and the Figure 1J asymptotic test.
  use_as89 <- supplementary && !anyDuplicated(points$fcg_log2FC) && !anyDuplicated(points$human_log2FC)
  test <- stats::cor.test(points$fcg_log2FC, points$human_log2FC, method = "spearman", exact = use_as89)
  list(points = points, statistics = data.frame(contrast = contrast, n = nrow(points), rho = unname(test$estimate),
    p_spearman = test$p.value, spearman_p_method = if (use_as89) "AS89" else "asymptotic_t",
    n_agree = sum(points$agree), agree_pct = 100 * mean(points$agree)))
}

plasma_scatter_plot <- function(data, palette, supplementary = FALSE) {
  stats <- data$statistics
  meno <- stats$contrast == "meno"
  # Bold-keyword, two-line axis titles and dashed zero lines follow first-submission Figure 1C-D.
  y <- if (meno) msp_axis_title("Human plasma", "menopause effect (log2FC)", TRUE) else
    msp_axis_title("Human plasma", "sex bias (log2FC)", TRUE)
  title <- if (meno) "Menopause (ages 40–60)" else "Human sex"
  annotation <- if (supplementary) {
    p <- if (stats$p_spearman < .001) "p < 0.001" else sprintf("p = %.2g", stats$p_spearman)
    sprintf("n = %d, ρ = %.2f\n%s, %.0f%% agree", stats$n, stats$rho, p, stats$agree_pct)
  } else {
    sprintf("ρ = %.2f\n%.0f%% agree", stats$rho, stats$agree_pct)
  }
  ggplot2::ggplot(data$points, ggplot2::aes(fcg_log2FC, human_log2FC)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey32", linewidth = .24) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32", linewidth = .24) +
    ggplot2::geom_point(ggplot2::aes(colour = direction), size = .75, stroke = 0, alpha = .9) +
    ggplot2::annotate("text", label = annotation, x = -Inf, y = Inf, hjust = -.06, vjust = 1.12,
      size = 7 / ggplot2::.pt, family = manuscript_panel_font) +
    ggplot2::scale_colour_manual(values = c(palette, discordant = "grey73"), guide = "none") +
    ggplot2::scale_x_continuous(n.breaks = 4) +
    ggplot2::scale_y_continuous(breaks = scales::breaks_extended(n = 4),
      expand = ggplot2::expansion(mult = c(.05, if (supplementary) .44 else .26))) +
    ggplot2::labs(x = msp_axis_title("Mouse liver", "gonadal sex bias (log2FC)", TRUE), y = y,
      title = if (supplementary) title) +
    msp_theme(if (supplementary) 7 else 7.5) + msp_markdown_titles() +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 8, hjust = .5))
}

# Every sphingolipid class in the matched table. They share the sphingoid backbone, so the same
# N-acyl inference applies to all of them, and pooling them is what makes the panel readable:
# 70 matched compositions rather than SM's 26, over the same bins. It does not manufacture the
# chain-length trend, which has the same sign in each class on its own (mouse log2FC against
# N-acyl, Spearman rho: Cer +0.26 of 31, SM +0.15 of 26, HexCer +0.53 of 7). The highlighted bins
# are the ones the figure has always marked, C22 in mouse liver and C24 in human plasma, and both
# are still positive, which is what the assertion below checks. On the AusDiab-only match of
# 27 December 2026 C22 is no longer the largest mouse bin: C21 reaches +0.81 on three species
# against C22's +0.55 on ten, so C22 is the highest bin that rests on more than a handful rather
# than the highest bin outright. The human maximum is still C24, now 12 species against 2.
plasma_sphingolipid_classes <- c("Cer", "SM", "HexCer", "Hex2Cer", "Hex3Cer", "GM3")

plasma_sphingolipid_panel <- function(matched, palette, supplementary = FALSE) {
  species <- matched[matched$class %in% plasma_sphingolipid_classes,
    c("lipid", "class", "fcg_log2FC", "human_sex_log2", "human_meno_log2")]
  stopifnot(nrow(species) == 70L, all(grepl("^[A-Za-z0-9-]+ [0-9]+:[0-9]+;O2$", species$lipid)))
  species$n_acyl <- as.integer(sub("^[A-Za-z0-9-]+ ([0-9]+):.*$", "\\1", species$lipid)) - 18L
  stopifnot(all(species$n_acyl %in% 14:28))
  # No figure says testes/ovaries; the lower case matches the
  # human strips beside it. Factor levels and column names are untouched, so no result moves.
  contrasts <- c(mouse = "Mouse liver\nmale / female", sex = "Human plasma\nmale / female",
    meno = "Human plasma\npost / pre")
  if (supplementary) {
    species <- species[grepl("^[A-Za-z0-9-]+ [0-9]+:1;O2$", species$lipid), ]   # one total double bond
    stopifnot(nrow(species) == 38L)
  } else {
    contrasts <- contrasts[c("mouse", "sex")]
  }
  # 20 December 2026: one point per matched sum composition. A bar averaged 1-3 compositions and 4 of
  # the 11 bins held a single species, which the bar form hid. The bin means and the grey bands over
  # the C22 and C24 bins were dropped the same day: with every species shown the panel reads without
  # them. The bin means and counts stay in the source data, and the assertion below still checks that
  # both highlighted bins are positive, so the claim the legend makes cannot go stale unnoticed.
  # The supplementary form of the panel changes with it, so the two still match.
  long <- dplyr::transmute(species, lipid, n_acyl, mouse = fcg_log2FC, sex = human_sex_log2,
      meno = human_meno_log2) |>
    tidyr::pivot_longer(cols = dplyr::all_of(names(contrasts)), names_to = "contrast", values_to = "log2FC") |>
    dplyr::mutate(contrast = factor(contrast, levels = names(contrasts)))
  chain <- long |>
    dplyr::group_by(contrast, n_acyl) |>
    dplyr::summarise(log2FC = mean(log2FC), matched_compositions = dplyr::n(), .groups = "drop") |>
    dplyr::mutate(highlighted = n_acyl == ifelse(contrast == "mouse", 22L, 24L))
  band <- chain[chain$highlighted, ]
  stopifnot(nrow(band) == length(contrasts), all(band$log2FC > 0))
  plot <- ggplot2::ggplot(long, ggplot2::aes(n_acyl, log2FC)) +
    # The zero line is 0.2 pt; the supplementary form keeps its own weight.
    ggplot2::geom_hline(yintercept = 0, linewidth = if (supplementary) .25 else msp_pt_to_linewidth(MSP_AXIS_PT)) +
    ggplot2::geom_point(ggplot2::aes(colour = ifelse(log2FC > 0, "positive", "negative")), size = 1.1, stroke = 0,
      alpha = .9, position = ggplot2::position_jitter(width = .14, height = 0, seed = 1)) +
    ggplot2::facet_wrap(~contrast, ncol = 1, scales = "free_y", labeller = ggplot2::as_labeller(contrasts)) +
    ggplot2::scale_colour_manual(values = palette, guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(14, 28, 2)) +  # every second bin, now that each point is a species
    ggplot2::scale_y_continuous(n.breaks = 3) +
    # The same axis is titled the same way in Figures 3F and S7C (20 December 2026). In Figure 3A
    # the same words are wrapped onto two lines: at the 9 pt title size they run 41 mm on one line,
    # wider than the plotting area, so a single line would reach the page edge.
    ggplot2::labs(x = if (supplementary) "N-acyl chain length (carbons)" else "N-acyl chain length\n(carbons)",
      y = if (supplementary) "log2 ratio" else msp_axis_title("Sphingolipid", "log2 ratio"),
      title = if (supplementary) "Sphingolipid chain length") +
    # The font size matches the other panels. Base size 9 puts the
    # axis titles at the 9 pt the rest of Figure 1 uses and the tick labels at 7.2 pt, inside the
    # 21 December type rule's 7-9 pt band, so nothing is lifted by the clamp at save time any more.
    # The supplementary form is untouched: every change here is gated on !supplementary.
    msp_theme(if (supplementary) 7 else 9) +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = if (supplementary) 7 else 7.5, colour = "black", lineheight = .95),
      plot.title = ggplot2::element_text(size = 8, hjust = .5), panel.spacing = grid::unit(2, "mm"))
  if (!supplementary) species$human_meno_log2 <- NULL
  # 1K was narrowed so that it and 1J could both be made bigger (68 -> 43 mm), then widened again
  # once the row had room: 146 pt, see 1J for how the row is shared.
  msp_panel(plot, list(sphingolipid_species = species, sphingolipid_chain_summary = chain),
    if (supplementary) 39 else 51.6, if (supplementary) 66 else 74)
}

# The FCG lipidome writes ether species as PC(O-34:1), so harmonised_lipid_class() already counts them
# inside PC/PE/LPC/LPE and Figure 1D shows them there. The Beyene matching splits them out by headgroup;
# this puts them back, so Figure 1J and Figure 1D share one class vocabulary.
plasma_ether_lump <- c("PC O-" = "PC", "PE O-" = "PE", "LPC O-" = "LPC", "LPE O-" = "LPE")

# The Benjamini-Hochberg cut-off a cell of Figure 1J has to pass to be tinted. 0.05 until 27 December
# 2026, when James asked for "a bit less stringent" tinting. At 0.10 exactly three more cells are drawn
# - LPE in the mouse column (q = 0.0921), PC in the human sex column (0.0669) and LPC in the menopause
# column (0.0585) - and then nothing else until q = 0.23, so the panel does not creep as the threshold
# is raised: 0.10 and 0.20 tint the same twenty cells. The gap is what makes 0.10 a safe place to stand.
plasma_tint_q <- .10

# Figure 1J (the class panel, 1L before 20 December 2026): one row per lipid class, every matched species
# a point. Rows are Figure 1D's classes (class_order is the Workflow 03 enrichment file Figure 1D itself
# reads), ordered by the mean mouse effect with the most female-biased class at the top, the end Figure 1D
# also starts from. Rows Figure 1D has but the human match does not are dropped, leaving 14 of its 20.
#
# Classes outside Figure 1D's vocabulary - Hex2Cer, Hex3Cer, GM3 and, since the AusDiab-only match of
# 27 December 2026, TG O- - are dropped. TG O- is five matched alkyl-diacylglycerol compositions; it is
# not in plasma_ether_lump, because Figure 1D has no TG O- row to put it back into and the FCG export
# counts those species in TG, so folding it into this panel's TG row would make that row mean something
# Figure 1D's does not. Beyene's own analysis keeps TG(O) apart from TG and finds them opposite in sign
# (TG(O) 89% male-biased, TG proper 43%), which is the strongest reason not to merge them here.
# Hex2Cer, Hex3Cer and GM3, 1-3 matched species each, are likewise
# dropped, not folded into HexCer. They are distinct classes in the FCG export (lactosyl- and
# trihexosylceramide, and a ganglioside); Figure 1D keeps them apart from its 24 hexosylceramide
# species, and folding them would make this panel's HexCer row mean something Figure 1D's does not.
# They are absent from Figure 1D because they fall below lipid_class_min_species, not because they are
# unmeasured or weak: in the FCG liver the three Hex3Cer species reach t = -11.2, -10.0 and -7.4.
plasma_class_species_panel <- function(matched, palette, class_order) {
  species <- matched[, c("class", "lipid", "fcg_log2FC", "human_sex_log2", "human_meno_log2")]
  species$class <- ifelse(species$class %in% names(plasma_ether_lump),
    plasma_ether_lump[species$class], species$class)
  # The enrichment file is read whole, not just for its row order: its univariate linear model score
  # per class is the mouse column's own class-level statistic, the one Figure 1D draws, computed over
  # every species of the class rather than over the handful that matched a human measurement.
  enrichment <- utils::read.csv(class_order, stringsAsFactors = FALSE)
  enrichment <- enrichment[!duplicated(enrichment$lipid_class), ]
  rows <- enrichment$lipid_class
  dropped <- sort(setdiff(unique(species$class), rows))
  species <- species[species$class %in% rows, ]
  species$class <- droplevels(factor(species$class, levels = rows))
  stopifnot(nrow(species) > 0L, nlevels(species$class) == 14L, length(dropped) == 4L)
  message("Figure 1J: ", nrow(species), " species in ", nlevels(species$class), " of Figure 1D's ",
    length(rows), " classes; dropped (not in Figure 1D): ", paste(dropped, collapse = ", "), ".")

  # The column titles name the comparison rather than the jargon. The order is kept as
  # after / before, because the value plotted is log2(post / pre) and the two columns beside it
  # are ratios; writing "before / after" would invert what the points mean.
  contrasts <- c(fcg_log2FC = "Mouse liver\nmale / female", human_sex_log2 = "Human plasma\nmale / female",
    human_meno_log2 = "Human females\nafter / before menopause")
  # Rows run from the most female-biased class in mouse liver (top) to the most male-biased (bottom). A
  # discrete y axis fills from the bottom, hence decreasing = TRUE.
  #
  # 24 December 2026: the order is the class enrichment score, so these fourteen rows run in exactly the
  # order Figure 1D puts them in. Until today it was the mean of the matched species, which for DG said
  # the opposite of Figure 1D in the same figure: 11 of the 13 matched DG compositions are ovaries-higher,
  # against 50 of the 75 DG species in the lipidome that are testes-higher, so DG sat fourth from the top,
  # among the female-biased classes, while Figure 1D has it fourteenth of twenty, male-leaning. The
  # matched species are a small, non-random draw - they are the ones a plasma panel also measures - and
  # the enrichment score is the statistic for the class, so the row order here must agree with the
  # male/female lean each class shows in Figure 1D (DGs, for instance, are male-biased).
  class_mouse <- stats::setNames(enrichment$enrichment_score, enrichment$lipid_class)[levels(species$class)]
  species$class <- factor(as.character(species$class), levels = names(sort(class_mouse, decreasing = TRUE)))
  # msp_lipid_class_strip() builds Figure 1D's rows as rev(order(enrichment_score)); these fourteen must
  # be that same sequence with the six classes Figure 1J cannot draw taken out, or the two panels read
  # down the page differently.
  stopifnot(identical(levels(species$class),
    rev(intersect(enrichment$lipid_class[order(enrichment$enrichment_score)], levels(species$class)))))
  # Per-class tests, kept in the source data. Nothing is drawn from them since the dagger symbols
  # were dropped.
  # Concordance: exact two-sided binomial test on the number of species whose mouse and human sex effects
  # share a sign, against one half. Direction: two-sided Wilcoxon signed-rank tests that the human sex and
  # menopause effects differ from zero. Each family is Benjamini-Hochberg corrected across the fourteen
  # classes. Classes hold 4 to 58 species, so a small class cannot reach significance whatever its effect.
  class_tests <- do.call(rbind, lapply(levels(species$class), function(k) {
    d <- species[species$class == k, ]
    agree <- sum(sign(d$fcg_log2FC) == sign(d$human_sex_log2))
    rho <- suppressWarnings(stats::cor.test(d$fcg_log2FC, d$human_sex_log2, method = "spearman"))
    data.frame(class = k, n = nrow(d), n_agree = agree, agree_pct = 100 * agree / nrow(d),
      p_concordance = stats::binom.test(agree, nrow(d), 0.5)$p.value,
      rho_mouse_human = unname(rho$estimate), p_rho = rho$p.value,
      median_sex = stats::median(d$human_sex_log2),
      p_sex = stats::wilcox.test(d$human_sex_log2, mu = 0, exact = FALSE)$p.value,
      median_meno = stats::median(d$human_meno_log2),
      p_meno = stats::wilcox.test(d$human_meno_log2, mu = 0, exact = FALSE)$p.value)
  }))
  class_tests$q_concordance <- stats::p.adjust(class_tests$p_concordance, "BH")
  class_tests$q_sex <- stats::p.adjust(class_tests$p_sex, "BH")
  class_tests$q_meno <- stats::p.adjust(class_tests$p_meno, "BH")
  class_tests$concordant <- class_tests$q_concordance <= .05 & class_tests$agree_pct > 50
  class_tests$q_rho <- stats::p.adjust(class_tests$p_rho, "BH")
  class_tests$female_and_pre <- class_tests$q_sex <= .05 & class_tests$median_sex < 0 &
    class_tests$q_meno <= .05 & class_tests$median_meno < 0
  # Higher in women and higher after menopause: the opposite of what estrogen loss alone predicts.
  class_tests$female_and_post <- class_tests$q_sex <= .05 & class_tests$median_sex < 0 &
    class_tests$q_meno <= .05 & class_tests$median_meno > 0

  # The panel has to make it obvious which lipid classes track across the three comparisons, e.g.
  # female-biased in the first two comparisons then after-menopause-biased in the third. A class leans
  # in a column when at least two thirds of its species lie on one side of zero. It tracks when it leans the
  # same way in mouse liver and in the human sex column and also leans in the menopause column. The rule
  # describes direction; it is not a test. On the AusDiab-only match of 27 December 2026 it finds SM alone:
  # Cer, which it also found on the both-cohort match, now has 38.7% of its 31 matched species male-biased in
  # human plasma, inside the 33-67% band, so it no longer leans in that column. Classes under
  # lipid_class_min_species are not called: with four species (LPI, which leans male, male,
  # after) a class passes by coin flips 12% of the time.
  share <- sapply(names(contrasts), function(k) tapply(species[[k]] > 0, species$class, mean))
  lean <- (share >= 2 / 3) - (share <= 1 / 3)
  tracks <- lean[, 1L] != 0 & lean[, 1L] == lean[, 2L] & lean[, 3L] != 0 &
    c(table(species$class)) >= lipid_class_min_species
  stopifnot(setequal(names(tracks)[tracks], "SM"), lean[tracks, 1:2] == -1, lean[tracks, 3L] == 1)
  class_tests[c("pct_male_mouse", "pct_men_human", "pct_after_menopause")] <- 100 * share[class_tests$class, ]
  class_tests$tracks <- unname(tracks[class_tests$class])

  # The figure has to bring out every interesting class rather than just two, so the lean rule above describes only two classes and says nothing about the other twelve, so what is
  # drawn is now a test, one per cell of the panel, and every class that passes one is marked:
  #
  #   mouse column  the Workflow 03 univariate linear model class enrichment, i.e. the statistic
  #                 Figure 1D itself draws, over every species of the class rather than the 4-58
  #                 that matched a human measurement. A sign test on the matched species alone has
  #                 no power: it reaches q <= 0.05 for no class at all, Cer and SM included.
  #   human columns the SAME statistic, decoupleR::run_ulm, over the matched species: the class's
  #                 membership against the species effects of the whole matched lipidome. Changed
  #                 27 December 2026 from an exact two-sided binomial sign test on the species of
  #                 the class alone. The sign test is self-contained, so a shift shared by the whole
  #                 matched lipidome is read as a property of every class in it: in the menopause
  #                 column eleven of fourteen classes have a majority of species up, and the sign
  #                 test calls Cer and SM on that common rise. The ULM is competitive - it asks
  #                 whether a class is displaced relative to the rest of the matched lipidome - so
  #                 the common rise cancels, and it is the test the same manuscript's B6 Methods
  #                 paragraph already prefers for correlated lipid species. It also agrees with
  #                 Beyene's own species-level fits, which call no SM and no HexCer species at all.
  #
  # The tint side is the sign of the ULM score, not the sign of the majority: SM's menopause score
  # is negative while its median is positive, because it rises by less than the lipidome average.
  #
  # Benjamini-Hochberg within each column, q <= plasma_tint_q, and a class is not
  # called on fewer than lipid_class_min_species MATCHED species. The mouse column's family is all
  # fourteen rows, because its statistic is computed over every species of the class; the two human
  # columns' family is the twelve rows run_ulm() tests, LPI and PG with four matched species each
  # being left out of both the test and the correction. A cell that passes is tinted on the
  # side the class moves to. The shading is the whole device and nothing else is added: no text, no
  # symbols, and since 27 December 2026 no bold row labels either - a class tinted in two or three
  # columns used to carry one, which James dropped ("we dont need to bold any"). Which classes those
  # are is still computed, as n_columns_moved in the source data, because the legend names them.
  moved <- matrix(0L, nrow = nlevels(species$class), ncol = length(contrasts),
    dimnames = list(levels(species$class), names(contrasts)))
  ulm <- enrichment[match(rownames(moved), enrichment$lipid_class), ]
  stopifnot(!anyNA(ulm$enrichment_score), !anyNA(ulm$p_value))
  class_tests$mouse_ulm_score <- ulm$enrichment_score[match(class_tests$class, rownames(moved))]
  class_tests$q_mouse_ulm <- stats::p.adjust(ulm$p_value, "BH")[match(class_tests$class, rownames(moved))]
  moved[, 1L] <- ifelse(class_tests$q_mouse_ulm[match(rownames(moved), class_tests$class)] <= plasma_tint_q,
    sign(class_tests$mouse_ulm_score[match(rownames(moved), class_tests$class)]), 0)
  # The membership network run_ulm() is given is the one run_lipid_class_enrichment() builds for the
  # mouse column: one edge per species, mor = 1, source the class. minsize is the same small-class
  # gate the two human columns already carried, so a class with fewer than lipid_class_min_species
  # matched measurements is not tested and not BH-corrected against, while its species stay in the
  # background the tested classes are compared with.
  human_network <- data.frame(source = as.character(species$class), target = species$lipid, mor = 1)
  for (j in 2:3) {
    k <- names(contrasts)[j]
    scores <- as.data.frame(decoupleR::run_ulm(
      mat = matrix(species[[k]], ncol = 1L, dimnames = list(species$lipid, k)),
      network = human_network, minsize = lipid_class_min_species))
    score <- stats::setNames(scores$score, scores$source)[rownames(moved)]
    q <- stats::setNames(stats::p.adjust(scores$p_value, "BH"), scores$source)[rownames(moved)]
    suffix <- c("sex", "meno")[j - 1L]
    class_tests[[paste0("ulm_score_", suffix)]] <- unname(score[class_tests$class])
    class_tests[[paste0("q_ulm_", suffix)]] <- unname(q[class_tests$class])
    moved[, j] <- ifelse(!is.na(q) & q <= plasma_tint_q, sign(score), 0)
  }
  # The small-class gate belongs to the two human columns ONLY, and run_ulm()'s minsize above applies
  # it. Those are tests on the matched species of the class, so a class with four matched
  # measurements has nothing to be tested on. The
  # mouse column is not that statistic: it is the Workflow 03 class enrichment over EVERY species of
  # the class in Figure 1D, which is 75 species for DG where 13 are matched, and it is computed and
  # BH-adjusted whether or not a human panel happens to measure five of them. 1J's tinting must
  # reflect the full dataset, all lipids, as Figure 1D does, and not just the subset that is
  # drawn. Gating all three columns together let the matched count silence the full-data
  # statistic; columns 2:3 are gated and column 1 is left alone. Two of the fourteen classes drawn are
  # under the threshold today, LPI and PG with four matched species each, and neither is tinted in any
  # column with or without the gate: their enrichment q is 0.35 and 0.57 and no sign test on four
  # species can pass. So this changes no ink now and stops the mouse column from following the subset
  # after a data change.
  moved[c(table(species$class)) < lipid_class_min_species, 2:3] <- 0L
  class_tests$n_columns_moved <- rowSums(moved != 0)[class_tests$class]
  # Where the matched compositions point the other way from the class they belong to. The mark now comes
  # from the enrichment score, so a class is never called on its matched subset alone, but the points a
  # reader sees are still the subset: DG, PC and LPE are drawn leaning the way their class does not.
  class_tests$matched_direction_differs <-
    sign(class_tests$mouse_ulm_score) != sign(tapply(species$fcg_log2FC, species$class, mean)[class_tests$class])
  # Tinted in two or more columns. Not drawn any more - it set the bold row labels until 27 December
  # 2026 - but named in the legend, and kept in the source data as n_columns_moved.
  marked <- rownames(moved)[rowSums(moved != 0) >= 2L]
  # The classes whose human menopause shift goes the way the mouse gonadal contrast predicts: a
  # male-biased class higher after menopause, a female-biased class higher before it. This is the
  # direction estrogen withdrawal predicts. Three classes are tinted in both the mouse and the
  # menopause column - TG, PI and HexCer - and all three agree, so no class contradicts the
  # prediction where the panel calls both ends of it; the rest are tinted in one of the two columns
  # and not the other. The binomial test this panel used until 27 December 2026 made Cer and SM read
  # as contradictions; under the ULM neither is called in the menopause column at all, and SM's
  # menopause score is in fact negative, which is the side its mouse bias predicts.
  class_tests$menopause_follows_mouse <- moved[class_tests$class, 1L] != 0 &
    moved[class_tests$class, 3L] == moved[class_tests$class, 1L]
  stopifnot(setequal(class_tests$class[class_tests$menopause_follows_mouse], c("TG", "PI", "HexCer")))
  message("Figure 1J: tinted in two or more columns ", paste(marked, collapse = ", "),
    "; menopause follows the mouse gonadal bias in ",
    paste(class_tests$class[class_tests$menopause_follows_mouse], collapse = ", "),
    "; against it in ", paste(c(rownames(moved)[moved[, 1L] != 0 & moved[, 3L] != 0 &
      moved[, 1L] != moved[, 3L]], "none")[1L], collapse = ", "), ".")

  long <- do.call(rbind, lapply(names(contrasts), function(k)
    data.frame(class = species$class, lipid = species$lipid, value = species[[k]],
      contrast = factor(k, levels = names(contrasts)))))
  long$direction <- ifelse(long$value > 0, "positive", "negative")
  # In the menopause column a positive value means higher AFTER menopause,
  # which is still a female state and must not carry the male colour. Those points are dark red;
  # the pre-menopausal side keeps the female red, so the column reads as one sex throughout.
  long$direction[long$contrast == "human_meno_log2" & long$direction == "positive"] <- "post_menopause"
  # The class means are not drawn. They stay in the panel's source data,
  # and Figure S2F still draws them as bars with the per-class counts and direction-agreement percentages.
  means <- stats::aggregate(value ~ class + contrast, long, mean)
  n_species <- table(species$class)

  # One tint per cell that passed its test, in the colour its species points already carry on the side
  # the class moves to, so the reader meets the result in the panel's own vocabulary and no ink is added
  # that has to be explained. A tint reaches half-way into the gap beside it; the first column's also
  # runs left under the class names, so a tinted row reads continuously from its label.
  tint <- function(colour) grDevices::colorRampPalette(c("white", colour))(100L)[16L]
  cell <- function(class, facet, direction, left) ggplot2::layer(
    data = data.frame(contrast = factor(names(contrasts)[facet], levels = names(contrasts))),
    stat = ggplot2::StatIdentity, position = ggplot2::PositionIdentity, geom = ggplot2::GeomCustomAnn,
    inherit.aes = FALSE, params = list(xmin = -Inf, xmax = Inf,
      ymin = match(class, levels(long$class)) - .5, ymax = match(class, levels(long$class)) + .5,
      grob = grid::rectGrob(x = grid::unit(-left, "mm"), width = grid::unit(1, "npc") + grid::unit(left + .7, "mm"),
        just = "left", gp = grid::gpar(fill = tint(
          palette[[if (direction < 0) "negative" else if (facet == 3L) "post_menopause" else "positive"]]),
          col = NA))))
  bands <- unlist(lapply(rownames(moved), function(k) lapply(which(moved[k, ] != 0), function(j)
    cell(k, j, moved[k, j], if (j == 1L) 13.6 else .7))), recursive = FALSE)
  # Every row label is regular weight: no class is set in bold (James, 27 December 2026).
  row_label <- function(x) sprintf("%s (%d)", x, n_species[x])

  # 25 December 2026: the page is the SLOT, not a round number of millimetres. The panel is drawn at
  # the size it is placed at, so every size set in this function is the size that prints and no
  # placement scale is used to reach a width.
  #
  # 26 December 2026: the sphingolipid chain-length panel that stood to the right of 1J moved to the
  # new Figure 3, so the bottom row of Figure 1 holds only 1I and 1J. The row is re-centred on the
  # 612 pt page and 1J takes 32 pt of the vacated width, keeping the 21.05 pt box gap to 1I: 109 +
  # 21.05 + 315 pt of content leaves 83.47 pt of white space on each side. The page is widened here
  # rather than placed at a scale above 1, so the type stays at the 7-9 pt this function sets. The
  # three facets share the extra width in their existing ratio; the y axis labels, the row tints and
  # the margins are set in absolute millimetres and are unaffected.
  slot <- c(width = 315, height = 208.4023)        # main_figure_layout.csv, row Fig1J
  page <- round(slot)
  stopifnot("Figure 1J's page is more than half a point from its slot in Figure 1" =
    all(abs(page - slot) < .5), page == floor(page))

  # Column geometry. The three facets share what is left of the page after the plot margins, the row
  # labels and the two 1.4 mm gaps, in the ratio panel.widths gives them below; on the 315 pt page
  # they print 77.0, 77.0 and 106.3 pt wide, measured on the rendered panel. The tick spacing is
  # chosen against those widths, so the ratio is asserted here rather than assumed.
  column_ratio <- c(23.5, 23.5, 32.5)
  column_pt <- c(77.0, 77.0, 106.3)
  stopifnot("Figure 1J's measured column widths no longer follow the ratio its facets are given" =
    max(abs(column_pt / sum(column_pt) - column_ratio / sum(column_ratio))) < .002,
    "Figure 1J's columns no longer fit its page" = sum(column_pt) < page[["width"]])

  # Ticks, chosen column by column because each column carries its own scale: the mouse contrast spans
  # four log2 units and the menopause contrast half of one. For each column the finest extended-breaks
  # set is taken whose numbers can still be read at 7 pt; where they would touch, every second tick is
  # labelled outward from zero and the ticks between are left bare, which is how the first submission
  # labels the ends and zero. The mouse and menopause columns come out as they were drawn before, with
  # four and five labels. The human sex column had two labels half a log2 unit apart, too coarse to
  # read a species off: it now carries five ticks a fifth of a unit apart, labelled at the ends and zero.
  column_ticks <- function(limits, width_pt, text_pt = 7) {
    fits <- function(labelled) length(labelled) < 2L ||
      min(diff(sort(labelled))) / diff(limits) * width_pt >=
        msp_width_pt(msp_minus(labelled), text_pt) + 3
    best <- NULL
    for (n in 4:8) {
      # Rounded because the break algorithm returns the odd 0.30000000000000004, which would be
      # printed with a decimal place more than the rest of the column.
      breaks <- round(scales::breaks_extended(n = n)(limits), 10L)
      breaks <- breaks[breaks >= limits[1L] & breaks <= limits[2L]]
      if (length(breaks) < 2L) next
      labelled <- breaks
      while (length(labelled) > 2L && !fits(labelled))
        labelled <- labelled[seq(((which.min(abs(labelled)) - 1L) %% 2L) + 1L, length(labelled), 2L)]
      # The most numbers the column can carry, and on a tie the fewest bare ticks to carry them.
      if (is.null(best) || length(labelled) > length(best$labelled) ||
        (length(labelled) == length(best$labelled) && length(breaks) < length(best$breaks)))
        best <- list(breaks = breaks, labelled = labelled)
    }
    stopifnot("Figure 1J cannot label a column's axis without its numbers touching" =
      !is.null(best) && length(best$labelled) >= 2L && fits(best$labelled))
    list(breaks = best$breaks, labels = ifelse(best$breaks %in% best$labelled,
      msp_minus(best$breaks), ""))
  }
  # A continuous axis is expanded by 5% of the data range at each end and breaks outside that are
  # dropped, so the ticks are chosen on the expanded range, which is the range drawn.
  axis_limits <- lapply(names(contrasts), function(k) {
    r <- range(species[[k]])
    r + c(-1, 1) * .05 * diff(r)
  })
  ticks <- Map(column_ticks, axis_limits, column_pt)
  # A column is recognised by the span of its own axis. The three spans differ by more than half
  # again, so no column can be served another's ticks however ggplot orders the panels.
  spans <- sort(vapply(axis_limits, diff, numeric(1L)))
  stopifnot("Figure 1J's three columns no longer have separable axis ranges" =
    all(diff(spans) / spans[-length(spans)] > .5))
  column_breaks <- function(limits)
    ticks[[which.min(abs(log(diff(limits)) - log(vapply(axis_limits, diff, numeric(1L)))))]]$breaks
  column_labels <- function(breaks) {
    column <- which(vapply(ticks, function(t) length(t$breaks) == length(breaks) &&
      max(abs(t$breaks - breaks)) < 1e-9, TRUE))
    stopifnot("Figure 1J was asked to label breaks it did not choose" = length(column) == 1L)
    ticks[[column]]$labels
  }

  # Spread. The fourteen class rows print 10.77 pt apart on the 208 pt page and a size 1.1 point is
  # drawn 3.36 pt across, both measured on the rendered panel. A tint band is exactly one row deep,
  # so the jitter has to keep every point inside its own row: at a quarter of a row the points of a
  # class occupy 8.75 pt of the 10.77, leaving a point of clear paper above and below. The dense
  # classes - PC with 58 species, PE with 47 - hid a twentieth of their ink under their own points
  # at a fifth of a row.
  jitter_rows <- .25
  row_pitch_pt <- 10.77
  point_pt <- 3.36
  stopifnot("Figure 1J's jittered points reach outside their own class row" =
    2 * jitter_rows * row_pitch_pt + point_pt + 1.5 < row_pitch_pt)

  plot <- ggplot2::ggplot(long, ggplot2::aes(value, class)) + bands +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32", linewidth = .24) +
    # In 1J all points carry the same transparency: the grey box does the job on its own.
    # Every species is drawn at the same opacity; the shading alone marks the classes that track.
    ggplot2::geom_point(ggplot2::aes(colour = direction), alpha = .85, size = 1.1, stroke = 0,
      position = ggplot2::position_jitter(height = jitter_rows, width = 0, seed = 1)) +
    ggplot2::facet_grid(~contrast, scales = "free_x", labeller = ggplot2::as_labeller(contrasts)) +
    ggplot2::scale_colour_manual(values = palette, guide = "none") +
    ggplot2::scale_x_continuous(breaks = column_breaks, labels = column_labels) +
    ggplot2::scale_y_discrete(labels = row_label) + ggplot2::coord_cartesian(clip = "off") +
    # The font size matches the other panels. Base size 9 puts the
    # x axis title at the 9 pt Figures 1B-1D use; tick labels and strips are set at 7 and 7.5 pt here
    # rather than left to the save-time clamp.
    # The defining word of the axis is bold, as the first-submission axis titles set theirs.
    ggplot2::labs(x = msp_axis_title("Species", "log2 ratio"), y = NULL) + msp_theme(9) +
    # The menopause column is the widest so that its title fits on two lines and stands clear of the
    # middle one while staying centred over its own axis.
    ggplot2::theme(axis.text = ggplot2::element_text(size = 7), axis.text.y = ggtext::element_markdown(size = 7),
      strip.background = ggplot2::element_blank(), strip.clip = "off",
      strip.text = ggplot2::element_text(size = 7.5, lineheight = .95),
      panel.widths = grid::unit(column_ratio, "null"), panel.spacing.x = grid::unit(1.4, "mm"),
      plot.margin = ggplot2::margin(2, 2, 2, 1, "mm"))
  msp_panel(plot, list(species = species, class_means = means, class_tests = class_tests),
    msp_page_mm(page[["width"]]), msp_page_mm(page[["height"]]))
}

# plasma_ether_lipids: what Figure 1J's ether lumping hides. 1J stays lumped for consistency with 1D,
# and the split form gets a supplementary panel of its own.
#
# Figure 1D counts ether species inside PC, PE, LPC and LPE, and plasma_ether_lump above puts them
# back so Figure 1J shares that vocabulary. The two forms do not behave alike on the menopause axis:
# splitting them is the finding, so it gets its own panel rather than changing 1J. Only the four
# classes that carry both forms are drawn, each as a diacyl row and an ether row directly beneath it,
# in the same three columns and the same colours as 1J, so this panel reads as a decomposition of
# four of 1J's rows and not as a separate analysis.
#
# The test per class is Fisher's exact on form (diacyl or ether) against the sign of the menopause
# effect, and once more over the four classes pooled. Fisher rather than a proportion test because
# LPE O- holds three species. No multiplicity correction is applied across the four classes and the
# pooled test is not independent of them; the pooled p is the one to quote.
plasma_ether_panel <- function(matched, palette) {
  pairs <- plasma_ether_lump                       # c("PC O-" = "PC", ...)
  keep <- c(unname(pairs), names(pairs))
  species <- matched[matched$class %in% keep,
    c("class", "lipid", "fcg_log2FC", "human_sex_log2", "human_meno_log2")]
  stopifnot(nrow(species) > 0L, !anyNA(species$human_meno_log2), !anyNA(species$human_sex_log2))
  species$headgroup <- ifelse(species$class %in% names(pairs), pairs[species$class], species$class)
  species$form <- ifelse(species$class %in% names(pairs), "ether", "diacyl")
  # A headgroup is only informative here if both forms were matched; none is dropped today, but a
  # future match could lose one and the panel must not then draw a lone row as a comparison.
  both <- names(which(tapply(species$form, species$headgroup, function(f) length(unique(f))) == 2L))
  dropped <- setdiff(unique(species$headgroup), both)
  if (length(dropped)) message("plasma_ether_lipids: dropped (only one form matched): ", paste(dropped, collapse = ", "), ".")
  species <- species[species$headgroup %in% both, ]

  post <- species$human_meno_log2 > 0
  female <- species$human_sex_log2 < 0
  ether_tests <- do.call(rbind, lapply(sort(both), function(h) {
    d <- species[species$headgroup == h, ]
    tb <- table(factor(d$form, c("diacyl", "ether")), factor(d$human_meno_log2 > 0, c(FALSE, TRUE)))
    do.call(rbind, lapply(c("diacyl", "ether"), function(f) {
      e <- d[d$form == f, ]
      data.frame(headgroup = h, form = f, n = nrow(e), n_post = sum(e$human_meno_log2 > 0),
        pct_post = 100 * mean(e$human_meno_log2 > 0),
        n_female_and_post = sum(e$human_sex_log2 < 0 & e$human_meno_log2 > 0),
        median_sex = stats::median(e$human_sex_log2), median_meno = stats::median(e$human_meno_log2),
        p_fisher_within_headgroup = stats::fisher.test(tb)$p.value)
    }))
  }))
  pooled <- stats::fisher.test(table(factor(species$form, c("diacyl", "ether")),
    factor(species$human_meno_log2 > 0, c(FALSE, TRUE))))
  ether_tests$p_fisher_pooled <- pooled$p.value
  ether_tests$odds_ratio_pooled <- unname(pooled$estimate)
  message("plasma_ether_lipids: ether ", sum(post & species$form == "ether"), " of ", sum(species$form == "ether"),
    " higher after menopause against ", sum(post & species$form == "diacyl"), " of ",
    sum(species$form == "diacyl"), " diacyl (pooled Fisher p = ", format(pooled$p.value, digits = 3),
    "); ether species that are both female-biased and higher after menopause: ",
    sum(female & post & species$form == "ether"), ".")

  # Rows: each headgroup's diacyl row with its ether row directly beneath, headgroups ordered by the
  # diacyl mean mouse effect so the column keeps Figure 1J's male-to-female reading. A discrete y axis
  # fills from the bottom, so the levels are built in reverse of the printed order.
  diacyl_mouse <- tapply(species$fcg_log2FC[species$form == "diacyl"],
    species$headgroup[species$form == "diacyl"], mean)
  order_h <- names(sort(diacyl_mouse))
  species$row <- ifelse(species$form == "ether", paste0(species$headgroup, " O-"), species$headgroup)
  species$row <- factor(species$row,
    levels = as.vector(rbind(paste0(order_h, " O-"), order_h)))
  stopifnot(!anyNA(species$row))

  contrasts <- c(fcg_log2FC = "Mouse liver\nmale / female", human_sex_log2 = "Human plasma\nmale / female",
    human_meno_log2 = "Human females\nafter / before\nmenopause")
  long <- do.call(rbind, lapply(names(contrasts), function(k)
    data.frame(row = species$row, lipid = species$lipid, value = species[[k]],
      contrast = factor(k, levels = names(contrasts)))))
  long$direction <- ifelse(long$value > 0, "positive", "negative")
  long$direction[long$contrast == "human_meno_log2" & long$direction == "positive"] <- "post_menopause"
  n_species <- table(species$row)
  # The percentage higher after menopause is the panel's point, so it is printed in that column
  # rather than left to the reader to estimate from the jitter.
  pct <- data.frame(row = factor(levels(species$row), levels = levels(species$row)),
    contrast = factor("human_meno_log2", levels = names(contrasts)))
  pct$label <- sprintf("%.0f%%", 100 * tapply(species$human_meno_log2 > 0, species$row, mean)[levels(species$row)])

  plot <- ggplot2::ggplot(long, ggplot2::aes(value, row)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32", linewidth = .24) +
    ggplot2::geom_point(ggplot2::aes(colour = direction), size = 1.1, stroke = 0, alpha = .85,
      position = ggplot2::position_jitter(height = .2, width = 0, seed = 1)) +
    ggplot2::geom_text(data = pct, ggplot2::aes(x = Inf, y = row, label = label), inherit.aes = FALSE,
      hjust = 1.08, vjust = .5, size = 1.95, colour = "grey15") +
    ggplot2::facet_grid(~contrast, scales = "free_x", labeller = ggplot2::as_labeller(contrasts)) +
    ggplot2::scale_colour_manual(values = palette, guide = "none") +
    ggplot2::scale_x_continuous(breaks = scales::breaks_extended(n = 4),
      expand = ggplot2::expansion(mult = c(.05, .20))) +
    ggplot2::scale_y_discrete(labels = function(x) sprintf("%s (%d)", x, n_species[x])) +
    ggplot2::labs(x = "Species log2 ratio", y = NULL) + msp_theme(7) +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6.2),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 6.5, lineheight = .95),
      panel.spacing.x = grid::unit(1.4, "mm"))
  msp_panel(plot, list(species = species, ether_tests = ether_tests), 99, 46)
}

# Figure S2F keeps the class means as bars with the per-class n and direction agreement beside them.
plasma_class_panel <- function(matched, palette) {
  classes <- matched |>
    dplyr::group_by(class) |>
    dplyr::summarise(n = dplyr::n(), mouse_pct = 100 * (2^mean(fcg_log2FC) - 1),
      sex_pct = 100 * (2^mean(human_sex_log2) - 1), meno_pct = 100 * (2^mean(human_meno_log2) - 1),
      n_agree_sex = sum(agree_sex), n_agree_meno = sum(agree_meno),
      agree_sex_pct = 100 * mean(agree_sex), agree_meno_pct = 100 * mean(agree_meno), .groups = "drop") |>
    dplyr::arrange(mouse_pct)
  contrast_labels <- c(mouse_pct = "Mouse\nliver\nmale / female", sex_pct = "Human\nplasma\nmale / female",
    meno_pct = "Human\nplasma\npost / pre")
  effects <- classes |>
    tidyr::pivot_longer(cols = dplyr::all_of(names(contrast_labels)), names_to = "contrast", values_to = "percent") |>
    dplyr::mutate(class = factor(class, levels = classes$class), contrast = factor(contrast, levels = names(contrast_labels)))
  agreement <- dplyr::mutate(classes, class = factor(class, levels = classes$class),
    heading = "n    Agree (%)\n      Sex | Meno\n ")

  theme <- msp_theme(7) + ggplot2::theme(axis.text = ggplot2::element_text(size = 6.2),
    strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 6.5, lineheight = .95),
    panel.spacing.x = grid::unit(1.2, "mm"))
  means <- ggplot2::ggplot(effects, ggplot2::aes(percent, class)) +
    ggplot2::geom_col(ggplot2::aes(fill = ifelse(percent > 0, "positive", "negative")), width = .72) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25) +
    ggplot2::facet_grid(~contrast, scales = "free_x", labeller = ggplot2::as_labeller(contrast_labels)) +
    ggplot2::scale_fill_manual(values = palette, guide = "none") +
    ggplot2::scale_x_continuous(breaks = scales::breaks_extended(n = 4)) +
    ggplot2::labs(x = "Mean difference (%)", y = NULL) + theme +
    ggplot2::theme(plot.margin = ggplot2::margin(2, .6, 2, 2, "mm"))
  concordance <- ggplot2::ggplot(agreement, ggplot2::aes(y = class)) +
    ggplot2::geom_text(ggplot2::aes(x = 0, label = sprintf("%d", n)), family = manuscript_panel_font,
      size = 6 / ggplot2::.pt) +
    ggplot2::geom_text(ggplot2::aes(x = 1, label = sprintf("%.0f | %.0f", agree_sex_pct, agree_meno_pct)),
      family = manuscript_panel_font, size = 6 / ggplot2::.pt) +
    ggplot2::facet_grid(~heading) +
    ggplot2::scale_x_continuous(limits = c(-.38, 1.67), breaks = 1, labels = "") +
    ggplot2::labs(x = " ", y = NULL) + theme +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(), plot.margin = ggplot2::margin(2, 2, 2, 0, "mm"))
  plot <- patchwork::wrap_plots(means, concordance, nrow = 1, widths = c(3, 1.1))
  msp_panel(plot, list(classes = classes), 78, 66)
}

plasma_cohort_panels <- function(input, panels, overrides = character()) {
  books <- c("sex-effects" = "journal.pbio.3000870.s024.xlsx", "figure-data" = "journal.pbio.3000870.s037.xlsx")
  paths <- c(cohort_paths(input, books, overrides[intersect(names(overrides), names(books))]),
    fcg_lipidome_inputs(), "class-order" = analysis_current(
    "01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_gonadal.csv"))
  # --lipids, --fcg-reference and --class-order (21 Dec 2026): the FCG matrix, its Workflow 03
  # ttop_full_list.RData and class enrichment from another run, e.g. the deduplicated lipidome.
  fcg_keys <- intersect(names(overrides), c("lipids", "fcg-reference", "class-order"))
  paths[fcg_keys] <- unname(overrides[fcg_keys])
  paths[] <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  stopifnot(!any(dir.exists(paths)))
  dois <- c("sex-effects" = "https://doi.org/10.1371/journal.pbio.3000870.s024",
    "figure-data" = "https://doi.org/10.1371/journal.pbio.3000870.s037")
  provenance <- data.frame(path = unname(paths), resolved_path = unname(paths),
    sha256 = unname(vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    sha256_scope = "file_bytes", verification = "direct_file_bytes", source_url = unname(dois[names(paths)]))
  panel_inputs <- data.frame(panel = rep(panels, each = length(paths)),
    input = rep(names(paths), times = length(panels)), path = rep(unname(paths), times = length(panels)))

  human <- beyene_read_effects(paths[["sex-effects"]], paths[["figure-data"]])
  fcg <- fcg_lipidome_reference(paths)
  matched <- beyene_match_lipidomes(fcg$fit, human)
  message("Table S3b: ", nrow(matched), " matched sum compositions across ", length(unique(matched$class)), " classes.")
  result <- list(panels = list(), tables = list(TableS3b_human_plasma_lipidome_comparison = matched),
    provenance = provenance, panel_inputs = panel_inputs, section = "01_gonadal_sex_and_hepatic_lipid_homeostasis",
    title = "Mouse liver and human plasma lipidomics",
    description = sprintf(paste("Matches FCG liver Testes minus Ovaries to the published Beyene plasma lipid effects",
      "by class and sum composition. See [Beyene S5 Table](%s) and [Beyene S1 Data](%s) for the human effects."),
      dois[["sex-effects"]], dois[["figure-data"]]))
  colors <- get_color_palette("gonadal")
  # post_menopause: a darker shade of the female red, used only in Figure 1J's menopause column
  # Post-menopause is not the same as male.
  palette <- c(positive = colors[["Testes"]], negative = colors[["Ovaries"]], post_menopause = "#8c1c1c")
  if ("S2F" %in% panels) classes <- plasma_class_panel(matched, palette)
  # 1J is the class panel, the last panel of Figure 1: the bottom row of the figure is the design
  # schematic 1I and this panel. The sphingolipid chain panel that stood beside it is now Figure 3A,
  # and the C22 result it supports also sits in supplementary Figure S5. Figure S2F draws both scatters
  # through plasma_scatter_data()/plasma_scatter_plot(), and the bar form of the class panel with its
  # agreement text.
  if ("1J" %in% panels) result$panels[["1J"]] <- plasma_class_species_panel(matched, palette, paths[["class-order"]])
  if ("plasma_ether_lipids" %in% panels) result$panels[["plasma_ether_lipids"]] <- plasma_ether_panel(matched, palette)
  if ("S2F" %in% panels) {
    sex <- plasma_scatter_data(matched, "sex", supplementary = TRUE)
    meno <- plasma_scatter_data(matched, "meno", supplementary = TRUE)
    scatters <- patchwork::wrap_plots(plasma_scatter_plot(sex, palette, TRUE),
      plasma_scatter_plot(meno, palette, TRUE), ncol = 1)
    plot <- patchwork::wrap_plots(scatters, classes$plot, nrow = 1, widths = c(46, 92))
    audit <- cbind(fcg$audit, data.frame(beyene_measures = nrow(human), harmonized_measures = sum(!is.na(human$lipid)),
      matched_beyene_measures = sum(matched$n_beyene), matched_fcg_features = sum(matched$n_fcg_features)))
    result$panels[["S2F"]] <- msp_panel(plot, c(list(points = rbind(sex$points, meno$points),
      statistics = rbind(sex$statistics, meno$statistics)), classes$data,
      list(fcg_roster = fcg$roster, match_audit = audit)), 139, 102)
  }
  result
}
