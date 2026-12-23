# Figures 1J, 1K and S3A from the rebuilt human plasma lipid comparison.
# 20 December 2026: the sphingolipid chain panel spent the afternoon on a lipid Figure 3 and
# came back to 1K the same evening, when that figure was dropped (James: "Move panel D back
# to the end of Figure 1 as before"). Figure 1 runs A-K, with the class panel as 1J and the
# chain panel as 1K. Figure S3A still carries both scatters and the bar form of the class panel.
suppressPackageStartupMessages(source("scripts/core/beyene_plasma_lipidomics.R", local = TRUE))

plasma_scatter_data <- function(matched, contrast, supplementary = FALSE) {
  points <- data.frame(lipid = matched$lipid, fcg_log2FC = matched$fcg_log2FC,
    human_log2FC = matched[[paste0("human_", contrast, "_log2")]],
    agree = matched[[paste0("agree_", contrast)]], contrast = contrast)
  points$direction <- ifelse(points$agree & points$fcg_log2FC != 0,
    ifelse(points$fcg_log2FC > 0, "positive", "negative"), "discordant")
  # Retain the original S3A test for untied ranks and the Figure 1J asymptotic test.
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
# 58 matched compositions rather than SM's 21, over the same bins. It does not manufacture the
# chain-length trend, which has the same sign in each class on its own (mouse log2FC against
# N-acyl, Spearman rho: Cer +0.22 of 24, SM +0.27 of 21, HexCer +0.53 of 7), and it does not move
# the highlighted bins: the mouse maximum is still C22 and the human maximum still C24. What it
# changes is how much they rest on - mouse C22 goes from 3 species to 8, human C24 from 2 to 11.
plasma_sphingolipid_classes <- c("Cer", "SM", "HexCer", "Hex2Cer", "Hex3Cer", "GM3")

plasma_sphingolipid_panel <- function(matched, palette, supplementary = FALSE) {
  species <- matched[matched$class %in% plasma_sphingolipid_classes,
    c("lipid", "class", "fcg_log2FC", "human_sex_log2", "human_meno_log2")]
  stopifnot(nrow(species) == 58L, all(grepl("^[A-Za-z0-9-]+ [0-9]+:[0-9]+;O2$", species$lipid)))
  species$n_acyl <- as.integer(sub("^[A-Za-z0-9-]+ ([0-9]+):.*$", "\\1", species$lipid)) - 18L
  stopifnot(all(species$n_acyl %in% 14:28))
  # No figure says testes/ovaries (James, 20 December 2026); the lower case matches the
  # human strips beside it. Factor levels and column names are untouched, so no result moves.
  contrasts <- c(mouse = "Mouse liver\ngonadal male / female", sex = "Human plasma\nmen / women",
    meno = "Human plasma\npost / pre")
  if (supplementary) {
    species <- species[grepl("^[A-Za-z0-9-]+ [0-9]+:1;O2$", species$lipid), ]   # one total double bond
    stopifnot(nrow(species) == 36L)
  } else {
    contrasts <- contrasts[c("mouse", "sex")]
  }
  # 20 December 2026: one point per matched sum composition. A bar averaged 1-3 compositions and 4 of
  # the 11 bins held a single species, which the bar form hid. The bin means and the grey bands over
  # the C22 and C24 bins were dropped the same day: with every species shown the panel reads without
  # them. The bin means and counts stay in the source data, and the assertion below still checks that
  # both highlighted bins are positive, so the claim the legend makes cannot go stale unnoticed.
  # Figure S3A's copy of the panel changes with it, so the two still match.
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
    ggplot2::geom_hline(yintercept = 0, linewidth = .25) +
    ggplot2::geom_point(ggplot2::aes(colour = ifelse(log2FC > 0, "positive", "negative")), size = 1.1, stroke = 0,
      alpha = .9, position = ggplot2::position_jitter(width = .14, height = 0, seed = 1)) +
    ggplot2::facet_wrap(~contrast, ncol = 1, scales = "free_y", labeller = ggplot2::as_labeller(contrasts)) +
    ggplot2::scale_colour_manual(values = palette, guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(14, 28, 2)) +  # every second bin, now that each point is a species
    ggplot2::scale_y_continuous(n.breaks = 3) +
    # The same axis is titled the same way in Figures S10G and S12C (20 December 2026). In Figure 1K
    # the same words are wrapped onto two lines: at the 9 pt title size they run 41 mm on one line,
    # wider than the whole narrowed panel, so a single line would be cut off at the page edge.
    ggplot2::labs(x = if (supplementary) "N-acyl chain length (carbons)" else "N-acyl chain length\n(carbons)",
      y = if (supplementary) "log2 ratio" else msp_axis_title("Sphingolipid", "log2 ratio"),
      title = if (supplementary) "Sphingolipid chain length") +
    # 23 December 2026, James: "i want the font size the same size as the others". Base size 9 puts the
    # axis titles at the 9 pt the rest of Figure 1 uses and the tick labels at 7.2 pt, inside the
    # 21 December type rule's 7-9 pt band, so nothing is lifted by the clamp at save time any more.
    # Figure S3A's copy of this panel is untouched: every change here is gated on !supplementary.
    msp_theme(if (supplementary) 7 else 9) +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = if (supplementary) 7 else 7.5, colour = "black", lineheight = .95),
      plot.title = ggplot2::element_text(size = 8, hjust = .5), panel.spacing = grid::unit(2, "mm"))
  if (!supplementary) species$human_meno_log2 <- NULL
  # 23 December 2026, James: "please make 1K narrower so that it and 1J can be made bigger". One facet
  # column over eight x bins needs far less width than 1J's three, so 1K gives up 25 mm of the row to it
  # (68 -> 43) and both grow 8 mm taller. 43 mm still leaves 28 mm of plotting width, which puts the eight
  # N-acyl tick labels 3.7 mm apart at 7.2 pt (2.8 mm of digits) and holds the widest strip line, 26 mm.
  msp_panel(plot, list(sphingolipid_species = species, sphingolipid_chain_summary = chain),
    if (supplementary) 39 else 43, if (supplementary) 66 else 74)
}

# The FCG lipidome writes ether species as PC(O-34:1), so harmonised_lipid_class() already counts them
# inside PC/PE/LPC/LPE and Figure 1D shows them there. The Beyene matching splits them out by headgroup;
# this puts them back, so Figure 1J and Figure 1D share one class vocabulary.
plasma_ether_lump <- c("PC O-" = "PC", "PE O-" = "PE", "LPC O-" = "LPC", "LPE O-" = "LPE")

# Figure 1J (the class panel, 1L before 20 December 2026) in the style of Figure 1D: one row per lipid
# class, every matched species a point, the class mean a crossbar. Rows are Figure 1D's classes in
# Figure 1D's order (class_order is the Workflow 03 enrichment file Figure 1D itself reads), so the two
# panels can be read against each other. A discrete y axis fills from the bottom, so the enrichment
# file's own order - TG first - puts Cer at the top as in Figure 1D. Rows Figure 1D has but the human
# match does not are dropped, leaving 14 of its 20.
#
# Classes outside Figure 1D's vocabulary - Hex2Cer, Hex3Cer and GM3, 1-3 matched species each - are
# dropped, not folded into HexCer. They are distinct classes in the FCG export (lactosyl- and
# trihexosylceramide, and a ganglioside); Figure 1D keeps them apart from its 24 hexosylceramide
# species, and folding them would make this panel's HexCer row mean something Figure 1D's does not.
# They are absent from Figure 1D because they fall below lipid_class_min_species, not because they are
# unmeasured or weak: in the FCG liver the three Hex3Cer species reach t = -11.2, -10.0 and -7.4.
plasma_class_species_panel <- function(matched, palette, class_order) {
  species <- matched[, c("class", "lipid", "fcg_log2FC", "human_sex_log2", "human_meno_log2")]
  species$class <- ifelse(species$class %in% names(plasma_ether_lump),
    plasma_ether_lump[species$class], species$class)
  rows <- unique(utils::read.csv(class_order, stringsAsFactors = FALSE)$lipid_class)
  dropped <- sort(setdiff(unique(species$class), rows))
  species <- species[species$class %in% rows, ]
  species$class <- droplevels(factor(species$class, levels = rows))
  stopifnot(nrow(species) > 0L, nlevels(species$class) == 14L, length(dropped) == 3L)
  message("Figure 1J: ", nrow(species), " species in ", nlevels(species$class), " of Figure 1D's ",
    length(rows), " classes; dropped (not in Figure 1D): ", paste(dropped, collapse = ", "), ".")

  # 23 December 2026, James: name the comparison rather than the jargon. The order is kept as
  # after / before, because the value plotted is log2(post / pre) and the two columns beside it
  # are ratios; writing "before / after" would invert what the points mean.
  contrasts <- c(fcg_log2FC = "Mouse liver\nmale / female", human_sex_log2 = "Human plasma\nmen / women",
    human_meno_log2 = "Human females\nafter / before\nmenopause")
  # 20 December 2026, second pass: the panel drew 792 points over 42 cells with nothing to read them by.
  # Two changes, both about emphasis rather than content. (1) Rows are ordered by the mouse class mean
  # instead of by Figure 1D's order, so the mouse column reads as one male-to-female gradient and the two
  # human columns are read against that ordering rather than against an order unrelated to any of them.
  # The cross-reading against Figure 1D now rests on the class names, which are the same 14. (2) The class
  # mean comes back as the foreground layer - a crossbar per cell - with the species dropped to a light
  # background, so the eye reads 42 means first and 264 species second. The means were dropped on
  # 20 December when the panel was points-only; they are restored here in the opposite role.
  class_mouse <- tapply(species$fcg_log2FC, species$class, mean)
  species$class <- factor(as.character(species$class), levels = names(sort(class_mouse)))
  # 23 December 2026, James: "i want the lipid classes that are significantly (i) concordant between
  # left mouse panel and human middle panel and (ii) female-biased in middle human panel and
  # pre-menopause biased in right human panel annotated with a star".
  #
  # (i) Concordance, per class: an exact two-sided binomial test on the number of species whose mouse
  #     and human sex effects share a sign, against one half. Starred only when agreement is above
  #     half, so a class that significantly DISagrees is never marked as agreeing.
  # (ii) Direction, per class: two-sided Wilcoxon signed-rank tests that the human sex effects, and
  #     the human menopause effects, differ from zero. Starred only when both medians are negative,
  #     that is higher in women and higher before menopause.
  # Each family is corrected across the fourteen classes with Benjamini-Hochberg, and a star means
  # q <= 0.05. Classes hold 4 to 58 species, so a small class cannot reach significance whatever its
  # effect: an unstarred row is not evidence of disagreement, only of too few species to tell.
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
  class_tests$star_concordant <- class_tests$q_concordance <= .05 & class_tests$agree_pct > 50
  class_tests$q_rho <- stats::p.adjust(class_tests$p_rho, "BH")
  class_tests$star_female_and_pre <- class_tests$q_sex <= .05 & class_tests$median_sex < 0 &
    class_tests$q_meno <= .05 & class_tests$median_meno < 0
  # The combination James called the result of the panel: higher in women AND higher after menopause,
  # which is the opposite of what estrogen loss alone predicts. It is marked with a dagger so that the
  # two asked-for criteria and this one cannot be confused. 23 December 2026.
  class_tests$dagger_female_and_post <- class_tests$q_sex <= .05 & class_tests$median_sex < 0 &
    class_tests$q_meno <= .05 & class_tests$median_meno > 0
  # The star sits in the column whose comparison completes the claim: concordance with the mouse is
  # marked in the human sex column, the female-and-pre-menopausal direction in the menopause column.
  starred <- function(cls, column, symbol) if (length(cls))
    data.frame(class = cls, contrast = column, symbol = symbol) else
    data.frame(class = character(0), contrast = character(0), symbol = character(0))
  stars <- rbind(
    starred(class_tests$class[class_tests$star_concordant], "human_sex_log2", "*"),
    starred(class_tests$class[class_tests$star_female_and_pre], "human_meno_log2", "*"),
    starred(class_tests$class[class_tests$dagger_female_and_post], "human_meno_log2", "\u2020"))
  stars$class <- factor(as.character(stars$class), levels = levels(species$class))
  stars$contrast <- factor(as.character(stars$contrast), levels = names(contrasts))
  message("Figure 1J: concordant with mouse ",
    paste(c(class_tests$class[class_tests$star_concordant], "none")[1], collapse = ", "),
    "; female and pre-menopausal ",
    paste(c(class_tests$class[class_tests$star_female_and_pre], "none")[1], collapse = ", "),
    "; female and post-menopausal ",
    paste(class_tests$class[class_tests$dagger_female_and_post], collapse = ", "), ".")

  long <- do.call(rbind, lapply(names(contrasts), function(k)
    data.frame(class = species$class, lipid = species$lipid, value = species[[k]],
      contrast = factor(k, levels = names(contrasts)))))
  long$direction <- ifelse(long$value > 0, "positive", "negative")
  # 23 December 2026, James: in the menopause column a positive value means higher AFTER menopause,
  # which is still a female state and must not carry the male colour. Those points are dark red;
  # the pre-menopausal side keeps the female red, so the column reads as one sex throughout.
  long$direction[long$contrast == "human_meno_log2" & long$direction == "positive"] <- "post_menopause"
  # The class means are no longer drawn (James, 20 December 2026, for the second time:
  # dropped on the morning of 20 December, restored by the emphasis pass, dropped again
  # here). They stay in the panel's source data, and Figure S3A still draws them as bars
  # with the per-class counts and direction-agreement percentages.
  means <- stats::aggregate(value ~ class + contrast, long, mean)
  n_species <- table(species$class)

  plot <- ggplot2::ggplot(long, ggplot2::aes(value, class)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32", linewidth = .24) +
    # 20 December 2026, James: the species points keep the size and opacity they had before the
    # emphasis pass (1.1 and .85, not .9 and .32). With the class means gone as well, the species
    # scatter is the panel's only layer again, as it was before that pass.
    ggplot2::geom_point(ggplot2::aes(colour = direction), size = 1.1, stroke = 0, alpha = .85,
      position = ggplot2::position_jitter(height = .2, width = 0, seed = 1)) +
    ggplot2::geom_text(data = stars, ggplot2::aes(x = Inf, y = class, label = symbol),
      inherit.aes = FALSE, hjust = 1.15, vjust = .62, size = 8, size.unit = "pt", colour = "grey15") +
    ggplot2::facet_grid(~contrast, scales = "free_x", labeller = ggplot2::as_labeller(contrasts)) +
    ggplot2::scale_colour_manual(values = palette, guide = "none") +
    ggplot2::scale_x_continuous(breaks = scales::breaks_extended(n = 4)) +
    ggplot2::scale_y_discrete(labels = function(x) sprintf("%s (%d)", x, n_species[x])) +
    # 23 December 2026, James: "i want the font size the same size as the others". Base size 9 puts the
    # x axis title at the 9 pt Figures 1B-1D use; the tick labels and the two-line strips are set here at
    # 7 and 7.5 pt rather than left to the save-time clamp, which was silently lifting 5.6, 6.2 and 6.5 pt
    # text to the 7 pt floor and so printed three nominal sizes as one.
    ggplot2::labs(x = "Species log2 ratio", y = NULL) + msp_theme(9) +
    ggplot2::theme(axis.text = ggplot2::element_text(size = 7),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 7.5, lineheight = .95),
      panel.spacing.x = grid::unit(1.4, "mm"))
  # Widened when the species scatter was dropped from the row (20 December 2026), then re-cut on
  # 23 December 2026 when James asked for 1K to be narrowed so that both panels could be drawn bigger.
  # 1J keeps 83 of the ~126 mm the row leaves the two of them once 1I is redrawn at 18 mm, which gives
  # each of the three facets 20.9 mm: wider than the 18.5 mm its longest strip line needs at 7.5 pt, and
  # wider than the 18.3 mm of digits the menopause facet's five tick labels need at 7 pt.
  msp_panel(plot, list(species = species, class_means = means, class_tests = class_tests), 83, 74)
}

# Figure S3C: what Figure 1J's ether lumping hides. 23 December 2026, James: keep 1J lumped "for
# consistency with 1D... but that would make a great supp figure".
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
  if (length(dropped)) message("Figure S3C: dropped (only one form matched): ", paste(dropped, collapse = ", "), ".")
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
  message("Figure S3C: ether ", sum(post & species$form == "ether"), " of ", sum(species$form == "ether"),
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

  contrasts <- c(fcg_log2FC = "Mouse liver\nmale / female", human_sex_log2 = "Human plasma\nmen / women",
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

# Figure S3A keeps the class means as bars with the per-class n and direction agreement beside them.
plasma_class_panel <- function(matched, palette) {
  classes <- matched |>
    dplyr::group_by(class) |>
    dplyr::summarise(n = dplyr::n(), mouse_pct = 100 * (2^mean(fcg_log2FC) - 1),
      sex_pct = 100 * (2^mean(human_sex_log2) - 1), meno_pct = 100 * (2^mean(human_meno_log2) - 1),
      n_agree_sex = sum(agree_sex), n_agree_meno = sum(agree_meno),
      agree_sex_pct = 100 * mean(agree_sex), agree_meno_pct = 100 * mean(agree_meno), .groups = "drop") |>
    dplyr::arrange(mouse_pct)
  # Matches the sphingolipid block beside it in Figure S3A (James, 20 December 2026).
  contrast_labels <- c(mouse_pct = "Mouse liver\ngonadal\nmale / female", sex_pct = "Human\nplasma\nmen / women",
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
  # (James, 23 December 2026: "post menopause is not the same as male").
  palette <- c(positive = colors[["Testes"]], negative = colors[["Ovaries"]], post_menopause = "#8c1c1c")
  if ("S3A" %in% panels) classes <- plasma_class_panel(matched, palette)
  # 20 December 2026: the species scatter was dropped from Figure 1 and the class panel took its
  # letter, so 1J is the class panel. The sphingolipid chain panel went out to a lipid Figure 3
  # that afternoon and came back to 1K the same evening, when that figure was dropped (James:
  # "Move panel D back to the end of Figure 1 as before"). The C22 result it supports now sits
  # in supplementary Figure S10. Figure S3A still draws both
  # scatters through plasma_scatter_data()/plasma_scatter_plot(), and keeps the bar form of the
  # class panel with its agreement text, so no number leaves the paper.
  if ("1J" %in% panels) result$panels[["1J"]] <- plasma_class_species_panel(matched, palette, paths[["class-order"]])
  if ("1K" %in% panels) result$panels[["1K"]] <- plasma_sphingolipid_panel(matched, palette)
  if ("S3C" %in% panels) result$panels[["S3C"]] <- plasma_ether_panel(matched, palette)
  if ("S3A" %in% panels) {
    sex <- plasma_scatter_data(matched, "sex", supplementary = TRUE)
    meno <- plasma_scatter_data(matched, "meno", supplementary = TRUE)
    sm <- plasma_sphingolipid_panel(matched, palette, supplementary = TRUE)
    scatters <- patchwork::wrap_plots(plasma_scatter_plot(sex, palette, TRUE),
      plasma_scatter_plot(meno, palette, TRUE), ncol = 1)
    plot <- patchwork::wrap_plots(scatters, sm$plot, classes$plot, nrow = 1, widths = c(46, 42, 92))
    audit <- cbind(fcg$audit, data.frame(beyene_measures = nrow(human), harmonized_measures = sum(!is.na(human$lipid)),
      matched_beyene_measures = sum(matched$n_beyene), matched_fcg_features = sum(matched$n_fcg_features)))
    result$panels[["S3A"]] <- msp_panel(plot, c(list(points = rbind(sex$points, meno$points),
      statistics = rbind(sex$statistics, meno$statistics)), sm$data, classes$data,
      list(fcg_roster = fcg$roster, match_audit = audit)), 180, 102)
  }
  result
}
