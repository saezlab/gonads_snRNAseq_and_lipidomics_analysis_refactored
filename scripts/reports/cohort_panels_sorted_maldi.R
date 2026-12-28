# Figure S16F: lipid by lipid, does the sex x zone interaction measured in
# magnetically sorted hepatocytes agree with the one measured by MALDI-MSI?
#
# Sorted fractions: every species of both ion modes, TIC-normalised areas, one
# feature per name (higher pooled-QC mean), per-mouse log2 PC / PP and the
# female minus male difference, tested as in S16E (pooled t-test, 5 v 5, and the
# exact test over the 252 relabellings of sex).
# MALDI-MSI: the Workflow 24 ion tables (Table S26), FISH zones. Experiment 4
# (three female and three male cores) carries the interaction test; Experiment 2
# (one section per sex) is a sign check only. Flagged Experiment 4 ions are left out.
# Matching is by m/z. A sorted species detected in negative mode as [M-H]- is
# placed at its own reference m/z (primary). A species without a negative-mode
# [M-H]- ion (PC, SM, Cer ... seen as acetate adducts or only in positive mode)
# is placed at [M+Cl]-, and PC/SM also at [M-CH3]- (tentative). An ion matches
# when the target lies inside its m/z bin widened by 5 ppm. Each MALDI ion keeps
# one sorted species: primary before tentative, then the lower QC CV.

SORTED_MALDI_MASSES <- c(proton = 1.007276, chloride = 34.969402, methyl = 15.023475)
SORTED_MALDI_ADDUCTS <- c("[M-H]-" = -1.007276, "[M+CH3COO]-" = 59.013851, "[M+Hac-H]-" = 59.013851,
  "[M+H]+" = 1.007276, "[M+Na]+" = 22.989218, "[M+NH4]+" = 18.033823, "[M+H-H2O]+" = 1.007276 - 18.010565)
SORTED_MALDI_PPM <- 5
SORTED_MALDI_ALPHA <- 0.1
SORTED_MALDI_TABLES <- c(
  expt4 = "results/current/04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/tables/TableS26_expt4_ion_statistics.csv",
  expt2 = "results/current/04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/tables/TableS26_expt2_ion_statistics.csv")

sorted_maldi_species <- function(path) {
  dplyr::bind_rows(lapply(c("neg", "pos"), function(mode) {
    export <- "Normalized_TIC/Normalized-TIC_curated_TIC.txt"
    profiles <- sorted_fraction_profiles(path, mode, export, experiment = SORTED_LIPID_EXPERIMENT)
    lines <- assay_sorted_fraction_lines(path, mode, export)
    meta <- utils::read.delim(text = sub("\r$", "", lines[-seq_len(4L)]), check.names = FALSE, quote = "",
      colClasses = c(`Alignment ID` = "character"))
    # Realigned on Alignment ID since 22 December 2026 (gap B): the profile rows are now the
    # Workflow 49 kept features under their Workflow 50 crosswalk names, so matching on the
    # delivery's own metabolite name no longer identifies them.
    meta <- meta[match(profiles$features$alignment_id, meta[["Alignment ID"]]), ]
    stopifnot(identical(meta[["Alignment ID"]], profiles$features$alignment_id))
    reference <- suppressWarnings(as.numeric(meta[["Reference m/z"]]))
    reference[is.na(reference)] <- as.numeric(meta[["Average Mz"]][is.na(reference)])
    shift <- unname(SORTED_MALDI_ADDUCTS[meta[["Adduct type"]]])
    delta <- sorted_pc_minus_pp(profiles)
    sex <- profiles$samples$sex[match(1:10, profiles$samples$mouse)]
    female <- sex == "Female"
    stopifnot(sum(female) == 5L, sum(!female) == 5L)
    f <- delta[, female, drop = FALSE]
    m <- delta[, !female, drop = FALSE]
    pooled <- sqrt(((rowSums((f - rowMeans(f))^2)) + rowSums((m - rowMeans(m))^2)) / 8)
    t_value <- (rowMeans(f) - rowMeans(m)) / (pooled * sqrt(2 / 5))
    one_sample <- function(x) 2 * stats::pt(-abs(rowMeans(x) / (apply(x, 1L, stats::sd) / sqrt(5))), 4)
    relabellings <- utils::combn(10L, 5L)
    null <- apply(relabellings, 2L, function(i) rowMeans(delta[, i, drop = FALSE]) - rowMeans(delta[, -i, drop = FALSE]))
    observed <- rowMeans(f) - rowMeans(m)
    data.frame(sorted_feature = rownames(delta), species = trimws(sub("\\|.*$", "", rownames(delta))),
      class = profiles$features$class, ion_mode = mode, adduct = meta[["Adduct type"]],
      neutral_mass = reference - shift, qc_cv = profiles$features$qc_cv,
      sorted_female_log2_PC_PP = rowMeans(f), sorted_female_p = one_sample(f),
      sorted_male_log2_PC_PP = rowMeans(m), sorted_male_p = one_sample(m),
      sorted_interaction = observed, sorted_interaction_t = t_value,
      sorted_interaction_p = 2 * stats::pt(-abs(t_value), 8),
      sorted_interaction_exact_p = rowMeans(abs(null) >= abs(observed) - 1e-12), row.names = NULL)
  }))
}

sorted_maldi_targets <- function(species) {
  primary <- species$ion_mode == "neg" & species$adduct == "[M-H]-"
  deprotonated <- unique(species$species[primary])
  tentative <- !primary & !species$species %in% deprotonated & !is.na(species$neutral_mass)
  methyl <- tentative & species$class %in% c("PC", "EtherPC", "LPC", "EtherLPC", "SM")
  pick <- function(rows, tier, adduct, offset) {
    x <- species[rows, , drop = FALSE]
    x$tier <- tier
    x$maldi_adduct <- adduct
    x$target_mz <- x$neutral_mass + offset
    x
  }
  dplyr::bind_rows(pick(primary, "primary", "[M-H]-", -SORTED_MALDI_MASSES[["proton"]]),
    pick(tentative, "tentative", "[M+Cl]-", SORTED_MALDI_MASSES[["chloride"]]),
    pick(methyl, "tentative", "[M-CH3]-", -SORTED_MALDI_MASSES[["methyl"]]))
}

sorted_maldi_match <- function(targets, ions) {
  hits <- lapply(seq_len(nrow(targets)), function(i) {
    tolerance <- targets$target_mz[i] * SORTED_MALDI_PPM * 1e-6
    which(ions$mz_low - tolerance <= targets$target_mz[i] & ions$mz_high + tolerance >= targets$target_mz[i])
  })
  n <- lengths(hits)
  out <- targets[rep(seq_len(nrow(targets)), n), , drop = FALSE]
  matched <- ions[unlist(hits), , drop = FALSE]
  names(matched) <- paste0("maldi_", names(matched))
  out <- cbind(out, matched, row.names = NULL)
  out$delta_ppm <- (out$maldi_mz - out$target_mz) / out$target_mz * 1e6
  out$n_sorted_species_on_ion <- stats::ave(out$species, out$maldi_id, out$tier, FUN = function(x) length(unique(x)))
  # one sorted species per MALDI ion: primary before tentative, then the lower QC CV
  out <- out[order(out$maldi_id, out$tier != "primary", out$qc_cv), ]
  out[!duplicated(out$maldi_id), , drop = FALSE]
}

sorted_maldi_summary <- function(matched, experiment, p_column = NULL) {
  dplyr::bind_rows(lapply(c("primary", "all"), function(tier) {
    x <- if (tier == "all") matched else matched[matched$tier == tier, ]
    same <- sign(x$sorted_interaction) == sign(x$maldi_interaction)
    rho <- suppressWarnings(stats::cor.test(x$sorted_interaction, x$maldi_interaction, method = "spearman", exact = FALSE))
    base <- data.frame(experiment = experiment, tier = tier, n_ions = nrow(x), n_species = length(unique(x$species)),
      spearman_rho = unname(rho$estimate), spearman_p = rho$p.value, n_same_sign = sum(same),
      sign_binomial_p = stats::binom.test(sum(same), nrow(x))$p.value)
    if (is.null(p_column)) return(transform(base, alpha = NA_real_))
    dplyr::bind_rows(lapply(c(0.05, 0.1), function(alpha) {
      s <- x$sorted_interaction_p < alpha
      g <- x[[p_column]] < alpha
      table <- matrix(c(sum(!s & !g), sum(s & !g), sum(!s & g), sum(s & g)), 2L)
      transform(base, alpha = alpha, n_sorted_significant = sum(s), n_maldi_significant = sum(g),
        n_both_same_sign = sum(s & g & same), n_both_opposite_sign = sum(s & g & !same),
        pct_sorted_significant_replicated = 100 * sum(s & g & same) / max(1L, sum(s)),
        jaccard_pct = 100 * sum(s & g & same) / max(1L, sum(s | g)),
        fisher_greater_p = stats::fisher.test(table, alternative = "greater")$p.value,
        n_same_sign_maldi_significant = sum(same & g))
    }))
  }))
}

sorted_maldi_concordance <- function(path, tables = SORTED_MALDI_TABLES) {
  species <- sorted_maldi_species(path)
  targets <- sorted_maldi_targets(species)
  expt4 <- utils::read.csv(tables[["expt4"]], check.names = FALSE)
  expt2 <- utils::read.csv(tables[["expt2"]], check.names = FALSE)
  stopifnot(nrow(expt4) == 564L, nrow(expt2) == 373L)
  expt4 <- expt4[!expt4$flagged, c("id", "mz", "mz_low", "mz_high", "log2fc_pericentral_vs_periportal_female",
    "log2fc_pericentral_vs_periportal_male", "interaction_female_minus_male", "pval_interaction", "padj_interaction",
    "category", "figure4_lipid", "expt2_matched_id")]
  names(expt4) <- sub("^log2fc_pericentral_vs_periportal_", "log2_PC_PP_", sub("^interaction_female_minus_male$", "interaction", names(expt4)))
  expt2$interaction <- expt2$log2fc_pericentral_vs_periportal_female - expt2$log2fc_pericentral_vs_periportal_male
  expt2 <- expt2[, c("id", "mz", "mz_low", "mz_high", "log2fc_pericentral_vs_periportal_female",
    "log2fc_pericentral_vs_periportal_male", "interaction", "category")]
  names(expt2) <- sub("^log2fc_pericentral_vs_periportal_", "log2_PC_PP_", names(expt2))
  m4 <- sorted_maldi_match(targets, expt4)
  m2 <- sorted_maldi_match(targets, expt2)
  summary <- dplyr::bind_rows(sorted_maldi_summary(m4, "expt4", "maldi_pval_interaction"), sorted_maldi_summary(m2, "expt2"))
  zonation <- dplyr::bind_rows(lapply(list(expt4 = m4, expt2 = m2), function(x) {
    dplyr::bind_rows(lapply(c("female", "male"), function(sex) {
      a <- x[[paste0("sorted_", sex, "_log2_PC_PP")]]
      b <- x[[paste0("maldi_log2_PC_PP_", sex)]]
      rho <- suppressWarnings(stats::cor.test(a, b, method = "spearman", exact = FALSE))
      data.frame(sex = sex, n_ions = nrow(x), spearman_rho = unname(rho$estimate), spearman_p = rho$p.value,
        n_same_sign = sum(sign(a) == sign(b)))
    }))
  }), .id = "experiment")
  e2 <- m2[, c("maldi_id", "maldi_interaction", "species")]
  names(e2) <- c("expt2_id", "expt2_interaction", "expt2_species")
  ions <- merge(m4, e2, by.x = "maldi_expt2_matched_id", by.y = "expt2_id", all.x = TRUE, sort = FALSE)
  ions$expt2_interaction[!is.na(ions$expt2_species) & ions$expt2_species != ions$species] <- NA
  ions$same_sign <- sign(ions$sorted_interaction) == sign(ions$maldi_interaction)
  ions$expt2_same_sign <- ifelse(is.na(ions$expt2_interaction), NA, sign(ions$expt2_interaction) == sign(ions$sorted_interaction))
  ions$concordant <- ions$sorted_interaction_p < SORTED_MALDI_ALPHA & ions$maldi_pval_interaction < SORTED_MALDI_ALPHA & ions$same_sign
  ions$discordant <- ions$sorted_interaction_p < SORTED_MALDI_ALPHA & ions$maldi_pval_interaction < SORTED_MALDI_ALPHA & !ions$same_sign
  ions <- ions[order(ions$maldi_pval_interaction), c("species", "sorted_feature", "class", "ion_mode", "adduct", "tier",
    "maldi_adduct", "target_mz", "maldi_id", "maldi_mz", "delta_ppm", "n_sorted_species_on_ion", "qc_cv",
    "sorted_female_log2_PC_PP", "sorted_female_p", "sorted_male_log2_PC_PP", "sorted_male_p", "sorted_interaction",
    "sorted_interaction_t", "sorted_interaction_p", "sorted_interaction_exact_p", "maldi_log2_PC_PP_female",
    "maldi_log2_PC_PP_male", "maldi_interaction", "maldi_pval_interaction", "maldi_padj_interaction", "maldi_category",
    "maldi_figure4_lipid", "same_sign", "concordant", "discordant", "maldi_expt2_matched_id", "expt2_interaction",
    "expt2_same_sign")]
  names(ions) <- sub("^maldi_expt2_matched_id$", "expt2_id", names(ions))
  rownames(ions) <- NULL
  list(species = species, ions = ions, expt2_ions = m2, summary = summary, zonation = zonation)
}

# S16F names, placed by hand for the male-minus-female layout: ten names of up to half the panel's width sit
# around the seven ions in the upper right and the three in the lower left,
# and at 7 pt ggrepel leaves two pairs overprinted at any padding. x, y: left end and middle of the name;
# from_x, from_y: where its leader starts. The points themselves are never moved; the panel stops if the set changes.
SORTED_MALDI_LABELS <- utils::read.csv(text = "label,x,y,from_x,from_y
SM(18:1;O2/22:0),-.66,.33,-.09,.325
PE(18:0_22:6),-.56,.27,-.09,.265
PE(20:1_22:6),-.56,.21,-.09,.205
PE(20:0_22:6),-.56,.15,-.09,.145
PE(16:1_22:6),-.56,.09,-.09,.085
PE(17:0_22:6),-.56,.03,-.09,.025
CL(18:1_18:2_18:2_20:3),-.90,-.03,-.09,-.035
PI(16:0_18:2),-.92,-.30,-.47,-.32
SM(18:1;O2/16:0),-1.00,-.50,-.45,-.47
PI(18:0_18:2),-.92,-.69,-.47,-.68")

sorted_maldi_panel <- function(path, tables = SORTED_MALDI_TABLES) {
  result <- sorted_maldi_concordance(path, tables)
  ions <- result$ions
  all <- result$summary[result$summary$experiment == "expt4" & result$summary$tier == "all" &
    result$summary$alpha %in% SORTED_MALDI_ALPHA, ]
  stopifnot(nrow(all) == 1L)
  ions$group <- factor(ifelse(ions$concordant, "concordant", ifelse(ions$discordant, "discordant", "other")),
    levels = c("other", "discordant", "concordant"))
  ions <- ions[order(ions$group), ]
  # Both axes are drawn male minus female, the convention of Figure 6I and Figure 7H, so that the
  # sorted-fraction result reads the same way in the main figures and in this supplement. The saved
  # contrast is female minus male, so both axes are negated here. Negating BOTH leaves the Spearman
  # correlation and the sign-agreement counts unchanged, which is why the printed statistics are not
  # recomputed; negating one alone would silently invert the rho this panel prints.
  ions$sorted_interaction <- -ions$sorted_interaction
  ions$maldi_interaction <- -ions$maldi_interaction
  labelled <- ions[ions$concordant, ]
  labelled$label <- sub(";O2$", "", labelled$species)
  if (!setequal(labelled$label, SORTED_MALDI_LABELS$label))
    stop("The named ions of S16F changed; place their labels again in SORTED_MALDI_LABELS", call. = FALSE)
  labelled <- merge(labelled, SORTED_MALDI_LABELS, by = "label")
  note <- sprintf("\u03c1 = %.2f, p = %s\n%d of %d sorted\np < %.1f replicate", all$spearman_rho,
    formatC(all$spearman_p, digits = 1, format = "g"), all$n_both_same_sign, all$n_sorted_significant, SORTED_MALDI_ALPHA)
  plot <- ggplot2::ggplot(ions, ggplot2::aes(sorted_interaction, maldi_interaction)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey62", linewidth = .25, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey62", linewidth = .25, linetype = "dashed") +
    ggplot2::geom_point(ggplot2::aes(colour = group, size = group, shape = group), stroke = .35) +
    ggplot2::geom_segment(data = labelled[!is.na(labelled$from_x), ], ggplot2::aes(x = from_x, y = from_y,
      xend = sorted_interaction, yend = maldi_interaction), linewidth = .2) +
    ggplot2::geom_text(data = labelled, ggplot2::aes(x = x, y = y, label = label), hjust = 0, size = 7 / ggplot2::.pt,
      family = manuscript_panel_font) +
    ggplot2::annotate("text", x = Inf, y = -Inf, label = note, hjust = 1.02, vjust = -.3, size = 6 / ggplot2::.pt,
      family = manuscript_panel_font, lineheight = .95) +
    ggplot2::scale_colour_manual(values = c(other = "grey72", discordant = "grey45", concordant = "black"), guide = "none") +
    ggplot2::scale_size_manual(values = c(other = .9, discordant = 1.1, concordant = 1.3), guide = "none") +
    ggplot2::scale_shape_manual(values = c(other = 16, discordant = 1, concordant = 16), guide = "none") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(.22, .05))) +
    ggplot2::labs(x = msp_axis_title("Sorted hepatocytes", "male \u2212 female, log2 PC / PP", second_line = TRUE),
      y = msp_axis_title("MALDI-MSI", "male \u2212 female, log2 PC / PP", second_line = TRUE)) +
    msp_theme(7) + msp_markdown_titles()
  message(sprintf("S16F: %d matched ions (%d primary); rho %.2f (p %.2g); %d of %d sorted p < %.1f replicate in Experiment 4",
    all$n_ions, sum(ions$tier == "primary"), all$spearman_rho, all$spearman_p, all$n_both_same_sign,
    all$n_sorted_significant, SORTED_MALDI_ALPHA))
  msp_panel(plot, list(sorted_maldi_ions = result$ions, sorted_maldi_summary = result$summary,
    sorted_maldi_zonation = result$zonation, sorted_maldi_species = result$species,
    sorted_maldi_expt2_ions = result$expt2_ions), 68, 56)  # 95 + 68 mm, with S16G: the three share a row of Figure S16 (28 Dec 2026)
}

# ---------------------------------------------------------------------------------
# Figure 5F: do the two SPATIAL assays agree about zonation itself?
#
# IT WAS FIGURE 5G UNTIL 28 DECEMBER 2026. James: "swap f and g, because sex-agnostic (g) should come
# before sex-biased (f)". This panel is the sex-agnostic one, so it comes first and is Figure 5F now;
# the MALDI zonation x sex scatter it used to sit under is Figure 5G and has moved below it. The panels
# exchanged letters AND places in the left column, so that F still reads before G down the page.
#
# SQUARED TO 175 x 175 pt THE SAME DAY. James: "5g: can you make it format-wise as close as possible
# to 5f", answered 18: "5G becomes shorter, like 5F". The page was 176 x 204 pt; it is redrawn at the
# square of the panel it is matched to, not scaled to it. The 29 pt of height that frees is what pays
# for the merged Figure 5E cartoon above (see figure_5e_design_schematic.R). What else was brought into
# line with that panel: one-line bold-keyword axis titles instead of two-line markdown ones, and the
# four Figure 5 ions named on their points in 7 pt bold with a leader, by hand-placed spots, exactly as
# maldi_scatter_labels() names them in Figure 5G.
#
# ONLY THREE OF THE FOUR ION NAMES CAN BE DRAWN, and that is a fact about the sorted lipidome, not a
# choice. CerP 40:1;O2 (m/z 700.56, imaged in Figure 5H) has no sorted measurement at all - the sorted
# lipidome contains no ceramide-phosphate species - so it is not among the 126 matched ions and has no
# point here to label, for the same reason its facet left the Figure 5H zonation plot. The legend says
# so. The other three - SM 40:1;O2, PI 36:2 and PI 40:6 - are named, and the set is asserted below.
#
# S16F above asks the hard question - whether the sex x zone INTERACTION replicates
# between magnetically sorted hepatocytes and MALDI-MS imaging. This panel asks the
# prior one: ion by ion, over the same 126 matches, does a lipid that the sorted
# fractions place pericentrally also read pericentral in the image? It is the
# cross-assay control the figure needs before any interaction is believed, and it
# belongs in the main figure because both assays are main-figure assays.
#
# One point per matched ion, not two: the plotted value is the mean of the female and
# the male log2 PC / PP in each assay, so the panel is about zonation and not about
# sex. The two sexes' correlations are printed as well, because a mean can agree while
# neither sex does. All three are asserted below.
#
# The matches, the m/z matching rules and the flagging are S16F's: this reads the
# committed source table that S16F writes (FigureS16F_sorted_maldi_ions.csv), so the
# two panels cannot drift apart. Nothing here is recomputed from the deliveries.
#
# Axes are log2 PC / PP, pericentral over periportal, in both assays and in the saved
# table - NOT negated as Figure 5G negates its zonation axis and not male minus female
# as S16F draws its interaction, because both axes here are the same quantity in two
# assays and the panel is read as a 45 degree agreement plot.
SORTED_MALDI_ZONATION_RHO <- c(mean = .299, female = .251, male = .324)
# The Pearson r of the SAME pair of columns the panel plots, recomputed on every run and asserted
# against this number. It is what the trend line is annotated with (James, 28 December 2026: "add a
# trend line annotated with the correlation coefficient"), because a least-squares line is a Pearson
# object and a rank correlation is not. It is NOT the rho above: r = 0.249 against rho = 0.299, and
# the legend keeps the rank correlation and its p value where they are named as such.
SORTED_MALDI_ZONATION_PEARSON <- .2492
# The head room above the cloud, as a share of the drawn y range. It was .30 while the three-line
# statistics block stood in the top left corner; with that block gone the panel needs only what the
# two upper ion names take, and .10 leaves the topmost of them (PI 40:6 at y 0.418) 0.055 clear of
# the axis.
FIG5F_HEADROOM <- .10
SORTED_MALDI_ZONATION_N <- 126L
# The four ions Figure 5H and Figure 5I image, and where each name is set on this panel. text_x,
# text_y is the end of the name the leader does NOT leave from, in data units; hjust says which end
# that is, as in maldi_scatter_labels(). CerP 40:1;O2 carries no spot because the sorted lipidome has
# no ceramide-phosphate species and the ion is therefore not among the 126 matches (see above).
SORTED_MALDI_ZONATION_IONS <- c("CerP 40:1;O2", "SM 40:1;O2", "PI 36:2", "PI 40:6")
SORTED_MALDI_ZONATION_SPOTS <- utils::read.csv(text = "label,text_x,text_y,hjust
SM 40:1;O2,.38,.310,0
PI 40:6,.47,.418,0
PI 36:2,.06,-.285,0")
# The envelope the panel was laid out for, a hundredth of a unit outside the data as it stands
# (sorted -.533 to .750, MALDI -.300 to .431). The axes are left to ggplot's expansion rather than
# fixed to these numbers, so this is an assertion and not a clipping rule: a point that leaves the
# envelope means the matching or the source table has changed and the panel has to be looked at.
SORTED_MALDI_ZONATION_LIMITS <- list(sorted = c(-.54, .76), maldi = c(-.31, .44))

sorted_maldi_zonation <- function(path) {
  ions <- utils::read.csv(path, check.names = FALSE)
  ions$sorted_zonation <- (ions$sorted_female_log2_PC_PP + ions$sorted_male_log2_PC_PP) / 2
  ions$maldi_zonation <- (ions$maldi_log2_PC_PP_female + ions$maldi_log2_PC_PP_male) / 2
  ions$same_sign_zonation <- sign(ions$sorted_zonation) == sign(ions$maldi_zonation)
  ions
}

sorted_maldi_zonation_rho <- function(ions) {
  one <- function(label, a, b) {
    test <- suppressWarnings(stats::cor.test(a, b, method = "spearman", exact = FALSE))
    data.frame(contrast = label, n_ions = length(a), spearman_rho = unname(test$estimate),
      spearman_p = test$p.value, n_same_sign = sum(sign(a) == sign(b)))
  }
  dplyr::bind_rows(
    one("mean of sexes", ions$sorted_zonation, ions$maldi_zonation),
    one("female", ions$sorted_female_log2_PC_PP, ions$maldi_log2_PC_PP_female),
    one("male", ions$sorted_male_log2_PC_PP, ions$maldi_log2_PC_PP_male))
}

sorted_maldi_zonation_panel <- function(path) {
  ions <- sorted_maldi_zonation(path)
  rho <- sorted_maldi_zonation_rho(ions)
  drawn <- stats::setNames(rho$spearman_rho, c("mean", "female", "male"))
  # The three correlations and the match count are the panel's whole claim, so a change in the
  # matching, the flagging or the source table fails here instead of printing a new number quietly.
  stopifnot(
    "Figure 5F no longer has the 126 sorted-to-MALDI matches of Figure S16F" =
      nrow(ions) == SORTED_MALDI_ZONATION_N,
    "A Figure 5F Spearman correlation moved by more than 0.005" =
      all(abs(drawn - SORTED_MALDI_ZONATION_RHO) < .005),
    "A Figure 5F point lies outside the axis range it was laid out for" =
      all(ions$sorted_zonation >= SORTED_MALDI_ZONATION_LIMITS$sorted[1L] - 1e-6 &
        ions$sorted_zonation <= SORTED_MALDI_ZONATION_LIMITS$sorted[2L] + 1e-6 &
        ions$maldi_zonation >= SORTED_MALDI_ZONATION_LIMITS$maldi[1L] - 1e-6 &
        ions$maldi_zonation <= SORTED_MALDI_ZONATION_LIMITS$maldi[2L] + 1e-6))
  mean_row <- rho[rho$contrast == "mean of sexes", ]
  # THE TREND LINE AND ITS COEFFICIENT, 28 December 2026. James: "add a trend line annotated with the
  # correlation coefficient; drop the test from the top left hand corner". A trend line is least
  # squares, so the coefficient set on it is PEARSON r, recomputed here from the same 126 matched
  # ions, exactly as Figure 3B annotates its own fit (sphingolipid_chain_length_panels.R). The
  # Spearman rho the panel used to print stays in the LEGEND, where it is named as a rank
  # correlation; a line labelled with a rank correlation would invite the reader to take the line as
  # that correlation, which it is not. The three-line block that carried rho, the p value, the sign
  # agreement and the two per-sex rho is gone from the page; every number in it is in the legend.
  pearson <- stats::cor.test(ions$sorted_zonation, ions$maldi_zonation, method = "pearson")
  note <- sprintf("Pearson r = %s", sub("-", "\u2212", sprintf("%.2f", pearson$estimate), fixed = TRUE))
  ions <- ions[order(ions$same_sign_zonation), ]   # the agreeing ions on top, as S16F stacks its own
  # The Figure 5 ions, named on their own points as Figure 5G names them. The leader leaves the end of
  # the name that hjust does not set, so the words never cross the line that points at the marker.
  named <- ions[!is.na(ions$maldi_figure4_lipid) & nzchar(ions$maldi_figure4_lipid), , drop = FALSE]
  named$label <- named$maldi_figure4_lipid
  spots <- SORTED_MALDI_ZONATION_SPOTS
  stopifnot(
    "The Figure 5 ions this panel can name are no longer the three with a sorted measurement" =
      setequal(named$label, spots$label) && nrow(named) == nrow(spots),
    "A Figure 5H/5I ion is no longer one of the four the MALDI panels image" =
      all(named$label %in% SORTED_MALDI_ZONATION_IONS),
    "CerP 40:1;O2 has appeared in the sorted-to-MALDI matches and now needs a spot of its own" =
      !"CerP 40:1;O2" %in% ions$maldi_figure4_lipid)
  named <- merge(named, spots, by = "label")
  named$segment_x <- named$text_x + ifelse(named$hjust == 1, .01, -.01)
  # A name must not be set on top of a marker. The box each name covers is measured in data units from
  # the real Arial metrics and the axis spans the panel was laid out for, and no point may fall in it.
  x_range <- range(ions$sorted_zonation) + c(-.05, .05) * diff(range(ions$sorted_zonation))
  y_range <- range(c(ions$maldi_zonation, spots$text_y))
  y_range <- y_range + c(-.05, FIG5F_HEADROOM) * diff(y_range)
  span <- c(diff(x_range), diff(y_range))
  per_pt <- span / c(140, 140)   # the plotting area of a 175 x 175 pt page, less axes and titles
  named$width <- vapply(named$label, msp_width_pt, numeric(1L), size = 7, face = "bold") * per_pt[1L]
  named$left <- named$text_x - named$hjust * named$width
  named$half <- .716 * 7 * per_pt[2L] / 2
  covered <- vapply(seq_len(nrow(named)), function(i) any(
    ions$sorted_zonation > named$left[i] - .004 & ions$sorted_zonation < named$left[i] + named$width[i] + .004 &
      abs(ions$maldi_zonation - named$text_y[i]) < named$half[i] + .004), logical(1L))
  stopifnot("A Figure 5F ion name is set on top of a marker" = !any(covered))
  # The fit, in the panel's own data units, so that the assertions below are made on the line that is
  # drawn rather than on one computed a second time. geom_smooth draws it over the data's own x span.
  fit <- stats::lm(maldi_zonation ~ sorted_zonation, data = ions)
  fit_ends <- stats::predict(fit, data.frame(sorted_zonation = range(ions$sorted_zonation)))
  stopifnot(
    # The line is the least-squares fit of the quantity the Pearson r measures, so its slope must
    # carry that r's sign: a line that fell while r rose would be a different line.
    "Figure 5F's trend line does not run with its Pearson r" =
      sign(stats::coef(fit)[["sorted_zonation"]]) == sign(unname(pearson$estimate)),
    "Figure 5F's Pearson r has moved away from the Spearman rho the legend quotes" =
      abs(unname(pearson$estimate) - SORTED_MALDI_ZONATION_PEARSON) < .005,
    # The fit is drawn inside the panel it is laid out for; the headroom below is what holds it.
    "Figure 5F's trend line runs outside the axis range the panel was laid out for" =
      all(fit_ends > y_range[1L] & fit_ends < y_range[2L]))
  plot <- ggplot2::ggplot(ions, ggplot2::aes(sorted_zonation, maldi_zonation)) +
    ggplot2::geom_point(ggplot2::aes(colour = same_sign_zonation), size = 1.05) +
    # THE TREND LINE, at Figure 3B's weight and colour and fitted on every point drawn. It is drawn
    # AFTER the points, so the reference line stands above the data as it does everywhere else in
    # this paper. The two dashed zero lines this panel used to carry are gone with it (James,
    # 28 December 2026: "remove the 0 dashed lines"); the zero of either axis is still ticked.
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey40",
      linewidth = .35) +
    ggplot2::geom_segment(data = named, ggplot2::aes(x = segment_x, y = text_y, xend = sorted_zonation,
      yend = maldi_zonation), colour = "black", linewidth = .25, inherit.aes = FALSE) +
    ggplot2::geom_text(data = named, ggplot2::aes(x = text_x, y = text_y, label = label, hjust = hjust),
      colour = "black", size = 7, size.unit = "pt", fontface = "bold", family = manuscript_panel_font,
      inherit.aes = FALSE) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey72"), guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(-.5, .75, .25), labels = msp_sparse_labels(c(-.5, 0, .5))) +
    # The head room went from .20 to .30 of the data range when the panel was squared, because the
    # topmost ion (0.226, 0.431) printed through the third line of the statistics block. That block
    # is gone, so the head room comes back to FIG5F_HEADROOM: what is left is the room the two upper
    # ion names need above the cloud, which the name assertions above measure.
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(.05, FIG5F_HEADROOM)),
      breaks = seq(-.25, .5, .25), labels = msp_sparse_labels(c(-.25, 0, .25, .5))) +
    # One line each, with the defining word in bold, as Figure 5G sets its two (James, 28 December 2026:
    # "format-wise as close as possible"). The quantity is the same; it is said in fewer words.
    ggplot2::labs(x = msp_axis_title("Sorted hepatocytes", "(log2 PC / PP)"),
      y = msp_axis_title("MALDI-MSI", "(log2 PC / PP)"), subtitle = note) +
    msp_theme() +
    # The coefficient is set over the panel, centred, at 7 pt, exactly as Figure 3B sets its own
    # Pearson r over its fit. A subtitle cannot be covered by a point, which is why the corner block
    # needed two assertions and this needs none.
    ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 7, hjust = .5,
      family = manuscript_panel_font, colour = "black", margin = ggplot2::margin(b = 1)))
  message(sprintf("Figure 5F: %d matched ions; zonation rho %.3f (p %.2g), female %.3f, male %.3f; %d agree in sign; Pearson r %.3f (p %.2g), slope %+.3f; named %s",
    nrow(ions), drawn[["mean"]], mean_row$spearman_p, drawn[["female"]], drawn[["male"]], mean_row$n_same_sign,
    unname(pearson$estimate), pearson$p.value, stats::coef(fit)[["sorted_zonation"]],
    paste(sort(named$label), collapse = ", ")))
  msp_panel(plot, list(sorted_maldi_zonation_ions = ions[, c("species", "class", "tier", "maldi_id", "maldi_mz",
    "sorted_female_log2_PC_PP", "sorted_male_log2_PC_PP", "sorted_zonation", "maldi_log2_PC_PP_female",
    "maldi_log2_PC_PP_male", "maldi_zonation", "same_sign_zonation", "maldi_figure4_lipid")],
    sorted_maldi_zonation_rho = rho), 61.8, 61.8)
}
