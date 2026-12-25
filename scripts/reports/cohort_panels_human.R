# Human GSE210077 donor-by-zone models and mouse comparison (2I–K, S8, Table S14).
human_age_runs <- c(age_le50 = "≤50 y", age_gt50 = ">50 y", all_ages = "All ages")
human_handoff_fit_flags <- stats::setNames(paste0("fitted_", names(human_age_runs), "_min20"), names(human_age_runs))
# The pages of the two main-figure panels, 2I and 2J, are the slots FCGL_Fig2.ai gives them rather
# than round numbers of millimetres. The artwork placed both links above 100% - 2I at 104.171% and
# 2J at 102.416% - so a 7 pt label printed at 7.29 and 7.17 pt and a 6.4 pt tick at 6.67 and 6.55 pt,
# and nothing in either panel was the size this file sets. James, 25 December 2026: "the key is to
# have >7pt font and sufficient white space between panels", and, asked whether to redraw at slot
# size or let the artwork scale, "redraw". Each page is therefore drawn at the slot and placed at
# 100%, which GROWS the page (2I from 121 x 175 to 126 x 182 pt, 2J from 114 x 175 to 117 x 179)
# while the printed panel stays exactly where and how big it was: the type comes down to the size
# written here and the drawing area gains the difference, so both panels end with more air, not less.
# Slots from results/figure_panels/main_figure_layout.csv (rows Fig2I and Fig2J), measured from the
# artwork on 25 December 2026: 126.0472 x 182.2996 pt and 116.7539 x 179.2275 pt. The PDF device cuts
# a page down to whole points, so each is rounded to the nearest point.
HUMAN_SLOT_2I_PT <- c(width = 126.0472, height = 182.2996)
HUMAN_SLOT_2J_PT <- c(width = 116.7539, height = 179.2275)
HUMAN_PAGE_2I_PT <- round(HUMAN_SLOT_2I_PT)
HUMAN_PAGE_2J_PT <- round(HUMAN_SLOT_2J_PT)
stopifnot("A Figure 2 page has drifted more than half a point from its slot in FCGL_Fig2.ai" =
  all(abs(c(HUMAN_PAGE_2I_PT - HUMAN_SLOT_2I_PT, HUMAN_PAGE_2J_PT - HUMAN_SLOT_2J_PT)) < .5))

human_compare_contrasts <- c(zonation = "portal_vs_Central", sex_overall = "testes_vs_ova",
  zonation_in_f = "portalova_vs_centralova", zonation_in_m = "portaltestes_vs_centraltestes",
  sex_in_pc = "centraltestes_vs_centralova", sex_in_pp = "portaltestes_vs_portalova",
  interaction = "testes_effect_zonation")

human_join_roster <- function(data, roster) {
  msp_require(roster, c("eligible", "sex", "age", "age_lower", "age_upper"), "donor_id")
  stopifnot(is.logical(roster$eligible), !anyNA(roster$eligible))
  m <- match(data$donor_id, roster$donor_id)
  stopifnot(!anyNA(m), all(roster$eligible[m]),
    all(tolower(data$sex) == roster$sex[m]), all(data$age == roster$age[m]))
  data$sex <- roster$sex[m]
  data$age_lower <- roster$age_lower[m]
  data$age_upper <- roster$age_upper[m]
  data
}

human_add_handoff_roster <- function(roster, fitted) {
  count_fields <- c("n_nuclei_post_qc", "n_hep_pericentral", "n_hep_periportal")
  fields <- c(count_fields, unname(human_handoff_fit_flags), "excluded_reason")
  msp_require(fitted, c("title", "sex", "age", "disease", fields), c("gsm", "title"))
  msp_require(fitted, "gsm", "gsm")
  msp_require(roster, "eligible", "gsm")
  i <- match(fitted$gsm, roster$gsm)
  stopifnot(setequal(fitted$gsm, roster$gsm[roster$eligible]),
    identical(fitted$title, roster$donor_id[i]), identical(fitted$sex, roster$sex[i]),
    identical(fitted$age, roster$age[i]), identical(fitted$disease, roster$disease[i]),
    all(vapply(fitted[human_handoff_fit_flags], is.logical, logical(1L))),
    !anyNA(fitted[human_handoff_fit_flags]))
  excluded <- !fitted$fitted_all_ages_min20
  stopifnot(all(nzchar(fitted$excluded_reason[excluded], keepNA = TRUE) %in% TRUE),
    all(vapply(fitted[count_fields], function(x) all(is.na(x) | (x >= 0 & x == floor(x))), logical(1L))))
  extra <- fitted[match(roster$gsm, fitted$gsm), fields, drop = FALSE]
  names(extra) <- paste0("author_", names(extra))
  rownames(extra) <- NULL
  cbind(roster, extra)
}

human_check_handoff_counts <- function(roster, data, from_nuclei = FALSE) {
  md <- human_join_roster(data, roster)
  donors <- roster$donor_id[roster$eligible]
  expected <- function(field) {
    n <- roster[[field]][roster$eligible]
    replace(n, is.na(n), 0)
  }
  if (from_nuclei) {
    msp_require(md, c("is_hep", "zonation_type"), "cell_id")
    stopifnot(all(as.integer(table(factor(md$donor_id, levels = donors))) == expected("author_n_nuclei_post_qc")))
    md <- md[md$is_hep %in% TRUE, ]
  } else {
    stopifnot(!anyDuplicated(md[c("donor_id", "zonation_type")]))
  }
  zones <- c(Pericentral = "author_n_hep_pericentral", Periportal = "author_n_hep_periportal")
  for (zone in names(zones)) {
    selected <- md[md$zonation_type %in% zone, ]
    if (from_nuclei) {
      found <- as.integer(table(factor(selected$donor_id, levels = donors)))
    } else {
      found <- selected$n_cells[match(donors, selected$donor_id)]
      found[!donors %in% selected$donor_id] <- 0
    }
    stopifnot(all(found == expected(zones[[zone]])))
  }
}

human_donor_fit <- function(bundle, roster, run, min_cells = 20L) {
  md <- human_join_roster(bundle$meta, roster)
  counts <- bundle$counts
  msp_require(md, c("donor_id", "age", "sex", "zonation_type", "n_cells"), "group")
  stopifnot(!anyDuplicated(md[c("donor_id", "zonation_type")]), all(md$zonation_type %in% c("Pericentral", "Periportal")),
    all(is.finite(md$n_cells) & md$n_cells > 0), identical(colnames(counts), md$group),
    !anyDuplicated(rownames(counts)), all(is.finite(counts) & counts >= 0 & counts == floor(counts)))
  limits <- switch(run, age_le50 = c(0, 50), age_gt50 = c(51, 200), all_ages = c(0, 200))
  keep <- which(md$age_lower >= limits[1] & md$age_upper <= limits[2] & md$n_cells >= min_cells)
  md <- md[keep, , drop = FALSE]
  group <- factor(paste(ifelse(md$sex == "male", "M", "F"),
    ifelse(md$zonation_type == "Pericentral", "PC", "PP"), sep = "."), levels = c("F.PC", "F.PP", "M.PC", "M.PP"))
  if (any(table(group) < 3L)) stop("Fewer than three donor-zone profiles in a sex-by-zone group for ", run)
  design <- followup_cell_design(group)
  y <- edgeR::DGEList(counts[, keep, drop = FALSE])
  y <- edgeR::calcNormFactors(y[edgeR::filterByExpr(y, group = group), , keep.lib.sizes = FALSE], method = "TMM")
  v <- limma::voom(y, design, adaptive.span = FALSE)
  dc <- limma::duplicateCorrelation(v, design, block = md$donor_id)
  v <- limma::voom(y, design, block = md$donor_id, correlation = dc$consensus.correlation, adaptive.span = FALSE)
  dc <- limma::duplicateCorrelation(v, design, block = md$donor_id)
  linear <- limma::lmFit(v, design, block = md$donor_id, correlation = dc$consensus.correlation)
  cm <- limma::makeContrasts(sex_overall = (M.PC + M.PP - F.PC - F.PP) / 2,
    sex_in_pc = M.PC - F.PC, sex_in_pp = M.PP - F.PP,
    interaction = (M.PC - F.PC) - (M.PP - F.PP),
    zonation = (M.PP + F.PP - M.PC - F.PC) / 2, zonation_in_m = M.PP - M.PC,
    zonation_in_f = F.PP - F.PC, levels = design)
  fit <- limma::eBayes(limma::contrasts.fit(linear, cm))
  tables <- lapply(colnames(cm), function(term) followup_fit_table(fit, term))
  names(tables) <- colnames(cm)
  md$run <- run
  md$minimum_nuclei_per_zone <- min_cells
  message(run, ": ", nrow(y), " genes × ", ncol(y), " donor-zone profiles from ", length(unique(md$donor_id)), " donors.")
  list(tables = tables, roster = md, audit = data.frame(run = run, profiles = nrow(md),
    donors = length(unique(md$donor_id)), genes = nrow(y), within_donor_correlation = dc$consensus.correlation))
}

human_reciprocal_pairs <- function(orth) {
  msp_require(orth, c("human", "in_data", "reciprocal"), "mouse")
  excluded_x <- c("KDM5C", "ZFX", "ZRSR2", "PUDP", "HDHD1", "EDA", "OPHN1", "JPX", "FTX", "KDM6A",
    "EIF1AX", "DDX3X", "USP9X", "STS", "RPS4X", "SMC1A", "CA5B", "TXLNG", "ARSD", "ARSL", "ARSE",
    "PRKX", "NLGN4X", "TBL1X", "ZBED1", "CD99", "SHOX", "ASMTL", "GTPBP6", "P2RY8", "AKAP17A",
    "PLCXD1", "DHRSX", "ZFX-AS1", "XIST", "TSIX")
  excluded_y <- c("USP9Y", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "RPS4Y1", "RPS4Y2", "NLGN4Y",
    "PRKY", "TBL1Y", "ZFY", "TXLNGY", "PCDH11Y", "TMSB4Y", "AMELY", "SRY")
  sex_linked <- function(sym) grepl("Y$|^TTTY|^LINC00278$|^ZFY|^UTY$|^PRKY$|^TBL1Y$", sym) |
    sym %in% c(excluded_x, excluded_y)
  sel <- orth[!is.na(orth$human) & orth$in_data %in% TRUE & orth$reciprocal %in% TRUE, c("mouse", "human")]
  sel <- sel[!duplicated(sel$human) & !duplicated(sel$mouse) & !sex_linked(sel$human), ]
  msp_require(sel, "human", c("human", "mouse"))
  sel
}

human_pair_tables <- function(fits, orth, whole, zones) {
  gonad_col <- "Testes vs Ovaries_tval_Hepatocytes"
  chrom_col <- "XY vs XX_tval_Hepatocytes"
  msp_require(whole, c(gonad_col, chrom_col), "ID")
  msp_require(zones, unname(human_compare_contrasts), "gene")
  return_pairs <- function(fit, mice, mouse_t, contrast) {
    d <- data.frame(orth, mouse_t = mouse_t[match(orth$mouse, mice)],
      human_t = fit$t[match(orth$human, fit$gene)], human_q = fit$adj.P.Val[match(orth$human, fit$gene)])
    d <- d[stats::complete.cases(d), ]
    stopifnot(nrow(d) >= 50L)
    d$contrast <- contrast
    d
  }
  zones_sign <- ifelse(names(human_compare_contrasts) == "interaction", -1, 1)
  out <- lapply(fits, function(x) {
    z <- do.call(rbind, Map(function(term, col, direction) {
      return_pairs(x$tables[[term]], zones$gene, zones[[col]] * direction, term)
    }, names(human_compare_contrasts), unname(human_compare_contrasts), zones_sign))
    whole_gonad <- return_pairs(x$tables[["sex_overall"]], whole$ID, whole[[gonad_col]], "fcg_gonadal")
    whole_chrom <- return_pairs(x$tables[["sex_overall"]], whole$ID, whole[[chrom_col]], "fcg_chromosomal")
    a <- match(whole_gonad$human, whole_chrom$human)
    stopifnot(!anyNA(a), nrow(whole_gonad) == nrow(whole_chrom),
      all(whole_gonad$human_t == whole_chrom$human_t[a]))
    rbind(z, whole_gonad, whole_chrom)
  })
  dplyr::bind_rows(out, .id = "run")
}

human_concordance_summary <- function(pairs) {
  dplyr::group_modify(dplyr::group_by(pairs, run, contrast), function(d, key) {
    biased <- abs(d$mouse_t) > 5.4
    agree <- sum(sign(d$mouse_t[biased]) == sign(d$human_t[biased]))
    n <- sum(biased)
    exact <- if (n) stats::binom.test(agree, n, .5) else NULL
    data.frame(n_orthologs = nrow(d), n_mouse_biased = n, n_same_direction = agree,
      agreement = if (n) agree / n else NA_real_, conf_low = if (n) exact$conf.int[1L] else NA_real_,
      conf_high = if (n) exact$conf.int[2L] else NA_real_, p_binomial = if (n) exact$p.value else NA_real_,
      spearman_rho = stats::cor(d$mouse_t, d$human_t, method = "spearman"))
  })
}

# Do the two donor-age groups differ in direction agreement? The mouse-biased gene
# sets overlap almost completely, so the groups are not independent: exact McNemar
# test (two-sided binomial on the discordant genes) over genes mouse-biased in both.
human_age_difference <- function(pairs, contrasts = c("sex_overall", "sex_in_pc", "sex_in_pp")) {
  do.call(rbind, lapply(contrasts, function(k) {
    agree <- lapply(c("age_le50", "age_gt50"), function(r) {
      d <- pairs[pairs$run == r & pairs$contrast == k & abs(pairs$mouse_t) > 5.4, ]
      stats::setNames(sign(d$mouse_t) == sign(d$human_t), paste(d$mouse, d$human))
    })
    shared <- intersect(names(agree[[1]]), names(agree[[2]]))
    a <- agree[[1]][shared]; b <- agree[[2]][shared]
    discordant <- c(le50_only = sum(a & !b), gt50_only = sum(!a & b))
    data.frame(contrast = k, n_shared = length(shared), both_agree = sum(a & b), le50_only = discordant[[1]],
      gt50_only = discordant[[2]], neither = sum(!a & !b),
      p_mcnemar_exact = if (sum(discordant)) stats::binom.test(discordant[[1]], sum(discordant))$p.value else NA_real_)
  }))
}

human_agreement_plot <- function(summary, zonal = FALSE, age_test = NULL) {
  d <- summary[summary$run != "all_ages" & summary$contrast %in%
    (if (zonal) c("sex_in_pc", "sex_in_pp") else "sex_overall"), ]
  d$age <- factor(human_age_runs[d$run], levels = unname(human_age_runs[1:2]))
  d$zone <- factor(d$contrast, levels = c("sex_overall", "sex_in_pc", "sex_in_pp"),
    labels = c("Overall", "Pericentral", "Periportal"))
  d$p_label <- msp_p_plotmath(d$p_binomial)
  pd <- ggplot2::position_dodge(width = .48)
  colours <- stats::setNames(c("black", "grey62"), levels(d$age))
  plot <- ggplot2::ggplot(d, ggplot2::aes(x = if (zonal) zone else age, y = agreement, colour = age)) +
    ggplot2::geom_hline(yintercept = .5, linetype = "dashed", linewidth = .3, colour = "grey55") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = conf_low, ymax = conf_high), width = .12, position = pd) +
    ggplot2::geom_point(size = 1.7, position = pd) +
    ggplot2::geom_text(ggplot2::aes(y = conf_high, label = p_label), position = pd, vjust = -.62, parse = TRUE,
      family = manuscript_panel_font, size = 7 / ggplot2::.pt, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = colours, name = "Donor age", guide = if (zonal) "legend" else "none") +
    ggplot2::scale_y_continuous(labels = scales::label_percent(), expand = ggplot2::expansion(mult = c(.06, .2))) +
    ggplot2::labs(x = if (zonal) "Mouse contrast" else "Donor age", y = "Mouse-biased genes with\nmatching human direction") +
    msp_theme() + ggplot2::theme(legend.position = "top")
  if (!zonal && !is.null(age_test)) {
    test <- age_test[age_test$contrast == "sex_overall", ]
    stopifnot(nrow(test) == 1L)
    # 2I shares the bottom row of Figure 2 with the scripted 2H, which came out larger than the
    # schematic it replaced, so the row was crowded. 2I was set 5 mm narrower for it; from 25
    # December 2026 the page is FCGL_Fig2.ai's slot instead (HUMAN_PAGE_2I_PT below), which is
    # 126 x 182 pt, i.e. 5 pt wider and 7 pt taller than the 43 x 62 mm page it replaces.
    # The left-hand p label is centred on the first category and the panel clips it: at 121 pt
    # "p = 1.3e-07" printed 35.5 pt wide at 7 pt and started 1.7 pt inside the y axis (measured
    # 24 December 2026), so the half-category held 18.6 pt of it. The extra 5 pt of page all go to
    # the plotting region, which is 2.5 pt more each side of the two categories, so the clearance
    # is now 19.9 pt. The guard is left at the old 37.2 pt, which is the conservative direction:
    # a longer wording still fails here rather than being clipped in the figure.
    stopifnot("A p label of Figure 2I is too wide for its half-category" =
      max(msp_width_pt(sub("^italic\\(p\\) == \"(.*)\"$", "p = \\1", d$p_label), 7)) < 37.2)
    top <- max(d$conf_high) + .022
    plot <- plot + ggplot2::annotate("segment", x = c(1, 1, 2), xend = c(2, 1, 2), y = top, yend = c(top, top - .006, top - .006),
        linewidth = .3, colour = "black") +
      ggplot2::annotate("text", x = 1.5, y = top, vjust = -.5, label = msp_p_plotmath(test$p_mcnemar_exact),
        parse = TRUE, family = manuscript_panel_font, size = 7 / ggplot2::.pt)
    d <- list(points = d, age_difference = test)
  }
  # S9A, the same plot without the McNemar bracket, keeps 48 x 62 mm, and the zonal S9D 92 x 62 mm:
  # Figure S9 is assembled by the supplementary packer, which does not scale a panel. Only 2I takes
  # the main-figure slot.
  if (zonal || is.null(age_test)) return(msp_panel(plot, d, if (zonal) 92 else 48, 62))
  msp_panel(plot, d, msp_page_mm(HUMAN_PAGE_2I_PT[["width"]]), msp_page_mm(HUMAN_PAGE_2I_PT[["height"]]))
}

# by_sex_type = TRUE (Fig. 2J): sex type on x, donor age as fill (the 2I age colours).
# FALSE (the Fig. S9B inset): donor age on x, sex type as grey fill.
human_correlation_plot <- function(summary, by_sex_type = FALSE) {
  d <- summary[summary$run != "all_ages" & summary$contrast %in% c("fcg_gonadal", "fcg_chromosomal"), ]
  d$age <- factor(human_age_runs[d$run], levels = unname(human_age_runs[1:2]))
  d$comparison <- factor(d$contrast, c("fcg_gonadal", "fcg_chromosomal"), c("Gonadal", "Chromosomal"))
  if (by_sex_type) {
    plot <- ggplot2::ggplot(d, ggplot2::aes(comparison, spearman_rho, fill = age)) +
      # Every rho here is positive, so the y scale starts at zero and this zero line
      # lands exactly on axis.line.x.bottom. Drawn at .26 it printed the x axis at
      # 0.555 pt against the left spine's 0.199 - 2.8x, and visibly heavier at 300 dpi.
      # Tie it to the axis constant so the two strokes stay one weight
      # (James, 23 December 2026, after 1B, 1C and 1D).
      ggplot2::geom_hline(yintercept = 0, linewidth = msp_pt_to_linewidth(MSP_AXIS_PT)) +
      ggplot2::geom_col(width = .80, position = ggplot2::position_dodge(.80)) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", spearman_rho),
        vjust = ifelse(spearman_rho >= 0, -.45, 1.25)), position = ggplot2::position_dodge(.80),
        family = manuscript_panel_font, size = 7 / ggplot2::.pt) +
      # The axis starts at zero; a negative correlation would still get room below it.
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(if (any(d$spearman_rho < 0)) .20 else 0, .12))) +
      # 2J sits between 2I and 2K in the bottom row of Figure 2, which the scripted 2H crowded.
      # Its width is set by the two sex-type names under the bars, not by the bars, so the page can
      # only come in if the two categories are pulled together: the default discrete padding of .6
      # category widths at each end is cut to .5, which still leaves .1 (about 4 pt) between the
      # outer bar edge and the axis end. The page was 3 mm narrower for it; from 25 December 2026 it
      # is the artwork's slot, 117 x 179 pt, which is 3 pt wider again, so the names have more room
      # than when the expansion was cut, not less.
      ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = .5)) +
      ggplot2::scale_fill_manual(values = stats::setNames(c("black", "grey62"), levels(d$age)), name = "Donor age") +
      ggplot2::labs(x = "Mouse sex type", y = "Spearman ρ with human sex t") +
      msp_theme() + ggplot2::theme(legend.position = "top", legend.title.position = "top",
        legend.title = ggplot2::element_text(hjust = .5))
    # Measured 24 December 2026 at 40.5 mm (114 pt): the two names are centred 37.9 pt apart and
    # print 22.7 pt ("Gonadal") and 37.3 pt ("Chromosomal") by msp_width_pt at the 6.4 pt tick size,
    # which leaves 2.9 pt between them on the page. They touch once the two widths sum to about
    # 64.9 pt, so a renamed category fails here rather than running into its neighbour. The slot
    # page of 117 pt spreads the two centres a further 1.5 pt apart, so the test is now a little
    # conservative, which is the right direction for a guard.
    stopifnot("The Figure 2J sex-type names no longer fit side by side" =
      sum(vapply(levels(d$comparison), msp_width_pt, numeric(1), 6.4)) < 63.5)
    return(msp_panel(plot, d, msp_page_mm(HUMAN_PAGE_2J_PT[["width"]]),
      msp_page_mm(HUMAN_PAGE_2J_PT[["height"]])))
  }
  plot <- ggplot2::ggplot(d, ggplot2::aes(age, spearman_rho, fill = comparison)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .26) +
    ggplot2::geom_col(width = .63, position = ggplot2::position_dodge(.63)) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", spearman_rho),
      vjust = ifelse(spearman_rho >= 0, -.45, 1.25)), position = ggplot2::position_dodge(.63),
      family = manuscript_panel_font, size = 7 / ggplot2::.pt) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = .20)) +
    ggplot2::scale_fill_manual(values = c(Gonadal = "grey25", Chromosomal = "grey70"), name = NULL) +
    ggplot2::labs(x = "Donor age", y = "Spearman ρ with human sex t") +
    msp_theme() + ggplot2::theme(legend.position = "top")
  msp_panel(plot, d, 58, 62)
}

human_scatter_plot <- function(pairs, summary, mode = c("2K", "S9B")) {
  mode <- match.arg(mode)
  by_age <- mode == "2K"
  d <- pairs[pairs$run != "all_ages" & pairs$contrast %in% c("fcg_gonadal", "fcg_chromosomal"), ]
  d <- if (by_age) d[d$contrast == "fcg_gonadal", ] else d[d$run == "age_le50", ]
  d$facet <- if (by_age) factor(human_age_runs[d$run], levels = unname(human_age_runs[1:2])) else
    factor(d$contrast, c("fcg_gonadal", "fcg_chromosomal"), c("Gonadal", "Chromosomal"))
  d$bias <- ifelse(abs(d$mouse_t) > 5.4, ifelse(d$mouse_t > 0, "Testes", "Ovaries"), "Other")
  d <- d[order(d$bias != "Other"), ]
  stats <- summary[summary$run %in% d$run & summary$contrast %in% d$contrast, ]
  stats$facet <- if (by_age) human_age_runs[stats$run] else c(fcg_gonadal = "Gonadal", fcg_chromosomal = "Chromosomal")[stats$contrast]
  stats$facet <- factor(stats$facet, levels = levels(d$facet))
  # Styled like Figure 2D: no reference lines, 2D's point size, a black fit with a grey confidence band,
  # bold-keyword axis titles, sparse ticks and plain facet strips.
  plot <- ggplot2::ggplot(d, ggplot2::aes(mouse_t, human_t, colour = bias)) +
    ggplot2::geom_point(size = .62, alpha = .60, stroke = 0) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = .38, fill = "grey65",
      mapping = ggplot2::aes(group = 1), colour = "black") +
    ggplot2::geom_text(data = stats, ggplot2::aes(x = -Inf, y = Inf, label = sprintf("ρ = %.2f", spearman_rho)),
      inherit.aes = FALSE, hjust = -.12, vjust = 1.26, size = 7 / ggplot2::.pt, family = manuscript_panel_font) +
    ggplot2::scale_colour_manual(values = c(get_color_palette("gonadal"), Other = "grey73"), guide = "none") +
    ggplot2::facet_wrap(~facet, nrow = 1) +
    ggplot2::scale_x_continuous(breaks = c(-20, 0, 20)) +
    ggplot2::scale_y_continuous(breaks = if (by_age) c(-5, 0, 5) else c(-6, 0, 6)) +
    ggplot2::coord_cartesian(xlim = c(-25, 25), ylim = if (by_age) c(-6, 6) else c(-7.5, 7.5)) +
    ggplot2::labs(x = if (by_age) msp_axis_title("Mouse", "gonadal sex bias (t-value)") else
        msp_axis_title("Mouse", "gonadal or chromosomal sex bias (t-value)"),
      y = msp_axis_title("Human", "sex bias (t-value)")) + msp_theme() +
      (if (by_age) msp_plain_strips(10, "bold") else msp_plain_strips())
  plot_data <- list(points = d, coefficients = stats)
  if (!by_age) {
    bar <- human_correlation_plot(summary)
    plot <- patchwork::wrap_plots(plot, bar$plot, widths = c(2.2, 1))
    plot_data$correlations_by_age <- bar$data$points
  }
  msp_panel(plot, plot_data, if (by_age) 72 else 155, 62)
}

human_zone_composition <- function(cells, roster) {
  msp_require(cells, c("donor_id", "sex", "age", "is_hep", "zonation_type"))
  stopifnot(is.logical(cells$is_hep))
  d <- human_join_roster(cells[cells$is_hep %in% TRUE, ], roster)
  counts <- dplyr::summarise(dplyr::group_by(d, donor_id, sex, age_lower, age_upper),
    n_hep = dplyr::n(), n_pc = sum(zonation_type %in% "Pericentral"), n_pp = sum(zonation_type %in% "Periportal"),
    .groups = "drop")
  counts$cohort <- factor(ifelse(counts$age_upper <= 50, "≤50 y", ifelse(counts$age_lower >= 51, ">50 y", NA)),
    levels = unname(human_age_runs[1:2]))
  counts$pc_fraction <- ifelse(counts$n_pc + counts$n_pp > 0, counts$n_pc / (counts$n_pc + counts$n_pp), NA_real_)
  plot <- ggplot2::ggplot(counts[!is.na(counts$cohort) & is.finite(counts$pc_fraction), ],
    ggplot2::aes(cohort, pc_fraction, colour = sex)) +
    ggplot2::geom_hline(yintercept = .5, linetype = "dashed", colour = "grey55", linewidth = .27) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .12, height = 0, seed = 1), size = 1.1) +
    ggplot2::scale_colour_manual(values = c(female = "#e54141", male = "#4173d8"), name = NULL) +
    ggplot2::scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
    ggplot2::labs(x = "Donor age", y = "Pericentral hepatocytes (% of assigned)") + msp_theme() +
    ggplot2::theme(legend.position = "top")
  msp_panel(plot, counts, 76, 61)
}

human_cohort_panels <- function(input, panels, overrides = character()) {
  need_model <- any(panels != "S9C")
  needed <- if (need_model) c(pseudobulk = "human_rahman_zone_pseudobulk.rds",
    orthologs = "human_rahman_orthologs_resolved.csv") else character()
  if ("S9C" %in% panels) needed <- c(needed, cells = "human_rahman_cells.csv.gz")
  donor_export <- "human_rahman_fitted_donors.csv"
  if (file.exists(file.path(input, donor_export))) needed <- c(needed, donors = donor_export)
  paths <- cohort_paths(input, needed, overrides)
  geo <- "support/human_gse210077_donors.csv"
  whole <- analysis_current("02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS3_FCG_sciRNAseq_as_run.csv")
  zones <- analysis_current("04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS10_zonation_all_gene_t_statistics.csv")
  provenance <- analysis_provenance(c(paths, geo, if (need_model) c(whole, zones)))
  roster <- cohort_csv(geo)
  check_handoff <- "donors" %in% names(paths)
  if (check_handoff) roster <- human_add_handoff_roster(roster, cohort_csv(paths[["donors"]]))
  out <- list(panels = list(), tables = list(), provenance = provenance,
    title = "Human GSE210077 and FCG cross-species comparison",
    section = "02_gonadal_sex_and_hepatocyte_gene_expression",
    panel_sections = list(S9C = "04_pericentral_and_periportal_hepatocyte_bias",
      S9D = "04_pericentral_and_periportal_hepatocyte_bias"),
    description = c("Donor groups use deposited age bands. Workflows 02 and 05 supply separately labelled mouse contrasts.",
      "The human models use donor-by-zone counts and donor blocking. S9C uses assigned hepatocyte nuclei."))
  if ("S9C" %in% panels) {
    cells <- cohort_csv(paths[["cells"]])
    if (check_handoff) human_check_handoff_counts(roster, cells, from_nuclei = TRUE)
    out$panels[["S9C"]] <- human_zone_composition(cells, roster)
  }
  if (need_model) {
    input <- readRDS(paths[["pseudobulk"]])
    if (check_handoff) human_check_handoff_counts(roster, input$meta)
    orth <- human_reciprocal_pairs(cohort_csv(paths[["orthologs"]]))
    fits <- stats::setNames(lapply(names(human_age_runs), function(run) human_donor_fit(input, roster, run)), names(human_age_runs))
    for (run in names(fits)) {
      fitted <- roster$donor_id %in% fits[[run]]$roster$donor_id
      roster[[paste0("in_fitted_", run)]] <- fitted
      if (check_handoff) {
        author_flag <- roster[[paste0("author_", human_handoff_fit_flags[[run]])]]
        stopifnot(identical(fitted, author_flag %in% TRUE))
      }
    }
    pairs <- human_pair_tables(fits, orth, cohort_csv(whole), cohort_csv(zones))
    summary <- human_concordance_summary(pairs)
    age_test <- human_age_difference(pairs)
    grouped <- do.call(rbind, lapply(fits, `[[`, "roster"))
    roster$in_pseudobulk <- roster$donor_id %in% input$meta$donor_id
    roster$in_fitted_profiles <- roster$donor_id %in% grouped$donor_id
    out$tables <- list(TableS14_matched_gene_statistics = pairs, TableS14_concordance_summary = summary,
      TableS14_donor_zone_roster = grouped, TableS14_public_donor_ledger = roster,
      TableS14_fit_audit = do.call(rbind, lapply(fits, `[[`, "audit")), TableS14_age_comparison = age_test)
    for (p in setdiff(panels, "S9C")) out$panels[[p]] <- switch(p,
      `2I` = human_agreement_plot(summary, age_test = age_test), `2J` = human_correlation_plot(summary, by_sex_type = TRUE),
      `2K` = human_scatter_plot(pairs, summary, "2K"), S9A = human_agreement_plot(summary),
      S9B = human_scatter_plot(pairs, summary, "S9B"), S9D = human_agreement_plot(summary, zonal = TRUE))
  }
  out
}
