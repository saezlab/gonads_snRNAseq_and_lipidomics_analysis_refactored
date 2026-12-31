# Human GSE210077 donor-by-zone models and mouse comparison (old 2I, old 2J, S6E–H, Table S14).
human_age_runs <- c(age_le50 = "≤50 y", age_gt50 = ">50 y", all_ages = "All ages")
human_handoff_fit_flags <- stats::setNames(paste0("fitted_", names(human_age_runs), "_min20"), names(human_age_runs))
# The gene-agreement cloud LEFT FIGURE 2 on 28 December 2026. It was old 2J; it is Figure S6F now, and
# the panel that was 2K is old 2J, so Figure 2 ends at J. The cloud's page is unchanged at 126 x 182 pt,
# because nothing about the panel itself changed with the move - only where it is printed.
#
# The pages of these two panels are the slots FCGL_Fig2.ai gave them rather than round numbers of
# millimetres. The artwork placed both links above 100% - the cloud at 104.171% and the correlation
# plot at 102.416% - so a 7 pt label printed at 7.29 and 7.17 pt and a 6.4 pt tick at 6.67 and
# 6.55 pt, and nothing in either panel was the size this file sets. Type must print at more than
# 7 pt with sufficient white space between panels, so the panels are redrawn rather than left to
# the artwork's scaling. Each page is therefore drawn at the slot and placed at 100%, which GREW
# the page (the cloud from 121 x 175 to 126 x 182 pt, old 2I from 114 x 175 to 117 x 179) while the
# printed panel stayed exactly where and how big it was: the type comes down to the size written
# here and the drawing area gains the difference, so both panels end with more air, not less.
# Measured from the artwork on 25 December 2026: 116.7539 x 179.2275 pt for old 2I and
# 126.0472 x 182.2996 pt for the cloud. The PDF device cuts a page down to whole points, so each
# is rounded to the nearest point.
HUMAN_SLOT_2I_PT <- c(width = 116.7539, height = 179.2275)
HUMAN_SLOT_CLOUD_PT <- c(width = 126.0472, height = 182.2996)
HUMAN_PAGE_2I_PT <- round(HUMAN_SLOT_2I_PT)
HUMAN_PAGE_CLOUD_PT <- round(HUMAN_SLOT_CLOUD_PT)
stopifnot("A page drawn here has drifted more than half a point from its slot in FCGL_Fig2.ai" =
  all(abs(c(HUMAN_PAGE_CLOUD_PT - HUMAN_SLOT_CLOUD_PT, HUMAN_PAGE_2I_PT - HUMAN_SLOT_2I_PT)) < .5))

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

human_agreement_plot <- function(summary, zonal = FALSE) {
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
  # human_direction_agreement keeps 48 x 62 mm and the zonal S6H 92 x 62 mm: Figure S6 is assembled by the supplementary
  # packer, which does not scale a panel. Figure S6F used to be this plot with a McNemar bracket on
  # top; it is human_agreement_cloud() below from 27 December 2026, and it stood in Figure 2 as old 2J
  # until 28 December 2026, when it moved to the supplement.
  msp_panel(plot, d, if (zonal) 92 else 48, 62)
}

# Horizontal places for a cloud of points that share one category, spread by how many points share
# their y bin, so the silhouette of the cloud is its distribution and a dense panel can still be
# read. The places come from a van der Corput sequence rather than runif(): they are as irregular
# to the eye but need no RNG, so the page is byte-identical on every run and no caller's random
# stream is disturbed.
human_cloud_offset <- function(y, width = .34, bins = 46L) {
  places <- function(n) {
    vapply(seq_len(n), function(i) {
      f <- 1; r <- 0
      while (i > 0L) { f <- f / 2; r <- r + f * (i %% 2L); i <- i %/% 2L }
      2 * r - 1
    }, numeric(1L))
  }
  if (length(y) < 2L || diff(range(y)) == 0) return(rep(0, length(y)))
  breaks <- seq(min(y), max(y), length.out = bins + 1L)
  bin <- pmin(findInterval(y, breaks, rightmost.closed = TRUE), bins)
  counts <- tabulate(bin, bins)
  share <- sqrt(counts / max(counts))
  offset <- numeric(length(y))
  for (b in which(counts > 0L)) {
    k <- which(bin == b)
    offset[k] <- places(length(k)) * width * share[b]
  }
  offset
}

# Figure S6F shows the individual genes as a cloud of points.
# The panel used to collapse the genes into one percentage per donor-age group; it now draws the
# genes themselves. One point is one mouse sex-biased gene (|t| > 5.4 in the mouse gonadal
# contrast), placed at its human sex t-value re-signed by the direction of its mouse bias, so a
# point above the dashed zero line is a gene that keeps its direction in human liver and the share
# of each cloud above that line IS the percentage printed over it. The points carry old Figure 2J's
# colours for the mouse direction and, as in old 2J, no legend: the figure legend names them.
human_agreement_cloud <- function(pairs, summary, age_test) {
  d <- pairs[pairs$run != "all_ages" & pairs$contrast == "sex_overall" & abs(pairs$mouse_t) > 5.4, ]
  d$age <- factor(human_age_runs[d$run], levels = unname(human_age_runs[1:2]))
  d <- d[order(d$age), ]
  d$matched_human_t <- d$human_t * sign(d$mouse_t)
  d$bias <- ifelse(d$mouse_t > 0, "Testes", "Ovaries")
  s <- summary[summary$run != "all_ages" & summary$contrast == "sex_overall", ]
  s$age <- factor(human_age_runs[s$run], levels = levels(d$age))
  s <- s[order(s$age), ]
  test <- age_test[age_test$contrast == "sex_overall", ]
  stopifnot(nrow(s) == 2L, nrow(test) == 1L)
  # The cloud has to be the percentage, not an illustration of it: the drawn points and the points
  # above zero must be the denominator and numerator of the agreement the panel prints.
  counted <- vapply(levels(d$age), function(a) {
    x <- d$matched_human_t[d$age == a]
    c(n = length(x), agree = sum(x > 0))
  }, numeric(2L))
  stopifnot("Figure S6F no longer draws the genes its percentage counts" =
    all(counted["n", ] == s$n_mouse_biased) && all(counted["agree", ] == s$n_same_direction),
    "A gene of Figure S6F sits exactly on the zero line, so the cloud and the count disagree" =
      all(d$matched_human_t != 0))
  d$x <- as.integer(d$age) + stats::ave(d$matched_human_t, d$age, FUN = human_cloud_offset)
  s$p_label <- msp_p_plotmath(s$p_binomial)
  s$percent <- sprintf("%.0f%%", 100 * s$agreement)
  s$x <- seq_len(nrow(s))
  # The same clearance the error-bar panel had: a p label is centred on its category and the page
  # gives each category half of the plotting region, so a longer wording fails here rather than
  # running into its neighbour. Measured 24 December 2026: "p = 1.3e-07" prints 35.5 pt at 7 pt.
  stopifnot("A p label of Figure S6F is too wide for its half-category" =
    max(msp_width_pt(sub("^italic\\(p\\) == \"(.*)\"$", "p = \\1", s$p_label), 7)) < 37.2)
  span <- diff(range(d$matched_human_t))
  top <- max(d$matched_human_t)
  # "p = 1.3e-07" prints wider than half the plotting region of a 126 pt page, so the two p labels
  # cannot share a baseline: each sits on its own, over its own cloud, as they did when the panel
  # drew error bars. The two percentages are narrow enough to share the baseline nearest the data.
  at <- c(percent = top + .07 * span, bracket = top + .45 * span)
  s$p_y <- top + c(.31, .19) * span
  plot <- ggplot2::ggplot(d, ggplot2::aes(x, matched_human_t, colour = bias)) +
    # One step up from .35 on 28 December 2026 (James: "make points a bit bigger"). .5 and not .45,
    # because this panel's PDF is byte-identical at .35, .4 and .45: below .5 the marker lands on the
    # same drawn circle, so a smaller step would have changed the number here and nothing on the page.
    # Every point of this cloud carries a mouse direction, so there is no grey layer here to put the
    # colours in front of.
    ggplot2::geom_point(size = .5, alpha = .5, stroke = 0) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", linewidth = .3, colour = "grey55") +
    ggplot2::geom_text(data = s, ggplot2::aes(x, at[["percent"]], label = percent), inherit.aes = FALSE,
      family = manuscript_panel_font, size = 7 / ggplot2::.pt) +
    ggplot2::geom_text(data = s, ggplot2::aes(x, p_y, label = p_label), inherit.aes = FALSE, parse = TRUE,
      family = manuscript_panel_font, size = 7 / ggplot2::.pt) +
    ggplot2::annotate("segment", x = c(1, 1, 2), xend = c(2, 1, 2), y = at[["bracket"]],
      yend = at[["bracket"]] - c(0, .035, .035) * span, linewidth = .3, colour = "black") +
    ggplot2::annotate("text", x = 1.5, y = at[["bracket"]], vjust = -.5, parse = TRUE,
      label = msp_p_plotmath(test$p_mcnemar_exact), family = manuscript_panel_font, size = 7 / ggplot2::.pt) +
    ggplot2::scale_colour_manual(values = get_color_palette("gonadal"), guide = "none") +
    # Fixed limits, not an expansion of the drawn range: labels and brackets are data on a
    # continuous x scale, and letting them set the range would pull the two clouds together.
    ggplot2::scale_x_continuous(breaks = s$x, labels = levels(d$age), limits = c(.5, 2.5),
      expand = ggplot2::expansion(add = 0)) +
    ggplot2::scale_y_continuous(breaks = c(-4, -2, 0, 2, 4), labels = msp_minus,
      expand = ggplot2::expansion(mult = c(.04, .10))) +
    ggplot2::labs(x = "Donor age", y = "Human sex bias (t-statistic)<br>in the mouse direction") +
    msp_theme() + msp_markdown_titles("y")
  msp_panel(plot, list(points = d, agreement = s, age_difference = test),
    msp_page_mm(HUMAN_PAGE_CLOUD_PT[["width"]]), msp_page_mm(HUMAN_PAGE_CLOUD_PT[["height"]]))
}

# The Fig. S6E inset: donor age on x, sex type as grey fill.
human_correlation_plot <- function(summary) {
  d <- summary[summary$run != "all_ages" & summary$contrast %in% c("fcg_gonadal", "fcg_chromosomal"), ]
  d$age <- factor(human_age_runs[d$run], levels = unname(human_age_runs[1:2]))
  d$comparison <- factor(d$contrast, c("fcg_gonadal", "fcg_chromosomal"), c("Gonadal", "Chromosomal"))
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

# Spearman rho of one human fit against the two whole-hepatocyte mouse contrasts, the quantity
# old Figure 2I draws. Same genes and same statistic as human_concordance_summary() computes for the
# fcg_gonadal and fcg_chromosomal rows, and the two are asserted equal where they meet.
human_whole_matrix_rho <- function(fit, orth, whole) {
  columns <- c(fcg_gonadal = "Testes vs Ovaries_tval_Hepatocytes", fcg_chromosomal = "XY vs XX_tval_Hepatocytes")
  msp_require(whole, unname(columns), "ID")
  human_t <- fit$t[match(orth$human, fit$gene)]
  vapply(columns, function(column) {
    mouse_t <- whole[[column]][match(orth$mouse, whole$ID)]
    keep <- stats::complete.cases(mouse_t, human_t)
    stopifnot(sum(keep) >= 50L)
    stats::cor(mouse_t[keep], human_t[keep], method = "spearman")
  }, numeric(1L))
}

# One correlation per human donor, for old Figure 2I. A single Spearman rho over genes has no
# replicates to draw, and the two quantities that would have given a point per donor without
# resampling do not carry the comparison: a donor's own rank correlation against the mouse
# contrast separates the sexes in the right order but at p = 0.41 (<=50 y) and p = 0.75 (>50 y),
# and the same correlation taken over every male-female donor pair ranks the chromosomal axis
# above the gonadal one in the younger group. The donor-level resampling below does carry it:
# the whole donor-by-zone fit is run again with each donor withheld in turn, so each point is one
# donor's influence on the published rho, and the published rho is the value with nobody withheld.
human_donor_jackknife <- function(bundle, roster, fits, orth, whole, summary) {
  runs <- intersect(names(fits), names(human_age_runs)[1:2])
  out <- lapply(runs, function(run) {
    full <- human_whole_matrix_rho(fits[[run]]$tables[["sex_overall"]], orth, whole)
    published <- summary[summary$run == run & summary$contrast %in% names(full), ]
    stopifnot("The old Figure 2I correlation no longer matches the concordance summary" =
      isTRUE(all.equal(unname(full[published$contrast]), published$spearman_rho, tolerance = 1e-10)))
    donors <- sort(unique(fits[[run]]$roster$donor_id))
    do.call(rbind, lapply(donors, function(donor) {
      keep <- bundle$meta$donor_id != donor
      withheld <- human_donor_fit(list(counts = bundle$counts[, keep, drop = FALSE],
        meta = bundle$meta[keep, , drop = FALSE]), roster, run)
      rho <- human_whole_matrix_rho(withheld$tables[["sex_overall"]], orth, whole)
      data.frame(run = run, donor_left_out = donor, donors_remaining = length(donors) - 1L,
        fcg_gonadal = rho[["fcg_gonadal"]], fcg_chromosomal = rho[["fcg_chromosomal"]])
    }))
  })
  do.call(rbind, out)
}

# old Figure 2I replaces a bar chart, so that the same point is made from individual data points
# rather than bars. Each point is one of the human donors, carrying the correlation the cohort gives when that donor
# is withheld, and the rule across the panel is the correlation of the whole group. The reading is
# the one the bars made - the gonadal axis above the chromosomal one, and both higher in the
# younger donors - with the donor-to-donor spread of each estimate shown rather than hidden, and
# without the six printed numbers, which the y axis now carries.
human_correlation_donor_plot <- function(jackknife, summary) {
  contrasts <- c(fcg_gonadal = "Gonadal", fcg_chromosomal = "Chromosomal")
  d <- data.frame(run = rep(jackknife$run, length(contrasts)),
    donor_left_out = rep(jackknife$donor_left_out, length(contrasts)),
    contrast = rep(names(contrasts), each = nrow(jackknife)),
    spearman_rho = unlist(jackknife[names(contrasts)], use.names = FALSE))
  cohort <- summary[summary$run != "all_ages" & summary$contrast %in% names(contrasts), ]
  for (frame in c("d", "cohort")) {
    x <- get(frame)
    x$age <- factor(human_age_runs[x$run], levels = unname(human_age_runs[1:2]))
    x$comparison <- factor(contrasts[x$contrast], levels = unname(contrasts))
    assign(frame, x)
  }
  stopifnot(nrow(cohort) == 4L, setequal(d$run, cohort$run))
  # The panel's claim, asserted against the drawn points rather than against the printed numbers:
  # the gonadal axis leads the chromosomal one, and the younger donors lead the older ones.
  middle <- stats::aggregate(spearman_rho ~ comparison + age, d, stats::median)
  value <- function(comparison, age) middle$spearman_rho[middle$comparison == comparison & middle$age == age]
  young <- levels(d$age)[1L]; older <- levels(d$age)[2L]
  stopifnot("old Figure 2I no longer shows the gonadal axis leading the chromosomal one" =
    value("Gonadal", young) > value("Chromosomal", young) && value("Gonadal", older) > value("Chromosomal", older),
    "old Figure 2I no longer shows the younger donors leading" = value("Gonadal", young) > value("Gonadal", older))
  dodge <- c(-.185, .185)
  place <- function(x) as.integer(x$comparison) + dodge[as.integer(x$age)]
  d$x <- place(d) + stats::ave(d$spearman_rho, d$comparison, d$age, FUN = function(y) human_cloud_offset(y, .095, 9L))
  cohort$x <- place(cohort)
  colours <- stats::setNames(c("black", "grey62"), levels(d$age))
  limits <- range(c(d$spearman_rho, 0))
  span <- diff(limits)
  key <- data.frame(age = factor(levels(d$age), levels(d$age)),
    y = limits[2L] + c(.27, .15) * span, x = 2 + .40)
  plot <- ggplot2::ggplot(d, ggplot2::aes(x, spearman_rho, colour = age)) +
    # .75 -> .95 earlier on 28 December 2026 ("make points a bit bigger"), then .95 -> 1.3 the same
    # evening: the second column of each pair was still hard to pick out, and the answer taken was
    # bigger points and a bigger, bolder age key rather than a re-colour, which would have had to
    # borrow a hue the paper reserves for the sexes.
    ggplot2::geom_point(size = 1.3, alpha = .85, stroke = 0) +
    ggplot2::geom_segment(data = cohort, ggplot2::aes(x = x - .145, xend = x + .145, y = spearman_rho,
      yend = spearman_rho), linewidth = .45) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", linewidth = .3, colour = "grey55") +
    # The key is the two donor-age words in their own colours, not a legend box. Set at 8.5 pt bold
    # since 28 December 2026, up from 7 pt plain: the key is what tells the two columns of each pair
    # apart, so it carries the panel and is the one thing here allowed to stand above the paper's
    # 7 pt in-panel size. Bigger, not re-coloured - red and blue mean the sexes everywhere else.
    ggplot2::geom_text(data = key, ggplot2::aes(x, y, label = age, colour = age), hjust = 1,
      family = manuscript_panel_font, fontface = "bold", size = 8.5 / ggplot2::.pt, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    # old 2I sits between old 2H and old 2J in the bottom row of Figure 2. Its width is set by the two sex-type
    # names under the points, not by the points, so the default discrete padding of .6 category
    # widths at each end is cut to .5, which still leaves .1 (about 4 pt) between the outer point
    # and the axis end.
    # Fixed limits, not an expansion of the drawn range: the key words are data on a continuous x
    # scale, and letting them set the range would pull the two categories together under their names.
    # The two tick labels name the sex type in full, each on two lines
    # ("Gonadal" / "sex", "Chromosomal" / "sex"), and the axis title "Mouse sex type" goes, because
    # it then only repeats the word already under every tick. The second line costs about 9 pt and
    # the dropped title gives back about the same, so the plotting area is unchanged and the page
    # stays at its 117 x 179 pt slot. The word "sex" is narrower than either first line, so the
    # width guard below still measures the widest line of each label.
    ggplot2::scale_x_continuous(breaks = seq_along(contrasts), labels = paste0(unname(contrasts), "\nsex"),
      limits = c(.5, 2.5), expand = ggplot2::expansion(add = 0)) +
    ggplot2::scale_y_continuous(labels = msp_minus, expand = ggplot2::expansion(mult = c(.08, .07))) +
    ggplot2::labs(x = NULL, y = "Spearman ρ with human sex t") + msp_theme()
  # Measured 24 December 2026 at 40.5 mm (114 pt): the two names are centred 37.9 pt apart and
  # print 22.7 pt ("Gonadal") and 37.3 pt ("Chromosomal") by msp_width_pt at the 6.4 pt tick size,
  # which leaves 2.9 pt between them on the page. They touch once the two widths sum to about
  # 64.9 pt, so a renamed category fails here rather than running into its neighbour. The slot
  # page of 117 pt spreads the two centres a further 1.5 pt apart, so the test is now a little
  # conservative, which is the right direction for a guard.
  stopifnot("The old Figure 2I sex-type names no longer fit side by side" =
    sum(vapply(unname(contrasts), msp_width_pt, numeric(1), 6.4)) < 63.5)
  msp_panel(plot, list(points = d, cohort = cohort), msp_page_mm(HUMAN_PAGE_2I_PT[["width"]]),
    msp_page_mm(HUMAN_PAGE_2I_PT[["height"]]))
}

human_scatter_plot <- function(pairs, summary, mode = c("old_2J", "S6E")) {
  mode <- match.arg(mode)
  by_age <- mode == "old_2J"
  d <- pairs[pairs$run != "all_ages" & pairs$contrast %in% c("fcg_gonadal", "fcg_chromosomal"), ]
  d <- if (by_age) d[d$contrast == "fcg_gonadal", ] else d[d$run == "age_le50", ]
  d$facet <- if (by_age) factor(human_age_runs[d$run], levels = unname(human_age_runs[1:2])) else
    factor(d$contrast, c("fcg_gonadal", "fcg_chromosomal"), c("Gonadal", "Chromosomal"))
  d$bias <- ifelse(abs(d$mouse_t) > 5.4, ifelse(d$mouse_t > 0, "Testes", "Ovaries"), "Other")
  d <- d[order(d$bias != "Other"), ]
  stats <- summary[summary$run %in% d$run & summary$contrast %in% d$contrast, ]
  stats$facet <- if (by_age) human_age_runs[stats$run] else c(fcg_gonadal = "Gonadal", fcg_chromosomal = "Chromosomal")[stats$contrast]
  stats$facet <- factor(stats$facet, levels = levels(d$facet))
  # Styled like old Figure 2D: no reference lines, a black fit with a grey confidence band,
  # bold-keyword axis titles, sparse ticks and plain facet strips.
  # The mouse-biased genes are the panel's subject and have to read in front of the unbiased cloud, so they
  # are their own layer drawn after it rather than rows at the end of one layer, which an innocent re-sort of
  # `d` could undo. Z-order alone is not enough at .60 alpha: a red point over grey still blends towards grey,
  # which is what made the colours look behind. In old 2J the coloured layer is therefore nearly opaque while the
  # grey cloud keeps its .60; S6E is left exactly as it was drawn.
  grey_points <- d[d$bias == "Other", ]
  biased_points <- d[d$bias != "Other", ]
  stopifnot("Splitting the two layers of the mouse-human scatter has lost or duplicated a gene" =
    nrow(grey_points) + nrow(biased_points) == nrow(d))
  point_size <- if (by_age) .78 else .62      # old 2J a step up on 28 December 2026 (James: "a bit bigger")
  plot <- ggplot2::ggplot(d, ggplot2::aes(mouse_t, human_t, colour = bias)) +
    ggplot2::geom_point(data = grey_points, size = point_size, alpha = .60, stroke = 0) +
    ggplot2::geom_point(data = biased_points, size = point_size,
      alpha = if (by_age) .95 else .60, stroke = 0) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = .38, fill = "grey65",
      mapping = ggplot2::aes(group = 1), colour = "black") +
    ggplot2::geom_text(data = stats, ggplot2::aes(x = -Inf, y = Inf, label = sprintf("ρ = %.2f", spearman_rho)),
      inherit.aes = FALSE, hjust = -.12, vjust = 1.26, size = 7 / ggplot2::.pt, family = manuscript_panel_font) +
    ggplot2::scale_colour_manual(values = c(get_color_palette("gonadal"), Other = "grey73"), guide = "none") +
    ggplot2::facet_wrap(~facet, nrow = 1) +
    ggplot2::scale_x_continuous(breaks = c(-20, 0, 20), labels = if (by_age) msp_minus else ggplot2::waiver()) +
    ggplot2::scale_y_continuous(breaks = if (by_age) c(-5, 0, 5) else c(-6, 0, 6),
      labels = if (by_age) msp_minus else ggplot2::waiver()) +
    ggplot2::coord_cartesian(xlim = c(-25, 25), ylim = if (by_age) c(-6, 6) else c(-7.5, 7.5)) +
    ggplot2::labs(x = if (by_age) msp_axis_title("Mouse", "gonadal sex bias (t-statistic)") else
        msp_axis_title("Mouse", "gonadal or chromosomal sex bias (t-statistic)"),
      y = msp_axis_title("Human", "sex bias (t-statistic)")) + msp_theme() +
      (if (by_age) msp_plain_strips(10, "bold") else msp_plain_strips())
  plot_data <- list(points = d, coefficients = stats)
  if (!by_age) {
    bar <- human_correlation_plot(summary)
    plot <- patchwork::wrap_plots(plot, bar$plot, widths = c(2.2, 1))
    plot_data$correlations_by_age <- bar$data$points
  }
  # S6E is 152 mm wide, not 155, since 28 December 2026. Figure S6 gained the gene-agreement cloud
  # (126 pt wide) when it left Figure 2, and a whole extra row would have taken the figure to
  # 1074.8 pt against the 946.45 pt that reaches the reader on one page. The cloud fits beside S6E
  # instead: the supplementary text block is 577.984 pt and the column gap 17.008 pt, so E may be
  # at most 434.98 pt (153.4 mm) wide for the two to share a row at 100%. Three millimetres off a
  # 439 pt scatter costs it nothing; scaling either panel instead would have put their 7 pt type
  # under the paper's floor. The figure ends at 887.04 pt, 7 pt more than before the cloud arrived.
  # old 2J is 110.8 mm (314 pt) wide since 29 December 2026: James asked for it to reach the right edge
  # of old 2C and 2C, so that the three rows of Figure 2 are equally wide. With old 2H starting at the left
  # edge of the rows above, 314 pt leaves equal white space between the three panels.
  msp_panel(plot, plot_data, if (by_age) 110.8 else 152, 62)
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
  need_model <- any(panels != "S6G")
  needed <- if (need_model) c(pseudobulk = "zone_pseudobulk/counts.csv",
    orthologs = "human_rahman_orthologs_resolved.csv") else character()
  if ("S6G" %in% panels) needed <- c(needed, cells = "human_rahman_cells.csv.gz")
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
    panel_sections = list(S6G = "04_pericentral_and_periportal_hepatocyte_bias",
      S6H = "04_pericentral_and_periportal_hepatocyte_bias"),
    description = c("Donor groups use deposited age bands. Workflows 02 and 05 supply separately labelled mouse contrasts.",
      "The human models use donor-by-zone counts and donor blocking. S6G uses assigned hepatocyte nuclei."))
  if ("S6G" %in% panels) {
    cells <- cohort_csv(paths[["cells"]])
    if (check_handoff) human_check_handoff_counts(roster, cells, from_nuclei = TRUE)
    out$panels[["S6G"]] <- human_zone_composition(cells, roster)
  }
  if (need_model) {
    input <- ctc_counts_and_metadata(paths[["pseudobulk"]])
    input$meta <- data.frame(group = input$metadata$profile_id, input$metadata[names(input$metadata) != "profile_id"])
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
    # Only old Figure 2I needs the withheld-donor correlations, and they cost one whole donor-by-zone
    # fit per donor, so they are computed when that panel is asked for and not otherwise.
    if ("old_2I" %in% panels) {
      jackknife <- human_donor_jackknife(input, roster, fits, orth, cohort_csv(whole), summary)
      out$tables$TableS14_donor_jackknife_correlations <- jackknife
      out$table_notes$TableS14_donor_jackknife_correlations <- c(
        "# Withheld-donor correlations (old Figure 2I)", "",
        "One row per donor and donor-age run. `donor_left_out` names the donor withheld; the whole",
        "donor-by-zone fit of that run is repeated on the remaining `donors_remaining` donors and",
        "`fcg_gonadal` and `fcg_chromosomal` are the Spearman correlations of the resulting human",
        "sex t-statistics with the whole-hepatocyte mouse gonadal and chromosomal contrasts, over",
        "the same matched orthologues as TableS14_concordance_summary.csv. The correlation with",
        "nobody withheld is the `spearman_rho` of that table.")
    }
    for (p in setdiff(panels, "S6G")) out$panels[[p]] <- switch(p,
      `old_2I` = human_correlation_donor_plot(jackknife, summary),
      `S6F` = human_agreement_cloud(pairs, summary, age_test),
      `old_2J` = human_scatter_plot(pairs, summary, "old_2J"), human_direction_agreement = human_agreement_plot(summary),
      S6E = human_scatter_plot(pairs, summary, "S6E"), S6H = human_agreement_plot(summary, zonal = TRUE))
  }
  out
}
