# Saved lipidome panels adapted from figure_1.R, figure_s1.R, figure_s2.R,
# figure_s11.R and figure_s24.R.
msp_lipid_pca <- function(io, paths, chromosome) {
  pca <- io$read(c(paths$fcg_matrix, paths$overview, paths$rna_meta), function(p) {
    matrix <- load_lipidomic_data(p[1L], verbose = FALSE)
    roster <- load_metadata(p[2L], verbose = FALSE)
    ids <- gsub("-", "_", utils::read.csv(p[3L])$sample_name)
    keep <- intersect(colnames(matrix), ids)
    stopifnot(all(keep %in% roster$sample), !anyDuplicated(roster$sample))
    fit <- msp_pca(matrix[, keep, drop = FALSE])
    fit$points <- dplyr::left_join(fit$points, roster, by = "sample")
    fit
  }, "matched lipid PCA")
  d <- pca$points
  d$group <- if (chromosome) d$allosome_type else d$gonadal_type
  colours <- if (chromosome) ALLOSOME_COLORS else GONADAL_COLORS
  stopifnot(all(d$group %in% names(colours)))
  axes <- sprintf("%s (%.0f%%)", pca$variance$PC, pca$variance$percent)
  p <- ggplot2::ggplot(d, ggplot2::aes(PC1, PC2, colour = group)) +
    ggplot2::geom_point(size = 1.55) + ggplot2::scale_colour_manual(values = colours, name = NULL) +
    ggplot2::labs(x = axes[1L], y = axes[2L]) + msp_theme() + ggplot2::theme(legend.position = "top")
  msp_panel(p, list(points = d, variance = pca$variance), 55, 52)
}

msp_lipid_gdx <- function(io, paths, supplementary) {
  d <- io$csv(file.path(paths$lipid, "fcg_gdx_correlation_source.csv"))
  s <- io$csv(file.path(paths$lipid, "fcg_gdx_correlation_statistics.csv"))
  msp_require(d, c("fcgl", "gdx_t", "color"), c("ID", "contrast"))
  msp_require(s, c("n_lipids", "r", "p_value"), "contrast")
  labels <- c("SM(18:1;O2/14:0)", "HexCer(18:1;O2/16:0)", "SM(41:0;O2)", "TG(16:0_15:2_22:6)",
    "PC(19:0_20:3)", "SM(18:1;O2/22:1)")
  titles <- c(testes_gonadosectomy = "Male GDX", ova_gonadosectomy = "Female GDX")
  d <- d[d$contrast %in% names(titles)[seq_len(if (supplementary) 2L else 1L)], ]
  s <- s[match(unique(d$contrast), s$contrast), ]
  d$group <- ifelse(d$color == "testes", "Testes", "Ovaries")
  stopifnot(all((d$fcgl > 0) == (d$group == "Testes")))
  d$labelled <- !supplementary & d$ID %in% labels
  d$plot_t <- if (supplementary) d$fcgl else pmax(-20, pmin(20, d$fcgl))
  predictions <- lapply(split(d, d$contrast), function(group) {
    contrast <- group$contrast[1L]
    ref <- s[s$contrast == contrast, ]
    test <- stats::cor.test(group$fcgl, group$gdx_t)
    stopifnot(ref$n_lipids == nrow(group), abs(unname(test$estimate) - ref$r) < 1e-12,
      abs(test$p.value / ref$p_value - 1) < 1e-6)
    bounds <- if (supplementary) range(d$fcgl) else c(-20, 20)
    x <- data.frame(fcgl = seq(bounds[1L], bounds[2L], length.out = 200L))
    fit <- stats::lm(gdx_t ~ fcgl, data = group)
    data.frame(contrast = contrast, x, stats::predict(fit, x, interval = "confidence"))
  })
  line <- do.call(rbind, predictions)
  d$contrast <- factor(d$contrast, levels = names(titles))
  line$contrast <- factor(line$contrast, levels = names(titles))
  s$contrast <- factor(s$contrast, levels = names(titles))
  s$label <- if (supplementary) sprintf("r = %.3f\np = %s", s$r, msp_format_p(s$p_value)) else sprintf("r = %.3f", s$r)
  p <- ggplot2::ggplot(d, ggplot2::aes(plot_t, gdx_t)) +
    ggplot2::geom_ribbon(data = line, ggplot2::aes(x = fcgl, ymin = lwr, ymax = upr), inherit.aes = FALSE,
      fill = "grey70", alpha = .58) +
    ggplot2::geom_point(ggplot2::aes(colour = group), size = .69, stroke = 0) +
    ggplot2::geom_line(data = line, ggplot2::aes(fcgl, fit), inherit.aes = FALSE, linewidth = .26) +
    ggplot2::geom_text(data = s, ggplot2::aes(label = label), x = Inf, y = Inf, inherit.aes = FALSE,
      hjust = 1.10, vjust = 1.2, family = manuscript_panel_font, size = 7, size.unit = "pt") +
    ggplot2::scale_colour_manual(values = GONADAL_COLORS, guide = "none") +
    ggplot2::labs(x = "FCG gonadal sex bias (t)", y = "Gonadectomy vs intact (t)") + msp_theme()
  if (supplementary) {
    p <- p + ggplot2::facet_wrap(~contrast, labeller = ggplot2::as_labeller(titles)) +
      ggplot2::theme(strip.background = ggplot2::element_blank())
  } else {
    placement <- data.frame(ID = labels, label_x = c(-9, -9, -9, 7, 7, 7),
      label_y = c(6.4, 5.65, 4.9, -5.1, -5.85, -6.6))
    labels <- dplyr::inner_join(subset(d, labelled), placement, by = "ID")
    labels$hjust <- ifelse(labels$group == "Ovaries", 0, 1)
    labels$leader_x <- labels$label_x + ifelse(labels$group == "Ovaries", -.5, .5)
    p <- p + ggplot2::geom_segment(data = labels, ggplot2::aes(plot_t, gdx_t, xend = leader_x, yend = label_y,
      colour = group), linewidth = .22) + ggplot2::geom_text(data = labels,
      ggplot2::aes(label_x, label_y, label = ID, colour = group, hjust = hjust), family = manuscript_panel_font,
      size = 6.2, size.unit = "pt")
  }
  tables <- list(points = d, correlation = s, display_trend = line)
  if (!supplementary) tables$labels <- labels
  msp_panel(p, tables, if (supplementary) 98 else 65, 66)
}

msp_lipid_class_strip <- function(io, paths) {
  tt <- msp_lipid_effects(io, paths, "Testes vs Ovaries")
  classes <- io$csv(file.path(paths$lipid, "enrichment/lipid_class_enrichment_gonadal.csv"))
  classes <- classes[order(classes$enrichment_score), ]
  tt$lipid_class <- sub("[(].*", "", tt$ID)
  d <- tt[tt$lipid_class %in% classes$lipid_class, ]
  d$lipid_class <- factor(d$lipid_class, levels = rev(classes$lipid_class))
  d$group <- ifelse(d$t > 0, "Testes", "Ovaries")
  class_names <- c(Cer = "Ceramides", SM = "Sphingomyelins", HexCer = "Hexosylceramides", ST = "Sterols",
    BMP = "Bis(monoacylglycero)\nphosphates", LPG = "Lysophosphatidylglycerols", FA = "Fatty acids",
    CL = "Cardiolipins", PS = "Phosphatidylserines", LPC = "Lysophosphatidylcholines", CE = "Cholesteryl esters",
    PC = "Phosphatidylcholines", PG = "Phosphatidylglycerols", LPI = "Lysophosphatidylinositols",
    PA = "Phosphatidic acids", DG = "Diglycerides", LPE = "Lysophosphatidylethanolamines",
    PE = "Phosphatidylethanolamines", PI = "Phosphatidylinositols", TG = "Triglycerides")
  ticks <- function(x) ifelse(x %in% names(class_names), paste0(class_names[x], "\n(", x, ")"), x)
  p <- ggplot2::ggplot(d, ggplot2::aes(t, lipid_class, colour = group)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = .25) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0, height = .25, seed = 1), size = .85) +
    ggplot2::scale_colour_manual(values = GONADAL_COLORS, guide = "none") +
    ggplot2::scale_y_discrete(labels = ticks) + ggplot2::labs(x = "Gonadal sex bias (t)", y = NULL) +
    msp_theme(7.5) + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6.5, lineheight = .94))
  msp_panel(p, list(points = d, classes = classes), 68, 174)
}

msp_lipid_structure <- function(io, paths, class, tiles) {
  root <- file.path(paths$lipid, "structural_model")
  all_species <- io$csv(file.path(root, "lipids_with_structure.csv"))
  all_species <- subset(all_species, lipid_class %in% c("SM", "BMP", "PG", "TG"))
  d <- subset(all_species, lipid_class == class)
  msp_require(d, c("logfc", "chain_length", "db_position"), "lipid_name")
  if (tiles) {
    tt <- msp_lipid_effects(io, paths, "Testes vs Ovaries")
    index <- match(d$lipid_name, tt$ID)
    stopifnot(!anyNA(index), all(abs(d$logfc - tt$logFC[index]) < 1e-10),
      nrow(d) == sum(sub("[(].*", "", tt$ID) == class))
    d$display_logfc <- pmax(-1, pmin(1, d$logfc))
    p <- ggplot2::ggplot(d, ggplot2::aes(chain_length, db_position, fill = display_logfc)) +
      ggplot2::geom_tile(width = 1, height = .65) +
      ggplot2::scale_fill_gradient2(low = GONADAL_COLORS[["Ovaries"]], high = GONADAL_COLORS[["Testes"]],
        mid = "white", limits = c(-1, 1), name = "log2FC", guide = if (class == "SM")
          ggplot2::guide_colourbar(display = "rectangles", position = "inside", barheight = grid::unit(13, "mm"),
            barwidth = grid::unit(2.4, "mm"), theme = ggplot2::theme(legend.title = ggplot2::element_text(size = 6.5),
              legend.text = ggplot2::element_text(size = 6))) else "none") +
      ggplot2::coord_cartesian(xlim = range(all_species$chain_length, na.rm = TRUE) + c(-1, 1),
        ylim = range(all_species$db_position, na.rm = TRUE) + c(-.6, .6), expand = FALSE) +
      ggplot2::labs(title = class, x = "Total carbons", y = "Double bonds") + msp_theme(7.5) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = .5), legend.position.inside = c(.82, .66))
    return(msp_panel(p, d, 53, 44))
  }
  co <- subset(io$csv(file.path(root, "lipid_only_class_coefficients.csv")), lipid_class == class)
  summary <- subset(io$csv(file.path(root, "lipid_only_class_summaries.csv")), lipid_class == class)
  stopifnot(nrow(summary) == 1L, summary$n_lipids == nrow(d))
  draw <- function(x, title, left) {
    p_value <- co$p_value[match(x, co$term)]
    stopifnot(length(p_value) == 1L, is.finite(p_value))
    colour <- if (p_value < .05) "#00852A" else "grey50"
    ggplot2::ggplot(d, ggplot2::aes(.data[[x]], logfc)) +
      ggplot2::geom_hline(yintercept = 0, linewidth = .22, linetype = "dashed", colour = "grey50") +
      ggplot2::geom_point(colour = "#2E86AB", shape = 15, alpha = .68, size = 1.1) +
      ggplot2::geom_smooth(method = "lm", formula = y ~ x, colour = colour, linewidth = .45, fill = "grey75") +
      ggplot2::coord_cartesian(xlim = range(all_species[[x]], na.rm = TRUE), ylim = range(all_species$logfc, na.rm = TRUE)) +
      ggplot2::labs(title = if (left) sprintf("%s · n = %d · R² = %.3f", class, nrow(d), summary$r_squared) else NULL,
        subtitle = sprintf("%s p = %s", title, msp_format_p(p_value)),
        x = title, y = if (left) "Gonadal sex log2FC" else NULL) + msp_theme(7.5) +
      ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 7, colour = colour))
  }
  p <- patchwork::wrap_plots(draw("chain_length", "Carbons", TRUE), draw("db_position", "Double bonds", FALSE), nrow = 1)
  msp_panel(p, list(points = d, coefficients = co, model_summary = summary), 91, 43)
}

msp_lipid_chains <- function(io, paths, length_only) {
  d <- msp_lipid_effects(io, paths, "Testes vs Ovaries")
  d$lipid_class <- sub("[(].*", "", d$ID)
  sphingolipids <- c("Cer", "HexCer", "Hex2Cer", "Hex3Cer", "SM", "GM3", "SHexCer", "PE-Cer")
  inner <- ifelse(grepl("[(]", d$ID), sub("^[^(]*\\((.*)\\)$", "\\1", d$ID), "")
  chains <- lapply(strsplit(inner, "[_/]"), function(x) x[x != "0:0"])
  sphingolipid <- d$lipid_class %in% sphingolipids
  has_chains <- lengths(chains) >= 2 & !(d$lipid_class == "CL" & lengths(chains) < 4)
  has_acyl <- lengths(chains) == 2 & grepl("/", inner, fixed = TRUE)
  resolved <- which(ifelse(sphingolipid, has_acyl, has_chains))
  long <- do.call(rbind, lapply(resolved, function(i) {
    slot <- if (sphingolipid[i]) c("Sphingoid base", "N-acyl") else "Glycerolipid"
    data.frame(ID = d$ID[i], lipid_class = d$lipid_class[i], t = d$t[i], q = d$adj.P.Val[i], set = slot,
      chain = sub("^[OP]-", "", sub("[;(].*$", "", chains[[i]])))
  }))
  stopifnot(all(grepl("^[0-9]+:[0-9]+$", long$chain)))
  long <- unique(long)
  if (length_only) {
    points <- subset(long, set == "N-acyl")
    points$length <- as.integer(sub(":.*", "", points$chain))
    points$group <- ifelse(points$q < .05, ifelse(points$t > 0, "Testes", "Ovaries"), "Other")
    s <- do.call(rbind, lapply(split(points, points$length), function(x) data.frame(length = x$length[1L],
      n = nrow(x), median_t = stats::median(x$t), pct_female = 100 * mean(x$t < 0))))
    y <- max(points$t) + 4
    p <- ggplot2::ggplot(points, ggplot2::aes(length, t)) +
      ggplot2::annotate("rect", xmin = 15.5, xmax = 16.5, ymin = -Inf, ymax = Inf, fill = "#FCE6E6") +
      ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = "grey45") +
      ggplot2::geom_point(ggplot2::aes(colour = group), position = ggplot2::position_jitter(width = .30, height = 0, seed = 1), size = 1) +
      ggplot2::geom_segment(data = s, ggplot2::aes(x = length - .38, xend = length + .38, y = median_t, yend = median_t), linewidth = .5) +
      ggplot2::geom_text(data = s, ggplot2::aes(x = length, y = y, label = n), size = 6.5, size.unit = "pt", family = manuscript_panel_font) +
      ggplot2::geom_text(data = s, ggplot2::aes(x = length, y = y - 3.3, label = sprintf("%.0f%%", pct_female)),
        colour = GONADAL_COLORS[["Ovaries"]], size = 6.5, size.unit = "pt", family = manuscript_panel_font) +
      ggplot2::scale_colour_manual(values = c(GONADAL_COLORS, Other = "grey64"), labels = gonad_labels, name = NULL) +
      ggplot2::labs(x = "Sphingolipid N-acyl chain length (carbons)", y = "Gonadal sex bias (t)") +
      msp_theme() + ggplot2::theme(legend.position = "top")
    return(msp_panel(p, list(points = points, chain_length = s), 148, 63))
  }
  sets <- split(long, long$set)
  sets[["Any position"]] <- long
  stats <- lapply(names(sets), function(set) {
    x <- sets[[set]]
    ref <- unique(x[c("ID", "lipid_class", "t")])
    s <- do.call(rbind, lapply(split(x$ID, x$chain), function(ids) {
      members <- ref$ID %in% ids
      t <- ref$t[members]
      data.frame(set = set,
        n_species = length(t), n_classes = length(unique(ref$lipid_class[members])), n_reference = nrow(ref),
        median_t = stats::median(t), pct_female = 100 * mean(t < 0),
        p_ranksum = if (length(t) >= 2 && sum(!members) >= 2) stats::wilcox.test(t, ref$t[!members])$p.value else NA_real_,
        p_signedrank = if (length(t) >= 2) stats::wilcox.test(t)$p.value else NA_real_)
    }))
    s$chain <- row.names(s)
    s$q_ranksum <- stats::p.adjust(s$p_ranksum, "BH")
    s$q_signedrank <- stats::p.adjust(s$p_signedrank, "BH")
    s
  })
  s <- do.call(rbind, stats)
  show <- subset(s, n_species >= 5 & set %in% c("Glycerolipid", "N-acyl"))
  show$key <- paste(show$set, show$chain)
  chain_order <- order(show$set, as.integer(sub(":.*", "", show$chain)), as.integer(sub(".*:", "", show$chain)))
  show$key <- factor(show$key, levels = rev(show$key[chain_order]))
  show$group <- ifelse(show$q_signedrank < .05, ifelse(show$median_t > 0, "Testes", "Ovaries"), "Other")
  points <- subset(long, paste(set, chain) %in% show$key)
  points$key <- factor(paste(points$set, points$chain), levels = levels(show$key))
  margin_x <- max(points$t) + 9
  p <- ggplot2::ggplot(points, ggplot2::aes(t, key)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25, colour = "grey50") +
    ggplot2::geom_point(colour = "grey69", size = .62, position = ggplot2::position_jitter(width = 0, height = .2, seed = 1)) +
    ggplot2::geom_point(data = show, ggplot2::aes(median_t, key, fill = group), shape = 23, size = 1.6, stroke = .23) +
    ggplot2::geom_text(data = show, ggplot2::aes(x = margin_x, y = key, label = paste(n_species, n_classes, sep = " / ")),
      hjust = 1, family = manuscript_panel_font, size = 6.5, size.unit = "pt") +
    ggplot2::scale_fill_manual(values = c(GONADAL_COLORS, Other = "grey75"), labels = gonad_labels, name = NULL) +
    ggplot2::scale_y_discrete(labels = function(x) sub("^.* ", "", x)) +
    ggplot2::facet_grid(set ~ ., scales = "free_y", space = "free_y") +
    ggplot2::labs(x = "Gonadal sex bias (t)", y = "Acyl chain", subtitle = "Counts at right give species / classes") +
    msp_theme(7.5) + ggplot2::theme(legend.position = "top", strip.background = ggplot2::element_blank())
  msp_panel(p, list(points = points, all_chain_statistics = s, displayed_chain_statistics = show), 96, 139)
}

# Figure S1I: the classes Figure 1D cannot show. Figure 1D's rows are the Workflow 03 class
# enrichment, which tests a class only when it holds at least lipid_class_min_species species
# (5, scripts/core/lipid_classes.R; it is the decoupleR minsize, not a drawing rule, so lowering
# it would change every class score and the BH correction with them). Nine classes fall below it.
# The threshold is about how many species the export annotates, not how large their effects are:
# of these 21 species SHexCer(34:2;O2) has the 6th largest |t| in the whole 1,069-feature
# lipidome and two of the three Hex3Cer species are inside the top 15% (the third is just
# outside, rank 164 of 1,069), while others are flat. The panel shows all of them with their
# rank, so both halves of that are visible.
# (Before the 22 December deduplication, Workflow 49, this read ten classes, 22 species, 7th
# largest |t| in 1,254 features and all three Hex3Cer species inside the top 15%.)
# Uridine-5-diphosphoacetylglucosamine is a nucleotide sugar, not a lipid; it is in the export
# and so in this panel, under its usual abbreviation.
msp_sparse_lipid_classes <- function(io, paths) {
  tt <- msp_lipid_effects(io, paths, "Testes vs Ovaries")
  tested <- io$csv(file.path(paths$lipid, "enrichment/lipid_class_enrichment_gonadal.csv"))$lipid_class
  # Figure 1D takes the class from the name before the first bracket; the repository's shared rule
  # (harmonised_lipid_class) does the same but also folds the CoQ homologues into one class, which is
  # what keeps CoQ8 and CoQ9 together here. The two rules select exactly the same species, asserted
  # below, so this panel is still the complement of Figure 1D.
  tt$lipid_class <- harmonised_lipid_class(tt$ID)
  tt$abs_t_rank <- rank(-abs(tt$t), ties.method = "min")
  figure_1d <- sub("[(].*", "", tt$ID) %in% tested
  d <- tt[!tt$lipid_class %in% tested, c("ID", "lipid_class", "logFC", "t", "P.Value", "adj.P.Val", "abs_t_rank")]
  counts <- table(d$lipid_class)
  stopifnot(nrow(d) > 0L, max(counts) < lipid_class_min_species, setequal(d$ID, tt$ID[!figure_1d]))
  d$label <- ifelse(d$ID == "Uridine-5-diphosphoacetylglucosamine", "UDP-GlcNAc", d$ID)
  d$group <- ifelse(d$t > 0, "Testes", "Ovaries")
  d$significant <- d$adj.P.Val <= .05
  d$species_in_class <- as.integer(counts[d$lipid_class])
  # Classes by their strongest species, species by effect within the class, so the rows read
  # downwards from the largest male bias to the largest female bias.
  strongest <- tapply(abs(d$t), d$lipid_class, max)
  d <- d[order(-strongest[d$lipid_class], -d$t), ]
  d$label <- factor(d$label, levels = rev(d$label))
  # Two columns of eleven. One column of 22 rows needs about 86 mm of height, and Figure S1 has no
  # page left for that even after its own panels were cut down (20 December 2026); eleven rows fit a
  # 42 mm row beside them. The split is purely layout: the order is unchanged and reads down the
  # first column, then the second.
  limits <- range(c(0, d$t)) * 1.08   # zero always in view; no empty half when one side is longer
  d$column <- rep(1:2, each = ceiling(nrow(d) / 2))[seq_len(nrow(d))]
  column_plot <- function(part) {
    axis_title <- "Gonadal sex bias (t)"   # on both columns, so the two line up exactly
    pts <- ggplot2::ggplot(part, ggplot2::aes(t, droplevels(label))) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32", linewidth = .25) +
      ggplot2::geom_point(ggplot2::aes(colour = group, fill = group, shape = significant),
        size = 1.2, stroke = .4) +
      ggplot2::scale_colour_manual(values = GONADAL_COLORS, guide = "none") +
      ggplot2::scale_fill_manual(values = GONADAL_COLORS, guide = "none") +
      ggplot2::scale_shape_manual(values = c(`TRUE` = 21L, `FALSE` = 1L), guide = "none") +
      ggplot2::scale_x_continuous(breaks = c(-10, 0, 10, 20)) +
      ggplot2::coord_cartesian(xlim = limits) +
      ggplot2::labs(x = axis_title, y = NULL) + msp_theme(6.5) +
      ggplot2::theme(axis.text.y = ggplot2::element_text(size = 5.6),
        plot.margin = ggplot2::margin(1, .4, 1, 1, "mm"))
    rnk <- ggplot2::ggplot(part, ggplot2::aes(y = droplevels(label))) +
      ggplot2::geom_text(ggplot2::aes(x = 0, label = format(abs_t_rank, big.mark = ",", trim = TRUE)),
        family = manuscript_panel_font, size = 5.6 / ggplot2::.pt) +
      ggplot2::facet_grid(~"|t| rank") +
      ggplot2::scale_x_continuous(limits = c(-1, 1), breaks = 0, labels = "") +
      ggplot2::labs(x = " ", y = NULL) + msp_theme(6.5) +
      ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_blank(), strip.background = ggplot2::element_blank(),
        strip.text = ggplot2::element_text(size = 6),
        plot.margin = ggplot2::margin(1, 1, 1, 0, "mm"))
    patchwork::wrap_plots(pts, rnk, nrow = 1, widths = c(3.6, 1))
  }
  plot <- patchwork::wrap_plots(column_plot(d[d$column == 1L, ]),
    column_plot(d[d$column == 2L, ]), nrow = 1)
  msp_panel(plot, list(species = d), 140, 42)
}

msp_diet_reference <- function(io, paths) {
  effects <- cf453_manuscript_lipid_contrasts(io$csv(paths$diet))
  tt <- msp_lipid_effects(io, paths, "Testes vs Ovaries")
  stopifnot(!anyDuplicated(effects$lipid_label))
  d <- dplyr::inner_join(effects, data.frame(lipid_label = tt$ID, fcg_t = tt$t, fcg_q = tt$adj.P.Val), by = "lipid_label")
  d$pooled_WD <- (d$female_log2_WD_SD + d$male_log2_WD_SD) / 2
  d$remodelled <- d$female_BH_q <= .05 & d$male_BH_q <= .05 & sign(d$female_log2_WD_SD) == sign(d$male_log2_WD_SD)
  candidates <- which(d$remodelled)
  top <- head(candidates[order(-abs(d$pooled_WD[candidates]), d$lipid[candidates])], 50L)
  d$top <- seq_len(nrow(d)) %in% top
  d$group <- ifelse(d$fcg_t > 0, "Testes", "Ovaries")
  selected <- subset(d, top)
  summary <- do.call(rbind, lapply(list(Remodelled = subset(d, remodelled), `Top 50` = selected), function(x) {
    test <- stats::cor.test(x$pooled_WD, x$fcg_t)
    data.frame(n = nrow(x), r = unname(test$estimate), p = test$p.value)
  }))
  summary$group <- row.names(summary)
  d$display_group <- ifelse(d$top, d$group, ifelse(d$remodelled, "Remodelled", "Other"))
  d <- d[order(d$top), ]
  pts <- ggplot2::ggplot(d, ggplot2::aes(pooled_WD, fcg_t, colour = display_group)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25, colour = "grey55") +
    ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = "grey55") +
    ggplot2::geom_point(size = .9, stroke = 0) +
    ggplot2::scale_colour_manual(values = c(GONADAL_COLORS, Remodelled = "grey52", Other = "grey82"), labels = gonad_labels, name = NULL) +
    ggplot2::labs(title = sprintf("Top %d diet-responsive: %d male-biased", nrow(selected), sum(selected$fcg_t > 0)), x = "Pooled WD versus SD log2FC", y = "FCG gonadal sex bias (t)",
      subtitle = paste(sprintf("%s (n = %d) · r = %.2f · p = %.2f", summary$group, summary$n, summary$r, summary$p), collapse = "\n")) +
    msp_theme(7.5) + ggplot2::theme(legend.position = "bottom", legend.margin = ggplot2::margin(0, 0, 0, 0))
  # 78 x 70 mm, so that the whole of Figure S25 fits one page. The source table names every lipid.
  msp_panel(pts, list(matched = d, correlation = summary), 78, 70)
}

msp_lipids <- function(panel, io, paths) {
  classes <- stats::setNames(c("SM", "BMP", "PG", "TG", "SM", "BMP", "PG", "TG"),
    c("1E", "1F", "1G", "1H", "S1F", "S1G", "S1H", "S2A"))
  if (panel %in% names(classes)) return(msp_lipid_structure(io, paths, classes[[panel]], startsWith(panel, "1")))
  if (panel %in% c("1B", "S1A")) return(msp_lipid_pca(io, paths, panel == "S1A"))
  if (panel %in% c("1C", "S1C")) return(msp_lipid_gdx(io, paths, panel == "S1C"))
  if (panel == "1D") return(msp_lipid_class_strip(io, paths))
  if (panel == "S1I") return(msp_sparse_lipid_classes(io, paths))
  if (panel %in% c("S12A", "S12B")) return(msp_lipid_chains(io, paths, panel == "S12B"))
  if (panel == "S25B") return(msp_diet_reference(io, paths))
  result <- switch(panel,
    S1B = msp_volcano(msp_lipid_effects(io, paths, "XY vs XX"), "Lipid log2FC (XY versus XX)",
      ALLOSOME_COLORS, probability = "P.Value", curved = FALSE),
    S1D = msp_volcano(msp_lipid_effects(io, paths, "XXT vs XXO"), "Lipid log2FC (XXT versus XXO)",
      GONADAL_COLORS, labels = 8L),
    S1E = msp_volcano(io$csv(file.path(paths$lipid, "wild_type_validation/FigS1E_XYT_vs_XYT_WT_results.csv")),
      "Lipid log2FC (FCG XYT versus WT XYT)", stats::setNames(unname(GONADAL_COLORS), c("WT XYT", "FCG XYT")), labels = 8L))
  msp_panel(result$plot, result$data, if (panel == "S1B") 53 else 76, if (panel == "S1B") 48 else 64)
}
