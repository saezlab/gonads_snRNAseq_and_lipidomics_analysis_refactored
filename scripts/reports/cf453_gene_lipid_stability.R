# Which sex- and zone-resolved gene-lipid associations are the same on both diets, and which differ?
#
# Uses the fixed sex-polarised zonation gene sets of Workflow 16 (35 genes in four sex-by-zone blocks), the 966 (1,129 before deduplication)
# lipids and the diet cohort (7 mice per sex and diet). Correlations are Pearson r across the seven mice of one sex on
# one diet. Draws Figure 7L (change per lipid class, saved Workflow 16 estimates), 7M (stable and diet-sensitive
# links), S19D (agreement between diets) and S19E (agreement with the FCG cohort).
#
# Agreement: correlation, over all gene-lipid pairs of a block, between r on SD and r on WD. Null: the lipid profiles of
# the WD mice are reassigned among the seven WD mice as whole profiles, which keeps the gene-gene and lipid-lipid structure.
# One reassignment is drawn per sex and used for both of that sex's zones, because they are the same mice.
# Change: mean squared difference of r between diets against all 3,432 reassignments of the diet label (group means removed).
# FCG comparison: the Figure 4 network and the Figure 6 genes, with sexes pooled or within one sex as in each figure.
#
# Usage: Rscript scripts/reports/cf453_gene_lipid_stability.R --output=FRESH_DIR | --validate-only
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/support_functions.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/core/wdsd_intake.R")
source("scripts/core/pseudobulk_csv.R")
source("scripts/core/cf453_diet_impact.R")
source("scripts/core/cf453_revised_figure6.R")
source("scripts/core/cf453_revised_figure6_plots.R")
source("scripts/core/lipid_classes.R")

gls_blocks <- data.frame(context = c("female_PC", "female_PP", "male_PC", "male_PP"),
  male = c(FALSE, FALSE, TRUE, TRUE), zone = c("Pericentral", "Periportal", "Pericentral", "Periportal"),
  label = c("Female pericentral", "Female periportal", "Male pericentral", "Male periportal"),
  fcg = c("cormat_ova_central", "cormat_Ovaries_portal", "cormat_testes_central", "cormat_testes_portal"))

gls_paths <- function() c(
  edges = analysis_current("cf453_rewiring/source_data/cf453_rewiring_edges.csv"),
  classes = analysis_current("cf453_rewiring/source_data/Fig6B_lipid_class_shift.csv"),
  network = analysis_current("cf453_rewiring/source_data/Fig6C_network_gain_loss.csv"),
  class_order = "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_gonadal.csv",
  lipids = analysis_current("cf453_direct_diet/tables/lipid_results.csv"),
  hepatocytes = analysis_path("wdsd_hepatocytes_transport"),
  figure3_network = "results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_TF_gene_lipid_network_full_SIF.csv",
  fcg_zonation = analysis_path("current_fcg_zonation_transport"),
  fcg_lipids = "data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv",
  stats::setNames(sprintf("results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/%s_full_SIF.csv",
    gls_blocks$fcg), paste0("figure5_", gls_blocks$context)))

gls_unit <- function(x) { x <- x - rowMeans(x); x / sqrt(rowSums(x^2)) }
gls_rank <- function(x) t(apply(x, 1L, rank))
gls_p <- function(null, observed) (1 + sum(null >= observed)) / (length(null) + 1)
gls_row <- function(null, observed, ...) data.frame(..., agreement = observed, null_mean = mean(null),
  null_low = stats::quantile(null, .025, names = FALSE), null_high = stats::quantile(null, .975, names = FALSE),
  p = gls_p(null, observed))

gls_load <- function(paths) {
  input <- suppressMessages(wp2_load_inputs())
  mice <- input$metadata
  male <- mice$sex == "male"; western <- mice$diet == "WD"
  stopifnot(nrow(mice) == 28L, all(table(male, western) == 7L))
  ledger <- input$lipid_ledger
  lipid <- input$lipid[rownames(input$lipid) %in% ledger$feature_id[ledger$keep_qc30], mice$mouse_id]
  described <- unique(utils::read.csv(paths[["lipids"]])[c("lipid", "lipid_label", "lipid_class")])
  described <- described[match(rownames(lipid), described$lipid), ]
  edges <- utils::read.csv(paths[["edges"]])
  # 966 = the Workflow 49 CF453 lipids at QC CV <= 30% (1,129 before the 22 Dec 2026 deduplication)
  stopifnot(nrow(lipid) == 966L, nrow(edges) == 35L * nrow(lipid), setequal(edges$lipid, rownames(lipid)))
  list(input = input, mice = mice, male = male, western = western, lipid = lipid, described = described, edges = edges)
}

# Expression and lipids of one block; mice can be left out.
gls_block <- function(data, b, expression = "data", drop = NULL, lipids = TRUE) {
  genes <- unique(data$edges$gene[data$edges$context == gls_blocks$context[b]])
  use <- setdiff(which(data$male == gls_blocks$male[b]), drop)
  id <- data$mice$mouse_id
  x <- if (expression == "data") as.matrix(data$input$rna_data[[gls_blocks$zone[b]]])[genes, id] else {
    counts <- as.matrix(data$input$rna_counts[[gls_blocks$zone[b]]])[, id]
    edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts)), log = TRUE, prior.count = 2)[genes, ]
  }
  x <- x[, use]; western <- data$western[use]
  x <- x[apply(x[, western], 1L, stats::sd) > 0 & apply(x[, !western], 1L, stats::sd) > 0, , drop = FALSE]
  list(x = x, y = data$lipid[lipids, use], western = western)
}

gls_agreement <- function(data, draws = 4999L, transform = identity, strong = c(.65, stats::qt(.975, 5) / sqrt(5 + stats::qt(.975, 5)^2), .8), seed = 1L, ...) {
  set.seed(seed)
  null <- rows <- counts <- list()
  # The pericentral and periportal blocks of one sex are the same seven mice carrying the same lipid
  # profiles, so one reassignment is drawn per sex and used in both of its blocks.
  # Drawing them separately would let a mouse take two different places at once, which makes the pooled
  # null too variable and the pooled p value too small. Enumerating all 5,040 x 5,040 pairings gives
  # 0.0951 for the 71 stable links and 0.0032 for the mean agreement; these draws reproduce both.
  shuffles <- list()
  for (b in seq_len(nrow(gls_blocks))) {
    v <- gls_block(data, b, ...)
    unit <- function(m, d) gls_unit(transform(m[, v$western == d]))
    sd <- tcrossprod(unit(v$x, FALSE), unit(v$y, FALSE))
    gene <- unit(v$x, TRUE); lipid <- unit(v$y, TRUE)
    statistic <- function(wd) c(stats::cor(c(sd), c(wd)), vapply(strong, function(t) sum(abs(sd) >= t & abs(wd) >= t & sd * wd > 0), 0))
    observed <- statistic(tcrossprod(gene, lipid))
    key <- paste0("sex", gls_blocks$male[b])
    if (is.null(shuffles[[key]])) shuffles[[key]] <- replicate(draws, sample(ncol(lipid)), simplify = FALSE)
    stopifnot("A sex's two zones must hold the same mice" = length(shuffles[[key]][[1L]]) == ncol(lipid))
    n <- vapply(shuffles[[key]], function(p) statistic(tcrossprod(gene, lipid[, p])), numeric(1L + length(strong)))
    null[[b]] <- n
    rows[[b]] <- gls_row(n[1L, ], observed[1L], block = gls_blocks$label[b], genes = nrow(v$x), pairs = length(sd))
    counts[[b]] <- observed[-1L]
  }
  blocks <- do.call(rbind, rows); blocks$q <- stats::p.adjust(blocks$p, "BH")
  overall <- gls_row(Reduce(`+`, lapply(null, function(n) n[1L, ])) / length(null), mean(blocks$agreement), block = "Mean of the four",
    genes = sum(blocks$genes), pairs = sum(blocks$pairs)); overall$q <- NA_real_
  link <- function(name, observed, n) data.frame(block = name, threshold = strong, links = observed, by_chance = rowMeans(n),
    p = vapply(seq_along(strong), function(i) gls_p(n[i, ], observed[i]), 0))
  links <- rbind(do.call(rbind, Map(function(name, o, n) link(name, o, n[-1L, , drop = FALSE]), gls_blocks$label, counts, null)),
    link("All", Reduce(`+`, counts), Reduce(`+`, lapply(null, function(n) n[-1L, , drop = FALSE]))))
  list(agreement = rbind(blocks, overall), links = links)
}

gls_sensitivity <- function(data) {
  no_tg <- data$described$lipid_class != "TG"
  runs <- c(list("log-normalised expression (main)" = list(), "Spearman correlation" = list(transform = gls_rank),
    "log2 counts per million" = list(expression = "cpm"), "without triglycerides" = list(lipids = no_tg)),
    stats::setNames(lapply(seq_len(28L), function(i) list(drop = i, draws = 999L)), paste("without", data$mice$mouse_id)))
  do.call(rbind, lapply(names(runs), function(name) cbind(analysis = name, do.call(gls_agreement, c(list(data), runs[[name]]))$agreement)))
}

gls_change <- function(data) {
  relabel <- utils::combn(14L, 7L)
  rows <- lapply(seq_len(nrow(gls_blocks)), function(b) {
    v <- gls_block(data, b)
    for (d in c(TRUE, FALSE)) {
      v$x[, v$western == d] <- v$x[, v$western == d] - rowMeans(v$x[, v$western == d])
      v$y[, v$western == d] <- v$y[, v$western == d] - rowMeans(v$y[, v$western == d])
    }
    statistic <- function(i) mean((tcrossprod(gls_unit(v$x[, i]), gls_unit(v$y[, i])) -
      tcrossprod(gls_unit(v$x[, -i]), gls_unit(v$y[, -i])))^2)
    null <- apply(relabel, 2L, statistic); observed <- statistic(which(v$western))
    data.frame(block = gls_blocks$label[b], mean_squared_change = observed, expected = mean(null), ratio = observed / mean(null),
      p = mean(null >= observed - 1e-12), relabellings = ncol(relabel))
  })
  out <- do.call(rbind, rows); out$q <- stats::p.adjust(out$p, "BH"); out
}

# The diet-sensitive links are the saved Workflow 16 examples. Stable links have an uncorrected p <= 0.05 (|r| >= 0.75)
# on both diets in the same direction. Per block, the gene with the most stable links is shown with up to gls_max_links of them,
# strongest first (smaller |r| of the two diets), and the diet-sensitive examples are cut at the same number by their
# saved display_rank. stable_link_counts gives the number expected by chance.
gls_max_links <- 5L
gls_links <- function(data, paths) {
  stable <- list()
  for (b in seq_len(nrow(gls_blocks))) {
    v <- gls_block(data, b)
    r <- function(d) c(tcrossprod(gls_unit(v$x[, v$western == d]), gls_unit(v$y[, v$western == d])))
    e <- data.frame(context = gls_blocks$context[b], gene = rep(rownames(v$x), nrow(v$y)), lipid = rep(rownames(v$y), each = nrow(v$x)), r_SD = r(FALSE), r_WD = r(TRUE))
    at <- match(paste(e$context, e$gene, e$lipid), paste(data$edges$context, data$edges$gene, data$edges$lipid))
    stopifnot(!anyNA(at), max(abs(e$r_SD - data$edges$r_SD[at]), abs(e$r_WD - data$edges$r_WD[at])) < 1e-8)
    p <- data$edges[at, c("p_SD", "p_WD")]
    stable[[b]] <- e[p$p_SD <= .05 & p$p_WD <= .05 & e$r_SD * e$r_WD > 0, ]
  }
  stable <- do.call(rbind, stable)
  stable$strength <- pmin(abs(stable$r_SD), abs(stable$r_WD))
  totals <- as.data.frame(table(context = factor(stable$context, gls_blocks$context)), responseName = "stable")
  totals$diet_sensitive <- vapply(gls_blocks$context, function(b) sum(data$edges$network_eligible[data$edges$context == b]), 0L)
  shown <- do.call(rbind, lapply(split(stable, stable$context), function(e) {
    n <- sort(table(e$gene), decreasing = TRUE); best <- vapply(names(n), function(g) max(e$strength[e$gene == g]), 0)
    e <- e[e$gene == names(n)[order(-n, -best)][1L], ]; utils::head(e[order(-e$strength, e$lipid), ], gls_max_links)
  }))
  sensitive <- utils::read.csv(paths[["network"]]); sensitive <- sensitive[!is.na(sensitive$lipid) & nzchar(sensitive$lipid), ]
  sensitive <- sensitive[order(sensitive$context, sensitive$display_rank), ]
  sensitive <- sensitive[sensitive$display_rank <= gls_max_links, ]
  columns <- c("context", "gene", "lipid", "r_SD", "r_WD")
  out <- rbind(cbind(kind = "stable", shown[columns]), cbind(kind = "sensitive", sensitive[columns]))
  out$lipid_label <- data$described$lipid_label[match(out$lipid, data$described$lipid)]
  list(shown = out, totals = totals, stable = stable)
}

gls_fcg <- function(data, paths, draws = 4999L, seed = 1L) {
  set.seed(seed)
  match_lipid <- function(e) {
    e$lipid <- data$described$lipid[match(e$fcg_lipid, data$described$lipid_label)]; e[!is.na(e$lipid), ] }
  expressed <- function(counts) { counts <- as.matrix(counts)[, data$mice$mouse_id]
    edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts)), log = TRUE, prior.count = 2)[rowSums(counts > 0) >= 14L, ] }
  whole <- as.matrix(pb_read(paths[["hepatocytes"]])$layers$counts); colnames(whole) <- sub("_.*", "", colnames(whole))
  zones <- lapply(data$input$rna_counts[c("Periportal", "Pericentral")], expressed)
  measured <- colnames(utils::read.csv(paths[["fcg_lipids"]], row.names = 1L, check.names = FALSE))
  net <- utils::read.csv(paths[["figure3_network"]], check.names = FALSE)
  net <- net[net$node1 %in% measured, ]
  stopifnot(nrow(net) == 162L)  # gene-lipid edges of the sparse Figure 4 network (192 before the 22 Dec 2026 deduplication)
  whole <- expressed(whole)
  figure3 <- match_lipid(data.frame(gene = net$node2, fcg_lipid = net$node1, r = net$mor))
  figure3 <- figure3[figure3$gene %in% rownames(whole), ]

  # Sex-pooled FCG correlations of the Figure 6 genes in their own zone, with the archived within-sex values replayed.
  fcg <- pb_read(paths[["fcg_zonation"]]); fx <- as.matrix(fcg$layers$scale.data)
  fl <- log2(t(as.matrix(utils::read.csv(paths[["fcg_lipids"]], row.names = 1L, check.names = FALSE))))
  plain <- function(x) sub("[-_]0*", "_", x)
  colnames(fl) <- plain(colnames(fl))
  profile <- data.frame(mouse = plain(sub("_Peri.*", "", colnames(fx))), zone = sub(".*_(Peri[a-z]+)_.*", "\\1", colnames(fx)),
    male = grepl("Testes$", colnames(fx)))
  figure5 <- lapply(seq_len(nrow(gls_blocks)), function(b) {
    e <- utils::read.csv(paths[[paste0("figure5_", gls_blocks$context[b])]], check.names = FALSE)
    names(e) <- c("gene", "fcg_lipid", "r_within"); e <- e[e$fcg_lipid %in% rownames(fl), ]
    i <- which(profile$zone == gls_blocks$zone[b]); m <- match(profile$mouse[i], colnames(fl)); i <- i[!is.na(m)]; m <- m[!is.na(m)]
    stopifnot(length(i) == 43L)
    r <- function(k) tcrossprod(gls_unit(fx[unique(e$gene), i[k]]), gls_unit(fl[unique(e$fcg_lipid), m[k]]))[cbind(e$gene, e$fcg_lipid)]
    stopifnot(max(abs(r(profile$male[i] == gls_blocks$male[b]) - e$r_within)) < 1e-8)
    e$r <- r(rep(TRUE, 43L)); e <- match_lipid(e); e[e$gene %in% rownames(zones[[gls_blocks$zone[b]]]), ]
  })
  test <- function(name, x, e, w, within) {
    prepared <- lapply(seq_along(x), function(b) list(x = x[[b]][unique(e[[b]]$gene), ], y = data$lipid[unique(e[[b]]$lipid), ],
      at = cbind(match(e[[b]]$gene, unique(e[[b]]$gene)), match(e[[b]]$lipid, unique(e[[b]]$lipid)))))
    reference <- unlist(w)
    do.call(rbind, lapply(c(SD = FALSE, WD = TRUE), function(d) {
      all <- which(data$western == d)
      r <- function(order) unlist(lapply(seq_along(prepared), function(b) { p <- prepared[[b]]
        k <- if (within) which(data$male[all] == gls_blocks$male[b]) else seq_along(all)
        tcrossprod(gls_unit(p$x[, all[k]]), gls_unit(p$y[, order[k]]))[p$at] }))
      shuffle <- function() { if (!within) return(sample(all)); o <- all
        for (s in c(TRUE, FALSE)) o[data$male[all] == s] <- sample(all[data$male[all] == s]); o }
      observed <- r(all); df <- if (within) 5 else 12
      q <- stats::p.adjust(2 * stats::pt(-abs(observed * sqrt(df / (1 - observed^2))), df), "BH")
      cbind(gls_row(replicate(draws, stats::cor(reference, r(shuffle()))), stats::cor(reference, observed), comparison = name,
        diet = if (d) "WD" else "SD", pairs = length(observed)), same_direction = mean(observed * reference > 0),
        significant_same = sum(q <= .05 & observed * reference > 0), significant_opposite = sum(q <= .05 & observed * reference < 0))
    }))
  }
  own <- lapply(gls_blocks$zone, function(z) zones[[z]])
  pooled <- lapply(figure5, function(e) e[abs(e$r) >= .65, ]); within <- lapply(figure5, function(e) e[abs(e$r_within) >= .65, ])
  rbind(test("Figure 4 network, sexes pooled", list(whole), list(figure3), list(figure3$r), FALSE),
    test("Figure 6 genes, sexes pooled", own, pooled, lapply(pooled, `[[`, "r"), FALSE),
    test("Figure 6 links, within one sex", own, within, lapply(within, `[[`, "r_within"), TRUE))
}

gls_colours <- function() stats::setNames(unname(ZONATION_GONAD_COLORS[c("OPC", "OPP", "TPC", "TPP")]), gls_blocks$context)
gls_number <- function(x) gsub("-", "−", formatC(x, format = "g", digits = 2, flag = "#"), fixed = TRUE)

gls_panel_s19d <- function(result) {
  d <- result$agreement[result$agreement$block != "Mean of the four", ]
  d$y <- rev(seq_len(nrow(d))); d$colour <- unname(gls_colours()[match(d$block, gls_blocks$label)])
  d$text <- sprintf("italic(q) == '%s'", gls_number(d$q))
  names <- sprintf("<span style='color:%s'>%s</span>", d$colour, c("Female PC", "Female PP", "Male PC", "Male PP")[match(d$block, gls_blocks$label)])
  # The permutation range is a thin pale band under the point, named on the panel. As a thick bar it read as a bar plot
  # without its replicates, and with end caps as the confidence interval of the point. There is no
  # value per mouse to draw: each point is one correlation over all gene-lipid pairs.
  chance <- data.frame(agreement = .012, y = d$y[d$block == "Female pericentral"] - .5)
  ggplot2::ggplot(d, ggplot2::aes(agreement, y)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .2, linetype = "dashed") +
    ggplot2::geom_rect(ggplot2::aes(xmin = null_low, xmax = null_high, ymin = y - .13, ymax = y + .13), fill = "grey88") +
    ggplot2::geom_text(data = chance, label = "expected by chance", hjust = 0, colour = "grey45", size = 7, size.unit = "pt",
      family = manuscript_panel_font) +
    ggplot2::geom_point(ggplot2::aes(colour = colour), size = 2.2, shape = 16) +
    ggplot2::geom_text(ggplot2::aes(x = .215, label = text), parse = TRUE, hjust = 0, size = 6.5, size.unit = "pt", family = manuscript_panel_font) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(limits = c(-.17, .34), breaks = c(-.1, 0, .1, .2), labels = scales::label_number(style_negative = "minus"), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(breaks = d$y, labels = names, limits = c(.45, nrow(d) + .55), expand = c(0, 0)) +
    # The x limit runs past the last tick only to carry the q labels, so the axis line stops at the
    # tick and the labels sit beside it, as Figure S19E does below.
    ggplot2::guides(x = ggplot2::guide_axis(cap = "upper")) +
    ggplot2::labs(x = "Agreement between diets<br>(*r* of correlations, SD and WD)", y = NULL) + msp_theme(8) + msp_markdown_titles("x") +
    ggplot2::theme(axis.text.y = ggtext::element_markdown(size = 7), axis.ticks.y = ggplot2::element_blank())
}

# The shade is the size of the change, white to black as in Figure 4A, capped at gls_6j_cap; the direction is a drawn
# triangle beside the number, on the same line, up for higher on WD (no second pair of colours). The triangles
# are polygons, not characters, so Illustrator opens them as shapes. Cells that round to 0 carry the number alone,
# in the place the number keeps in every other cell, so the four rows of numbers read straight across.
gls_classes_cap <- 15
# Half width and height are in the data units of the plot; `up` turns the point upwards.
gls_triangle <- function(x, y, up, id, ink, half, tall) data.frame(id = rep(id, each = 3L), ink = rep(ink, each = 3L),
  x = rep(x, each = 3L) + rep(c(-half, half, 0), length(x)),
  y = rep(y, each = 3L) + rep(ifelse(up, 1, -1), each = 3L) * rep(c(-tall, -tall, tall) / 2, length(x)))
# The class name is set vertically, as Figure 6C sets the same list of classes, and carries no species count:
# both keep the panel low. Figure S19C, which draws the same
# 18 classes of the same cohort, still names a class with its species count.
# width and height are the panel's page in points. Everything outside the plot rectangle - the class names
# below it, the colour bar and key beside it, and the 1 mm margins - is fixed by this theme at gls_classes_frame
# points, so one cell of the grid is the rest of the page divided by the grid.
gls_classes_frame <- c(54.7, 29.9)
# Cells of the grid that the row-label strip takes, left of the first column. The labels are set right-aligned
# 0.2 cells clear of the grid, so they have gls_classes_strip - 0.2 cells; narrower columns need more of them to hold
# the same 17.2 pt label, which is why the strip is counted in cells here and asserted in points below.
gls_classes_strip <- .9
# The page Figure 7L occupies: the full width of the figure. The grid takes whatever is left of the page after the fixed
# gls_classes_frame furniture, and the assertions below say a cell still holds its number and its triangle.
# The page is 73.4 pt deep rather than the 92 it was drawn at first, so that a cell is 10.875 pt rather than
# 15.525 - 70% of its old height - and the page shrinks with the cells instead of leaving them floating in it.
GLS_CLASSES_PAGE <- c(width = 581, height = 73.4)
# The colour bar, in millimetres, and where the two triangles of the key sit below the top of the grid, in points.
# Both follow the shorter page: the bar and the key together are now deeper than the grid itself and hang into the
# white beside the class names, which is empty because the names stand under the columns only.
# The column right of the grid is the most crowded part of the panel, because the page lost 30% of its depth while
# the furniture in that column did not: the bar is 19.8 pt deep, so four tick labels stood 6.6 pt apart at 7 pt type
# and the bottom one ran into the key below it. The bar is now labelled at its two ends only - the shade is a key to
# the sign and size of a change whose exact value is printed in every cell, so the intermediate stops carried nothing
# the reader could not already read off the grid - and the key sits 3 pt lower, which puts 10.4 pt between "0" and
# "WD higher". The key still clears the class names, which are the ink at the foot of the page.
gls_classes_bar_mm <- 7
gls_classes_key_pt <- c(53, 63.5)
gls_panel_classes <- function(classes, class_order, width = GLS_CLASSES_PAGE[["width"]], height = GLS_CLASSES_PAGE[["height"]]) {
  order <- unique(class_order$lipid_class)
  order <- order[order %in% classes$lipid_class[classes$n_lipids >= lipid_class_min_species]]
  d <- classes[classes$lipid_class %in% order, ]
  d$x <- match(d$lipid_class, order); d$y <- 5L - match(d$context, gls_blocks$context)
  d$shade <- abs(d$delta_percentage_points)
  d$value <- round(d$delta_percentage_points)
  # White or black type, whichever has the higher contrast (WCAG) on the cell's own grey.
  grey <- grDevices::col2rgb(scales::seq_gradient_pal("white", "black")(pmin(d$shade / gls_classes_cap, 1)))[1L, ] / 255
  luminance <- ifelse(grey <= .04045, grey / 12.92, ((grey + .055) / 1.055)^2.4)
  d$ink <- ifelse(1.05 / (luminance + .05) > (luminance + .05) / .05, "white", "black")
  # Points of one cell of the grid, to draw triangles of a fixed size in data units.
  cell <- c((width - gls_classes_frame[1L]) / (length(order) + gls_classes_strip), (height - gls_classes_frame[2L]) / 4)
  half <- 2; tall <- 3.8; air <- 1.6; digits <- 3.9 * nchar(abs(d$value))
  # The triangle sits beside the number, on the same line, with air between them: a cell then has to be one line
  # of type deep rather than two, which is where most of the 30% comes from. The number keeps the middle of its
  # cell, so the four rows of numbers still read straight across, and the triangle hangs off its left.
  # The row labels are set right-aligned on x = .3, gls_classes_strip - 0.2 cells from the left edge of the plot;
  # "♀ PC" is 16.9 pt at 7 pt Arial. 1.4 pt of white is left either side of the widest cell.
  stopifnot("A number of Figure 7L and its triangle are wider than their cell" =
      max(digits) + air + 2 * half + 2.8 < cell[1L],
    "A number of Figure 7L is taller than its cell" = max(5.01, tall) + 1.6 < cell[2L],
    "A row label of Figure 7L is wider than the strip beside the grid" = (gls_classes_strip - .2) * cell[1L] > 17.2)
  d$label_y <- d$y
  triangle <- function(...) gls_triangle(..., half = half / cell[1L], tall = tall / cell[2L])
  moved <- d[d$value != 0, ]
  marks <- triangle(moved$x - (3.9 * nchar(abs(moved$value)) / 2 + air + half) / cell[1L], moved$y,
    moved$value > 0, seq_len(nrow(moved)), moved$ink)
  points_up <- tapply(marks$y, marks$id, function(y) y[3L] > y[1L])
  stopifnot("A triangle of Figure 7L points against the sign of its change" = all(points_up == (moved$delta_percentage_points > 0)))
  # The key sits beside the grid, under the colour bar: the vertical class names fill the strip below it.
  # 7.4 pt clear of the grid and 3.4 pt of air before the words, in points rather than cells, so the key keeps
  # its distance from the grid whatever the column width is.
  key_x <- length(order) + .5 + 7.4 / cell[1L]; key_y <- 4.5 - gls_classes_key_pt / cell[2L]
  stopifnot("The key of Figure 7L runs off the foot of its page" = max(gls_classes_key_pt) + 3.5 < height - 2.835)
  key <- triangle(rep(key_x, 2L), key_y, c(TRUE, FALSE), 1:2, "black")
  rows <- data.frame(y = 4:1, label = c("♀ PC", "♀ PP", "♂ PC", "♂ PP"), colour = unname(gls_colours()))
  text <- function(...) ggplot2::geom_text(..., size = 7, size.unit = "pt", family = manuscript_panel_font)
  ggplot2::ggplot(d, ggplot2::aes(x, y)) +
    ggplot2::geom_tile(ggplot2::aes(fill = shade), colour = "black", linewidth = msp_linewidth(.2)) +
    text(ggplot2::aes(y = label_y, label = abs(value)), colour = d$ink) +
    ggplot2::geom_polygon(data = marks, ggplot2::aes(x, y, group = id), fill = marks$ink) +
    ggplot2::geom_polygon(data = key, ggplot2::aes(x, y, group = id), fill = "black") +
    text(data = data.frame(x = key_x + 3.4 / cell[1L], y = key_y, label = c("WD higher", "WD lower")), ggplot2::aes(label = label), hjust = 0) +
    text(data = rows, ggplot2::aes(.3, y, label = label), colour = rows$colour, hjust = 1) +
    ggplot2::scale_fill_gradient(low = "white", high = "black", limits = c(0, gls_classes_cap), oob = scales::squish, breaks = c(0, gls_classes_cap),
      labels = c("0", if (max(d$shade) > gls_classes_cap) "≥ 15" else "15"), name = "|WD − SD|\n(% points)") +
    ggplot2::scale_x_continuous(breaks = seq_along(order), labels = order, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(expand = c(0, 0), breaks = NULL) +
    ggplot2::coord_cartesian(xlim = c(.5 - gls_classes_strip, length(order) + .5), ylim = c(.5, 4.5), clip = "off") +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::guides(fill = ggplot2::guide_colourbar(display = "gradient", barwidth = grid::unit(2.2, "mm"),
      barheight = grid::unit(gls_classes_bar_mm, "mm"))) +
    ggplot2::theme_minimal(base_size = 7, base_family = manuscript_panel_font) +
    # The class names are turned 90 degrees to the right, so each reads downwards from the grid with the
    # first letter against the axis (James, 27 December 2026). ggplot measures the angle anticlockwise, so
    # that is -90 with hjust = 0; the earlier +90 with hjust = 1 read upwards from the foot of the page.
    # The strings are unchanged, so the panel's ink is the same depth either way and the row gaps hold.
    ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(colour = "black", angle = -90, hjust = 0, vjust = .5, size = 7),
      # The top tick label is centred on the bar's top edge, so the title needs room below it or the two overprint.
      # hjust is set because the save-time type rule otherwise centres the labels, which runs "≥ 15" into the bar.
      legend.title = ggplot2::element_text(size = 7, margin = ggplot2::margin(b = 2, unit = "mm")),
      legend.text = ggplot2::element_text(hjust = 0, margin = ggplot2::margin(l = .8, unit = "mm")), legend.justification = "top",
      legend.ticks = ggplot2::element_blank(),  # they are drawn in white across the bar

      legend.box.spacing = grid::unit(2.4, "mm"), plot.margin = ggplot2::margin(1, 1, 1, 1, "mm"))
}

# The page Figure 7M occupies, in millimetres: 581 x 164 pt.
GLS_LINKS_PAGE <- c(width = 205, height = msp_page_mm(164))
# Units are millimetres. Each block's content is 49.2 mm wide; the rest of the width is split into three equal gaps.
# The lipid names start 14.9 mm into their block. A gene label too long to leave a visible line before that moves
# the names of its own network to the right, and a block whose longest name would then reach its SD cell is wider.
# The sign of r is a drawn triangle beside its size - beside, not above it as in 7L, because a block is two columns
# of wide cells rather than eighteen narrow ones - and here up is a positive r and down a negative one.
# Neither the triangle nor the solid-against-dashed line carries a key on the panel: both are defined in the legend,
# and the line only repeats, for the stronger of a pair's two correlations, the sign its tiles already give.
# Each column is named by a lobule slice over it rather than in words; see the wedge block below.
# Every network is centred on its gene: the gene is level with the middle of its links, whatever their number, on a
# grid gls_max_links rows tall. The SD and WD headings stand directly over the first cell of their own network.
gls_panel_links <- function(shown, width = GLS_LINKS_PAGE[["width"]], height = GLS_LINKS_PAGE[["height"]]) {
  content <- 49.2; step <- 4.15; colours <- gls_colours()
  sd <- 40.7; wd <- 46.35;  # cells are 5.55 mm: a triangle and ".78" at 7 pt are 4.9 mm wide
  # label_end is where a gene label ends in its block: .8 mm in, its italic name, and geom_label's two margins.
  networks <- unique(shown[c("context", "kind", "gene")])
  mm <- function(label, face = "plain") msp_width_pt(label, 7, face) * 25.4 / 72
  networks$label_end <- .8 + vapply(networks$gene, mm, 0, face = "italic") + 2 * .8
  networks$name_width <- mapply(function(context, kind) mm(shown$lipid_label[shown$context == context & shown$kind == kind]),
    networks$context, networks$kind)
  networks$least <- pmax(14.9, networks$label_end + 2.3)
  room <- sd - 5.55 / 2 - .6
  extra <- vapply(gls_blocks$context, function(b) max(0, (networks$least + networks$name_width)[networks$context == b] - room), 0)
  networks$name_at <- ifelse(networks$least > 14.9,
    pmin(networks$label_end + 4.5, room + extra[networks$context] - networks$name_width), 14.9)
  gap <- (width - 4 * content - sum(extra)) / 3
  stopifnot("The blocks of Figure 7M stand too close together" = gap >= .9)
  lefts <- stats::setNames(cumsum(c(0, (content + extra + gap)[-4L])), gls_blocks$context)
  tops <- c(stable = height - 12, sensitive = height - 12 - gls_max_links * step - 6)
  d <- do.call(rbind, lapply(split(shown, list(shown$context, shown$kind), drop = TRUE), function(e) {
    e$left <- lefts[[e$context[1L]]]
    e$sd <- e$left + sd + extra[[e$context[1L]]]; e$wd <- e$left + wd + extra[[e$context[1L]]]
    top <- tops[[e$kind[1L]]]
    e$hub <- top - (gls_max_links - 1) / 2 * step
    e$y <- e$hub + ((nrow(e) + 1) / 2 - seq_len(nrow(e))) * step
    e$first <- max(e$y)
    network <- networks[networks$context == e$context[1L] & networks$kind == e$kind[1L], ]
    e$fan <- e$left + network$label_end - 2.7
    e$name_at <- e$left + network$name_at
    e$name_width <- network$name_width
    e
  }))
  stopifnot("A network of Figure 7M has more links than its grid has rows" = all(table(d$context, d$kind) <= gls_max_links))
  d$colour <- unname(colours[d$context])
  strong <- ifelse(abs(d$r_SD) > abs(d$r_WD), d$r_SD, d$r_WD)
  d$direction <- ifelse(strong > 0, "positive", "negative")
  hubs <- unique(d[c("context", "kind", "gene", "left", "hub", "colour")])
  cells <- rbind(data.frame(x = d$sd, y = d$y, r = d$r_SD), data.frame(x = d$wd, y = d$y, r = d$r_WD))
  # A line is solid for a positive and dashed for a negative r: the printed signs must say the same.
  stopifnot("A line of Figure 7M disagrees with the sign of its r" = all((d$direction == "negative") == (strong < 0)),
    all(d$kind != "stable" | d$r_SD * d$r_WD > 0))
  # A cell that rounds to .00 carries the number alone.
  cells$text <- sub("0.", ".", sprintf("%.2f", abs(cells$r)), fixed = TRUE)
  cells$ink <- ifelse(abs(cells$r) >= .5, "white", "black")
  pt <- 25.4 / 72; half <- 1.7 * pt; tall <- 3.3 * pt; digits <- 9.8 * pt; space <- .9 * pt
  signed <- cells[abs(round(cells$r, 2)) > 0, ]
  cells$text_x <- cells$x + ifelse(abs(round(cells$r, 2)) > 0, half + space / 2, 0)
  marks <- gls_triangle(signed$x - (digits + space) / 2, signed$y, signed$r > 0, seq_len(nrow(signed)), signed$ink, half, tall)
  points_up <- tapply(marks$y, marks$id, function(y) y[3L] > y[1L])
  stopifnot("A triangle of Figure 7M points against the sign of its r" = all(points_up == (signed$r > 0)),
    "The triangle and number of Figure 7M are wider than their cell" = 2 * half + space + digits < 5.55,
    "A lipid name of Figure 7M runs into its SD cell" = all(d$name_at + d$name_width < d$sd - 5.55 / 2 - .5))
  heads <- unique(d[c("left", "sd", "wd", "kind", "first")]); heads$y <- tops[heads$kind] + 3.9
  heads$label <- ifelse(heads$kind == "stable", "Same on both diets", "Different between diets")
  # The two row headings are written once, over the leftmost block, because all four blocks of a row share it. The
  # SD and WD headings are not: each names its own column of cells, so every block needs its own pair.
  heads$row_label <- ifelse(heads$left == min(heads$left), heads$label, "")
  diet <- rbind(data.frame(x = heads$sd, y = heads$first + 3.9, label = "SD"),
    data.frame(x = heads$wd, y = heads$first + 3.9, label = "WD"))
  # A slice of the lobule over each column names it, in place of the four written group names. It is the cartoon of
  # Figures 5A, 5C, 6A and 6D - the same msp_lobule_wedge_zones() geometry, lying on its side with the central vein
  # at the left - so the colours name the sex, the filled zone is the one its column is about, and the other zone is
  # the grey 5C gives a zone it is not naming. The slice is centred on its block rather than set at its left edge,
  # and follows the block if the widths change, because both come from lefts.
  # 3.8 to 1, the proportions of the slice in 6D, but smaller than any other slice in the paper: it is a label, and
  # the band the four written names left behind has to hold it and still leave more white space over the panel than
  # the names did. The slice ends 1.3 mm above the panel's top edge, which is 5.1 pt of the gap to the row above.
  wedge <- c(length = 13.7, width = 3.6, base = height - 5.4)
  centres <- unname(lefts) + (content + extra) / 2
  stopifnot("A lobule slice of Figure 7M runs outside the column it names" =
      all(centres - wedge[["length"]] / 2 >= unname(lefts) & centres + wedge[["length"]] / 2 <= unname(lefts) + content + extra),
    "A lobule slice of Figure 7M runs into the row heading under it" = wedge[["base"]] > max(heads$y) + 1.3,
    "A lobule slice of Figure 7M runs off the top of the page" = wedge[["base"]] + wedge[["width"]] <= height)
  wedges <- do.call(rbind, lapply(seq_len(nrow(gls_blocks)), function(b) {
    fill <- c(PC = "#BBBBBB", PP = "#BBBBBB")
    fill[[if (gls_blocks$zone[b] == "Pericentral") "PC" else "PP"]] <- unname(colours[gls_blocks$context[b]])
    # The helper measures y downwards from its corner, as a page does; here y runs up the panel, so it is subtracted.
    piece <- msp_lobule_wedge_zones(centres[b] - wedge[["length"]] / 2, 0, wedge[["length"]], wedge[["width"]],
      towards = "right", long_side = "bottom")
    # The periportal piece is the whole slice and the pericentral one is painted over it, so the two have to reach
    # the page in that order. geom_polygon draws its groups in the order of their values, not of their rows, so the
    # group is numbered rather than named: an alphabetical "PC" before "PP" would hide the pericentral zone.
    data.frame(x = piece$x, y = wedge[["base"]] - piece$y, zone = piece$zone, fill = unname(fill[piece$zone]),
      part = 2L * b - as.integer(piece$zone == "PP"))
  }))
  stopifnot("A lobule slice of Figure 7M would paint its periportal zone over its pericentral one" =
      all(wedges$part[wedges$zone == "PP"] %% 2L == 1L),
    "A lobule slice of Figure 7M is not two-toned" =
      all(tapply(wedges$fill, wedges$part, function(f) length(unique(f))) == 1L) &&
      length(unique(wedges$fill)) == 5L)
  text <- function(...) ggplot2::geom_text(..., size.unit = "pt", family = manuscript_panel_font)
  ggplot2::ggplot() +
    ggplot2::geom_segment(data = d, ggplot2::aes(fan, hub, xend = name_at - .5, yend = y, linetype = direction), colour = d$colour, linewidth = .35) +
    ggplot2::geom_tile(data = cells, ggplot2::aes(x, y, fill = abs(r)), width = 5.55, height = step - .25) +
    text(data = cells, ggplot2::aes(text_x, y, label = text), colour = cells$ink, size = 7) +
    ggplot2::geom_polygon(data = marks, ggplot2::aes(x, y, group = id), fill = marks$ink) +
    text(data = d, ggplot2::aes(name_at, y, label = lipid_label), hjust = 0, size = 7) +
    ggplot2::geom_label(data = hubs, ggplot2::aes(left + .8, hub, label = gene), colour = "white", hjust = 0, fill = hubs$colour, border.colour = "black", fontface = "italic", size = 7, size.unit = "pt",
      family = manuscript_panel_font, linewidth = .2, label.r = grid::unit(1.6, "mm"), label.padding = grid::unit(.8, "mm")) +
    ggplot2::geom_polygon(data = wedges, ggplot2::aes(x, y, group = part), fill = wedges$fill) +
    text(data = heads, ggplot2::aes(left + 1, y, label = row_label), hjust = 0, size = 7) +
    text(data = diet, ggplot2::aes(x, y, label = label), size = 7) +
    ggplot2::scale_fill_gradient(low = "white", high = "black", limits = c(0, 1), guide = "none") +
    ggplot2::scale_linetype_manual(values = c(positive = "solid", negative = "22"), guide = "none") +
    ggplot2::coord_fixed(xlim = c(0, width), ylim = c(0, height), expand = FALSE, clip = "off") + ggplot2::theme_void()
}

# SD filled and WD open, the convention of Figure 7 and of Figures S18A, S18B and S19C: taken from
# msp_diet_fill() rather than written out again here, so the supplement cannot drift from Figure 7.
# (This function and gls_panel_s19d() were named for Figures S25F and S25E until 27 December 2026;
# those letters went stale in the 26-to-19 consolidation and the panels have been S19E and S19D
# since. Nothing they draw changed with the rename.)
gls_panel_s19e <- function(fcg) {
  d <- fcg; name <- unique(d$comparison)
  d$y <- 3 - match(d$comparison, name) + 1 + ifelse(d$diet == "SD", .18, -.18)
  d$text <- sprintf("italic(p) == '%s'", gls_number(d$p))
  ggplot2::ggplot(d, ggplot2::aes(agreement, y)) + ggplot2::geom_vline(xintercept = 0, linewidth = .2, colour = "grey60") +
    ggplot2::geom_rect(ggplot2::aes(xmin = null_low, xmax = null_high, ymin = y - .13, ymax = y + .13), fill = "grey86") +
    ggplot2::geom_point(ggplot2::aes(fill = diet), shape = 21, size = 1.9, stroke = .4) +
    ggplot2::geom_text(ggplot2::aes(x = 1.12, label = text), parse = TRUE, hjust = 0, size = 6.5, size.unit = "pt", family = manuscript_panel_font) +
    ggplot2::scale_fill_manual(values = c(SD = msp_diet_fill("SD"), WD = msp_diet_fill("WD")), name = NULL) +
    ggplot2::scale_x_continuous(limits = c(-1.02, 1.75), breaks = c(-1, -.5, 0, .5, 1), labels = scales::label_number(style_negative = "minus"), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(breaks = 3:1, labels = sub(", ", ",\n", name), limits = c(.5, 3.5), expand = c(0, 0)) +
    # As in S19D: the axis line stops at the last tick and the p labels sit beside it, not over it.
    ggplot2::guides(x = ggplot2::guide_axis(cap = "upper")) +
    ggplot2::labs(x = "**Agreement with the FCG cohort**<br>(*r* of correlations)", y = NULL) + msp_theme(7) + msp_markdown_titles("x") +
    ggplot2::theme(legend.position = "top", legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.spacing = grid::unit(.5, "mm"), axis.ticks.y = ggplot2::element_blank())
}

gls_run <- function(args = commandArgs(TRUE)) {
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args))) stop("Usage: --output=FRESH_DIR | --validate-only", call. = FALSE)
  paths <- gls_paths()
  stopifnot(all(file.exists(paths)))
  data <- gls_load(paths)
  links <- gls_links(data, paths)
  if (validate) { print(links$totals); return(invisible(TRUE)) }
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  # 19,999 draws, so the pooled p values and expected counts the manuscript quotes are steady in the
  # digits it prints; the sensitivity runs below keep the cheaper default.
  main <- gls_agreement(data, draws = 19999L)
  tables <- list(agreement_between_diets = main$agreement, stable_link_counts = main$links, agreement_sensitivity = gls_sensitivity(data),
    change_between_diets = gls_change(data), agreement_with_fcg = gls_fcg(data, paths), network_links = links$shown,
    stable_links = links$stable, link_totals = links$totals)
  dir.create(file.path(output, "tables"), recursive = TRUE); dir.create(file.path(output, "panels"))
  for (name in names(tables)) utils::write.csv(tables[[name]], file.path(output, "tables", paste0(name, ".csv")), row.names = FALSE)
  for (name in setdiff(names(tables), c("stable_links", "agreement_sensitivity"))) { cat("\n", name, "\n", sep = ""); print(tables[[name]], row.names = FALSE, digits = 3) }
  draw <- function(plot, name, width, height) manuscript_panel_graphics(plot, file.path(output, "panels", name), width, height)
  draw(gls_panel_classes(utils::read.csv(paths[["classes"]]), utils::read.csv(paths[["class_order"]])),
    "Figure7L", msp_page_mm(GLS_CLASSES_PAGE[["width"]]), msp_page_mm(GLS_CLASSES_PAGE[["height"]]))
  draw(gls_panel_links(links$shown), "Figure7M", GLS_LINKS_PAGE[["width"]], GLS_LINKS_PAGE[["height"]])
  draw(gls_panel_s19d(main), "FigureS19D", 60, 46)
  draw(gls_panel_s19e(tables$agreement_with_fcg), "FigureS19E", 90, 60)
  # analysis_current() and analysis_path() resolve to absolute paths; record them relative to the repository root
  utils::write.csv(analysis_portable_manifest(data.frame(role = names(paths), path = unname(paths),
    sha256 = vapply(paths, digest::digest, "", file = TRUE, algo = "sha256"))), file.path(output, "input_sha256.csv"), row.names = FALSE)
  message("Wrote Figures 7L, 7M, S19D and S19E with their tables to ", output)
}

if (sys.nframe() == 0L) gls_run()
