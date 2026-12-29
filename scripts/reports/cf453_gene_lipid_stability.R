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
  fcg_lipids = "../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv",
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
# on both diets in the same direction. Per block, the gene with the most stable links is shown, and the diet-sensitive
# examples are cut by their saved display_rank. stable_link_counts gives the number expected by chance.
#
# Every network shows exactly gls_max_links edges from 28 December 2026, so that the eight blocks read as one grid
# (James: "can we show 5 edges per gene, even if it means loosening the thresholds, to have a nice symmetry like in
# 6d"; and, asked what to do where fewer than five qualify, "always top five"). Two of the eight were short before:
# Rapgef4os1 had two edges and Gabbr2 four, while the other six had more candidates than places.
#
# So the display is a ranking and a cut, not a threshold. The gene is still chosen on the edges that pass the test -
# the hub is the gene with the most of them - and the five drawn are that gene's five strongest, whether or not each
# one passes. Strength is the SMALLER of the two diets' |r|, which is what "the same on both diets" means: an edge
# that is 0.95 on one diet and 0.45 on the other is not stable, and ranking by the mean of the two would promote it.
# Two things the rank cannot be allowed to do, and neither can happen here:
# - an edge whose r changes sign between diets is never drawn in this block, whatever its size, because the block
#   claims agreement and a sign flip is the opposite of agreement. Rapgef4os1's strongest non-qualifying edge is
#   exactly that, CL(18:2_18:2_18:2_22:5) at +0.88 on SD and -0.79 on WD, and it is excluded by the same-sign rule
#   rather than by its p value;
# - the five are not described as significant. The legend says they are the five strongest, because three of
#   Rapgef4os1's and one of Gabbr2's sit just under the p <= 0.05 line (|r| about 0.73 to 0.75 on the weaker diet)
#   rather than over it. below_threshold in network_links.csv marks each of them.
gls_max_links <- 5L
gls_links <- function(data, paths) {
  blocks <- list()
  for (b in seq_len(nrow(gls_blocks))) {
    v <- gls_block(data, b)
    r <- function(d) c(tcrossprod(gls_unit(v$x[, v$western == d]), gls_unit(v$y[, v$western == d])))
    e <- data.frame(context = gls_blocks$context[b], gene = rep(rownames(v$x), nrow(v$y)), lipid = rep(rownames(v$y), each = nrow(v$x)), r_SD = r(FALSE), r_WD = r(TRUE))
    at <- match(paste(e$context, e$gene, e$lipid), paste(data$edges$context, data$edges$gene, data$edges$lipid))
    stopifnot(!anyNA(at), max(abs(e$r_SD - data$edges$r_SD[at]), abs(e$r_WD - data$edges$r_WD[at])) < 1e-8)
    p <- data$edges[at, c("p_SD", "p_WD")]
    e$agrees <- e$r_SD * e$r_WD > 0
    e$passes <- p$p_SD <= .05 & p$p_WD <= .05 & e$agrees
    e$strength <- pmin(abs(e$r_SD), abs(e$r_WD))
    blocks[[b]] <- e
  }
  names(blocks) <- gls_blocks$context
  stable <- do.call(rbind, lapply(blocks, function(e) e[e$passes, ]))
  totals <- as.data.frame(table(context = factor(stable$context, gls_blocks$context)), responseName = "stable")
  totals$diet_sensitive <- vapply(gls_blocks$context, function(b) sum(data$edges$network_eligible[data$edges$context == b]), 0L)
  shown <- do.call(rbind, lapply(gls_blocks$context, function(context) {
    e <- stable[stable$context == context, ]
    n <- sort(table(e$gene), decreasing = TRUE); best <- vapply(names(n), function(g) max(e$strength[e$gene == g]), 0)
    hub <- names(n)[order(-n, -best)][1L]
    candidates <- blocks[[context]]; candidates <- candidates[candidates$gene == hub & candidates$agrees, ]
    stopifnot("A gene of Figure 7M has fewer than five edges that agree between the diets" =
      nrow(candidates) >= gls_max_links)
    utils::head(candidates[order(-candidates$strength, candidates$lipid), ], gls_max_links)
  }))
  shown$below_threshold <- !shown$passes
  sensitive <- utils::read.csv(paths[["network"]]); sensitive <- sensitive[!is.na(sensitive$lipid) & nzchar(sensitive$lipid), ]
  sensitive <- sensitive[order(sensitive$context, sensitive$display_rank), ]
  sensitive <- sensitive[sensitive$display_rank <= gls_max_links, ]
  columns <- c("context", "gene", "lipid", "r_SD", "r_WD")
  # The diet-sensitive block already carried five examples for every gene, so only the stable block needed topping
  # up; a sensitive edge is drawn because Workflow 16 selected it, and none of them is below a threshold here.
  stopifnot("A diet-sensitive network of Figure 7M no longer holds five examples" =
    all(table(sensitive$context) == gls_max_links))
  out <- rbind(cbind(kind = "stable", shown[columns], below_threshold = shown$below_threshold),
    cbind(kind = "sensitive", sensitive[columns], below_threshold = FALSE))
  out$lipid_label <- data$described$lipid_label[match(out$lipid, data$described$lipid)]
  # stable_links.csv keeps the columns it always had; agrees and passes are working columns of the selection above.
  list(shown = out, totals = totals, stable = stable[c("context", "gene", "lipid", "r_SD", "r_WD", "strength")])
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
# The class name is set horizontally from 28 December 2026 (James: "rotate column labels 90 degrees to the left, so
# that e.g. HexCer is horizontal with H on the left and r on the right"). It carries no species count, as Figure 6C
# sets the same list; Figure S19C, which draws the same 18 classes of the same cohort, still names a class with its
# species count. Eighteen classes across 581 pt leave about 30 pt of pitch and the longest name, HexCer, is about
# 20.5 pt at 7 pt Arial, so they fit upright with room to spare, and the depth the turned names used goes back to the
# grid: the cells grow from 10.9 to about 14 pt.
# width and height are the panel's page in points. Everything outside the plot rectangle - the class names below it
# and the 1 mm margins - is measured from the built plot by gls_classes_fixed_pt() rather than written down, because
# turning the names changed it and a hard-coded frame would have gone quietly stale.
# Cells of the grid that the row-label strip takes, left of the first column. The labels are set right-aligned
# 0.2 cells clear of the grid, so they have gls_classes_strip - 0.2 cells; narrower columns need more of them to hold
# the same 17.2 pt label, which is why the strip is counted in cells here and asserted in points below.
gls_classes_strip <- .9
# The page Figure 7L occupies: the full width of the figure. The grid takes whatever is left of the page after the
# measured furniture and the key column, and the assertions below say a cell still holds its number and its triangle.
# The page is 73.4 pt deep rather than the 92 it was drawn at first, so that the page shrinks with the cells instead
# of leaving them floating in it.
GLS_CLASSES_PAGE <- c(width = 581, height = 73.4)

# The key, drawn by this script rather than by a ggplot2 guide, and every element of it centred on one x.
#
# James, 28 December 2026: "the colour key on the right, centre the different elements and move WD higher and WD lower
# down a bit to avoid being too close to 0". Measured on the panel this replaces, the six elements' centres ran from
# 552.13 to 558.76 - a 6.6 pt spread - because the guide ranged them from two different left edges at four different
# widths, and "WD higher" (y 48.31 to 56.12) actually overlapped "0" (42.05 to 49.86) by 1.55 pt.
#
# A guide cannot be made to line up that way: its labels stand beside the bar, so their centres can never be the
# bar's. The bar is therefore drawn here as a column of gradient slices in the panel's own coordinates, with "≥ 15"
# above it and "0" below it, and every element - both title lines, both end labels, and each triangle with its words -
# is centred on the bar's own centre x, which is computed below and never typed.
#
# All seven measures are in points and the layout is built from them in order down the page, so the gap between "0"
# and "WD higher" is a number in this list (air) rather than an accident of two independent placements. line is the
# printed height of one 7 pt line, as measured with pdftotext -bbox on the panel this replaces.
GLS_CLASSES_KEY <- c(line = 7.81, gap = 1.1, bar = 12, air = 4, grid_gap = 7.4, triangle = 3.4, space = 1.6)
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
  # The key column, in points: the widest of its elements, plus the triangle and its space where there is one.
  key <- GLS_CLASSES_KEY
  key_words <- c("WD higher", "WD lower")
  key_width <- max(msp_width_pt("|WD \u2212 SD|", 7), msp_width_pt("(% points)", 7), msp_width_pt("\u2265 15", 7),
    key[["triangle"]] + key[["space"]] + max(vapply(key_words, msp_width_pt, 0, size = 7)))
  # Points of one cell of the grid, to draw triangles of a fixed size in data units. The furniture outside the plot
  # rectangle is measured from the built plot rather than written down; the key column is reserved in points and the
  # rest of the width is the grid, so neither depends on the other.
  fixed <- gls_classes_fixed_pt(gls_classes_frame_plot(order), width, height)
  cell <- c((width - fixed[1L] - key[["grid_gap"]] - key_width) / (length(order) + gls_classes_strip),
    (height - fixed[2L]) / 4)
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
  # The key stands right of the grid, every element centred on the colour bar's own centre x. The bar is key_width/2
  # into the key column, which itself starts grid_gap points clear of the grid, so the centre follows the column
  # width if a longer word ever widens it; nothing here is a typed page coordinate.
  centre_x <- length(order) + .5 + (key[["grid_gap"]] + key_width / 2) / cell[1L]
  # Down the key column, in points from the top of the plot rectangle, in the order the elements are read.
  line <- key[["line"]]; at <- cumsum(c(.5 * line, line, key[["gap"]] + line, 0))
  bar_top <- 3 * line + 2 * key[["gap"]]; bar_bottom <- bar_top + key[["bar"]]
  at <- c(title = at[1L], title2 = at[2L], high = at[3L], low = bar_bottom + key[["gap"]] + .5 * line)
  at <- c(at, higher = unname(at[["low"]] + line + key[["air"]]), lower = unname(at[["low"]] + 2 * line + key[["air"]] + key[["gap"]]))
  # The ink of the key: the top of its first line and the foot of its last, against the page's 1 mm margins.
  stopifnot("The key of Figure 7L runs off the foot of its page" = at[["lower"]] + .5 * line < height - 2 * 2.835,
    "The air between 0 and WD higher in the key of Figure 7L is less than 4 pt" =
      at[["higher"]] - at[["low"]] - line >= 4 - 1e-9)
  y_at <- function(name) 4.5 - at[[name]] / cell[2L]
  # The bar as a column of slices of the same scale the cells use, with a hairline round it so that its white end
  # reads as part of the bar and not as page.
  steps <- 64L
  bar <- data.frame(x = centre_x, shade = (seq_len(steps) - .5) / steps * gls_classes_cap,
    y = 4.5 - (bar_bottom - (seq_len(steps) - .5) / steps * key[["bar"]]) / cell[2L])
  frame <- data.frame(xmin = centre_x - 3.12 / cell[1L], xmax = centre_x + 3.12 / cell[1L],
    ymin = 4.5 - bar_bottom / cell[2L], ymax = 4.5 - bar_top / cell[2L])
  # Each triangle sits left of its words, and the two rows are left-aligned on the WIDER of them, which is
  # what puts the two triangles on one vertical (James, 28 December 2026: "fig. 7L: pull the WD lower line
  # slightly to the left so the arrows are vertically aligned"). Until then each row was centred on
  # centre_x independently, so a row's triangle started half its own width left of centre and "WD higher",
  # being the wider of the two, began further left than "WD lower". The fix is structural rather than a
  # nudge: one left edge, max(key_group) / 2 from the centre, for both rows. It cannot overflow, because
  # key_width is already the maximum over key_words and the narrower row only moves inward - the leftward
  # move of "WD lower" is exactly half the difference in the two words' widths, computed and never typed.
  key_group <- key[["triangle"]] + key[["space"]] + vapply(key_words, msp_width_pt, 0, size = 7)
  key_left <- max(key_group) / 2
  key_marks <- triangle(centre_x + (key[["triangle"]] / 2 - key_left) / cell[1L],
    c(y_at("higher"), y_at("lower")), c(TRUE, FALSE), 1:2, "black")
  key_text <- data.frame(x = centre_x + (key[["triangle"]] + key[["space"]] - key_left) / cell[1L],
    y = c(y_at("higher"), y_at("lower")), label = key_words)
  stopifnot("The two rows of Figure 7L's key no longer start on one left edge" =
      diff(range(tapply(key_marks$x, key_marks$id, mean))) < 1e-9 && diff(range(key_text$x)) < 1e-9,
    "A row of Figure 7L's key runs outside the key column" =
      max(key_group) <= key_width + 1e-9)
  key_lines <- data.frame(x = centre_x, y = vapply(c("title", "title2", "high", "low"), y_at, 0),
    label = c("|WD \u2212 SD|", "(% points)", if (max(d$shade) > gls_classes_cap) "\u2265 15" else "15", "0"))
  rows <- data.frame(y = 4:1, label = c("♀ PC", "♀ PP", "♂ PC", "♂ PP"), colour = unname(gls_colours()))
  text <- function(...) ggplot2::geom_text(..., size = 7, size.unit = "pt", family = manuscript_panel_font)
  ggplot2::ggplot(d, ggplot2::aes(x, y)) +
    ggplot2::geom_tile(ggplot2::aes(fill = shade), colour = "black", linewidth = msp_linewidth(.2)) +
    text(ggplot2::aes(y = label_y, label = abs(value)), colour = d$ink) +
    ggplot2::geom_polygon(data = marks, ggplot2::aes(x, y, group = id), fill = marks$ink) +
    ggplot2::geom_tile(data = bar, ggplot2::aes(x, y, fill = shade), width = 6.24 / cell[1L],
      height = key[["bar"]] / steps / cell[2L]) +
    ggplot2::geom_rect(data = frame, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE, fill = NA, colour = "black", linewidth = msp_linewidth(.2)) +
    ggplot2::geom_polygon(data = key_marks, ggplot2::aes(x, y, group = id), fill = "black") +
    text(data = key_text, ggplot2::aes(x, y, label = label), hjust = 0) +
    text(data = key_lines, ggplot2::aes(x, y, label = label), hjust = .5) +
    text(data = rows, ggplot2::aes(.3, y, label = label), colour = rows$colour, hjust = 1) +
    ggplot2::scale_fill_gradient(low = "white", high = "black", limits = c(0, gls_classes_cap), oob = scales::squish,
      guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq_along(order), labels = order, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(expand = c(0, 0), breaks = NULL) +
    ggplot2::coord_cartesian(xlim = c(.5 - gls_classes_strip,
      length(order) + .5 + (key[["grid_gap"]] + key_width) / cell[1L]), ylim = c(.5, 4.5), clip = "off") +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 7, base_family = manuscript_panel_font) +
    # The class names stand upright from 28 December 2026 (James: "rotate column labels 90 degrees to the left, so
    # that e.g. HexCer is horizontal with H on the left and r on the right"). They were turned -90 with hjust = 0
    # until then, reading downwards from the grid.
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(colour = "black", size = 7),
      plot.margin = ggplot2::margin(1, 1, 1, 1, "mm"))
}

# The plot rectangle of Figure 7L on a page this size, measured rather than assumed: the same gtable arithmetic
# sbd_gtable_pt() does for Figure 7F. Returns the page minus the panel, in points, across and down - the margins
# and the class names below the grid. The plot it measures carries the same theme and the same axis labels as the
# panel itself and nothing else, because only those decide the furniture.
gls_classes_frame_plot <- function(order) {
  ggplot2::ggplot(data.frame(x = seq_along(order), y = 1), ggplot2::aes(x, y)) + ggplot2::geom_blank() +
    ggplot2::scale_x_continuous(breaks = seq_along(order), labels = order, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(expand = c(0, 0), breaks = NULL) + ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 7, base_family = manuscript_panel_font) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(colour = "black", size = 7),
      plot.margin = ggplot2::margin(1, 1, 1, 1, "mm"))
}

gls_classes_fixed_pt <- function(plot, width, height) {
  file <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(file, width = width / 72, height = height / 72, family = manuscript_panel_font)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  g <- ggplot2::ggplotGrob(plot)
  fixed <- function(units, convert) sum(convert(units[grid::unitType(units) != "null"], "bigpts", valueOnly = TRUE))
  out <- c(fixed(g$widths, grid::convertWidth), fixed(g$heights, grid::convertHeight))
  stopifnot("The furniture of Figure 7L leaves no room for its grid" = out[1L] < width - 100 && out[2L] < height - 20)
  out
}

# A lipid name on two lines, broken where the name itself already divides: after a chain separator, a semicolon, a
# slash or an opening bracket, as Figure 6D sets Cer(18:0; over O3/23:0). Of those places the one that leaves the two
# lines most nearly equal is taken, so the wrapped name is as narrow as it can be made without inventing a hyphen.
# The type size never changes: 7 pt is the floor for in-panel text throughout the paper.
gls_wrap_name <- function(label) {
  glyphs <- strsplit(label, "")[[1L]]
  breaks <- which(glyphs %in% c("_", ";", "/"))
  # Breaking straight after the head group's bracket leaves a first line of "FAHFA(" and is only used when the name
  # divides nowhere else.
  if (!length(breaks)) breaks <- which(glyphs == "(")
  stopifnot("A lipid name of Figure 7M has nowhere to break" = length(breaks) > 0)
  lines <- lapply(breaks, function(i) c(substr(label, 1L, i), substr(label, i + 1L, nchar(label))))
  widest <- vapply(lines, function(two) max(msp_width_pt(two, 7)), 0)
  paste(lines[[which.min(widest)]], collapse = "\n")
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
# White or black, whichever has the higher contrast (WCAG) on the colour under it: the rule Figure 7F uses for the
# zone written on its wedges and this panel's own heat cells use for their numbers.
gls_ink <- function(fill) {
  channel <- grDevices::col2rgb(fill)[, 1L] / 255
  linear <- ifelse(channel <= .04045, channel / 12.92, ((channel + .055) / 1.055)^2.4)
  luminance <- sum(c(.2126, .7152, .0722) * linear)
  if (1.05 / (luminance + .05) > (luminance + .05) / .05) "white" else "black"
}

# The sex symbol as plain coordinates in millimetres, so that it can stand in a panel drawn in millimetres rather
# than on a page: the circle and the strokes of msp_page_sex(), which draws the same glyph on a page, at the same
# 7.5 pt and with y turned over because this panel's y runs upwards. The glyph is centred on its own ink box, not
# on the ring, so the female's tail and the male's arrow do not push it off the line it stands on.
GLS_SEX_PT <- 7.5
GLS_SEX_GAP_MM <- 1
gls_sex_strokes <- function(sex) {
  female <- sex == "female"
  circle <- seq(0, 2 * pi, length.out = 65L)
  radius <- if (female) 1.92 else 1.985
  strokes <- if (female) list(x = c(0, 0, -1.9, 1.9), y = c(1.92, 5.5, 3.69, 3.69), id = c(1L, 1L, 2L, 2L)) else
    list(x = c(.79, 2.35, -.08, 2.35, 3.01), y = c(-1.83, -5.3, -4.11, -5.3, -2.67), id = c(1L, 1L, 2L, 2L, 2L))
  rbind(data.frame(x = radius * cos(circle), y = -radius * sin(circle), id = 0L),
    data.frame(x = strokes$x, y = -strokes$y, id = strokes$id))
}
# Half the width of the widest symbol, in millimetres, so that one can be set a known distance clear of a cartoon.
gls_sex_half_mm <- function() {
  max(vapply(c("female", "male"), function(sex) diff(range(gls_sex_strokes(sex)$x)), 0)) / 2 * 25.4 / 72
}
gls_sex_symbol <- function(sex, x, y, block, colour) {
  marks <- gls_sex_strokes(sex)
  pt <- 25.4 / 72
  marks$x <- (marks$x - mean(range(marks$x))) * pt + x
  marks$y <- (marks$y - mean(range(marks$y))) * pt + y
  data.frame(x = marks$x, y = marks$y, piece = paste(block, marks$id), block = block, colour = colour)
}

gls_panel_links <- function(shown, width = GLS_LINKS_PAGE[["width"]], height = GLS_LINKS_PAGE[["height"]]) {
  content <- 48.5; step <- 4.15; colours <- gls_colours()
  sd <- 40.4; wd <- 45.7; cell_width <- 5.2
  # label_end is where a gene label ends in its block: .8 mm in, its italic name, and geom_label's two margins.
  networks <- unique(shown[c("context", "kind", "gene")])
  # The widest line of a label, in millimetres; a wrapped name carries a newline, so its lines are measured apart.
  mm <- function(label, face = "plain")
    max(vapply(strsplit(label, "\n", fixed = TRUE), function(lines) msp_width_pt(lines, 7, face), 0)) * 25.4 / 72
  networks$label_end <- .8 + vapply(networks$gene, mm, 0, face = "italic") + 2 * .8
  networks$least <- pmax(14.9, networks$label_end + 2.3)
  room <- sd - cell_width / 2 - .6
  # A lipid name that will not fit between its network's names column and its SD cell is set on two lines, in the way
  # Figure 6D already sets Cer(18:0; / O3/23:0). That is what pays for the wider gaps between the blocks (James,
  # 28 December 2026: "make the four columns slightly further apart from eachother, make the text in the grey/black
  # boxes smaller if necessary"): the boxes cannot get smaller, because their 7 pt type is the floor the whole paper
  # keeps, so the one over-long name in each of three blocks is wrapped instead and the block stops being widened to
  # hold it. Only the names that do not fit are wrapped: a second line costs vertical room, which a 4.15 mm row has
  # barely any of, so it is spent where it buys a narrower block and nowhere else.
  budget <- stats::setNames(room - networks$least, paste(networks$context, networks$kind))
  shown$lipid_label <- mapply(function(label, key) if (mm(label) <= budget[[key]]) label else gls_wrap_name(label),
    shown$lipid_label, paste(shown$context, shown$kind))
  networks$name_width <- mapply(function(context, kind) mm(shown$lipid_label[shown$context == context & shown$kind == kind]),
    networks$context, networks$kind)
  extra <- vapply(gls_blocks$context, function(b) max(0, (networks$least + networks$name_width)[networks$context == b] - room), 0)
  networks$name_at <- ifelse(networks$least > 14.9,
    pmin(networks$label_end + 4.5, room + extra[networks$context] - networks$name_width), 14.9)
  gap <- (width - 4 * content - sum(extra)) / 3
  # The four columns stood 0.97 mm apart before 28 December 2026, which is 2.75 pt on the page and reads as no gap at
  # all. Wrapping the three names that were widening their blocks takes every extra to zero, so the four blocks are
  # the same width and the pitch is even, and the 0.35 mm taken off each cell pays for the rest.
  stopifnot("The blocks of Figure 7M stand too close together" = gap >= 3,
    "The blocks of Figure 7M are no longer of one width, so their pitch is uneven" = max(extra) == 0)
  lefts <- stats::setNames(cumsum(c(0, (content + extra + gap)[-4L])), gls_blocks$context)
  # The two blocks stood 6 mm apart until 28 December 2026. A wrapped name is about 3.7 mm of ink against a 4.15 mm
  # row, so the bottom row of the lower block reached the foot of the page once the long names were set on two
  # lines; the blocks are 4.5 mm apart now, which lifts that row clear and takes nothing from either heading.
  tops <- c(stable = height - 12, sensitive = height - 12 - gls_max_links * step - 4.5)
  # Ink of a name on two lines at 7 pt and lineheight 0.78: ascender of the first line to descender of the second.
  wrapped_height <- (.78 * 7 + .72 * 7) * 25.4 / 72
  stopifnot("A wrapped lipid name of Figure 7M runs off the foot of its page" =
    tops[["sensitive"]] - (gls_max_links - 1) * step - wrapped_height / 2 > .5)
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
    "The triangle and number of Figure 7M are wider than their cell" = 2 * half + space + digits < cell_width,
    "A lipid name of Figure 7M runs into its SD cell" = all(d$name_at + d$name_width < d$sd - cell_width / 2 - .5))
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
  # The size is MSP_COLUMN_SLICE_MM, the one slice Figure 7F now draws too; 7M's own 13.7 x 3.6 mm became that
  # constant on 28 December 2026 and is unchanged by it.
  wedge <- c(MSP_COLUMN_SLICE_MM, base = height - 5.4)
  centres <- unname(lefts) + (content + extra) / 2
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
  # THE COLUMN IS NAMED IN TWO PIECES, 28 December 2026. James first asked for "F PC, F PP, M PC, M PP" beside
  # each cartoon and then overrode it: "i want PC or PP written inside the coloured region exactly as in [7F].
  # and then a male or female symbol to the left (PC) or right (PP) in the same colour as the lobule".
  #   THE ZONE goes INSIDE its own coloured region, exactly as Figure 7F writes PC, PP and PC+PP on its wedges,
  #     including 7F's ink rule: the name takes whichever of white and black has the higher contrast on the
  #     colour under it (WCAG), so it is white on the two pericentral tones and black on the two periportal
  #     ones. Only the coloured zone is named; the grey one is the zone this column is not about.
  #   THE SEX stands OUTSIDE the slice, in the lobule's own colour, at the end of the zone its block is about:
  #     the slice is drawn towards the right with the central vein at the left, so left is the pericentral end
  #     and right the periportal one. It is drawn in strokes rather than set as a character, for the reason
  #     msp_page_sex() gives: cairo rotates a lone symbol glyph on some panels.
  # Both are asserted below - the name against the slanted ends of its own region, with 7F's guard ported over,
  # and the symbol against the column it stands in.
  zone_names <- do.call(rbind, lapply(seq_len(nrow(gls_blocks)), function(b) {
    drawn <- if (gls_blocks$zone[b] == "Pericentral") "PC" else "PP"
    colour <- unname(colours[gls_blocks$context[b]])
    outline <- msp_lobule_wedge_zones(centres[b] - wedge[["length"]] / 2, 0, wedge[["length"]],
      wedge[["width"]], towards = "right", long_side = "bottom", zones = drawn)
    fit <- msp_wedge_label_fit(outline, wedge[["width"]], drawn, 7, unit_pt = 72 / 25.4, depth = -1)
    stopifnot("A zone name of Figure 7M runs over the edge of its cartoon" = all(fit$clear > 1))
    # The baseline sits .358 of the type size below the middle of the slice, as Figure 7F sets the same name,
    # so the capitals and not the text box are centred across it.
    data.frame(x = fit$centre, y = wedge[["base"]] + wedge[["width"]] / 2 - .358 * 7 * 25.4 / 72,
      label = drawn, colour = gls_ink(colour))
  }))
  sexes <- do.call(rbind, lapply(seq_len(nrow(gls_blocks)), function(b) {
    left <- gls_blocks$zone[b] == "Pericentral"
    at <- centres[b] + (if (left) -1 else 1) * (wedge[["length"]] / 2 + GLS_SEX_GAP_MM + gls_sex_half_mm())
    gls_sex_symbol(if (gls_blocks$male[b]) "male" else "female", at,
      wedge[["base"]] + wedge[["width"]] / 2, b, unname(colours[gls_blocks$context[b]]))
  }))
  stopifnot("A lobule slice of Figure 7M runs outside the column it names" =
      all(centres - wedge[["length"]] / 2 >= unname(lefts) & centres + wedge[["length"]] / 2 <= unname(lefts) + content + extra) &&
      all(tapply(sexes$x, sexes$block, min) >= unname(lefts)) &&
      all(tapply(sexes$x, sexes$block, max) <= unname(lefts) + content + extra),
    "A lobule slice of Figure 7M runs into the row heading under it" = wedge[["base"]] > max(heads$y) + 1.3,
    "A lobule slice of Figure 7M runs off the top of the page" = wedge[["base"]] + wedge[["width"]] <= height,
    "A sex symbol of Figure 7M stands on the slice it names" =
      all(abs(sexes$x - centres[sexes$block]) > wedge[["length"]] / 2),
    "A sex symbol of Figure 7M runs off the top or the foot of its band" =
      min(sexes$y) > max(heads$y) + 1.3 && max(sexes$y) <= height)
  stopifnot("A lobule slice of Figure 7M would paint its periportal zone over its pericentral one" =
      all(wedges$part[wedges$zone == "PP"] %% 2L == 1L),
    "A lobule slice of Figure 7M is not two-toned" =
      all(tapply(wedges$fill, wedges$part, function(f) length(unique(f))) == 1L) &&
      length(unique(wedges$fill)) == 5L)
  text <- function(...) ggplot2::geom_text(..., size.unit = "pt", family = manuscript_panel_font)
  ggplot2::ggplot() +
    ggplot2::geom_segment(data = d, ggplot2::aes(fan, hub, xend = name_at - .5, yend = y, linetype = direction), colour = d$colour, linewidth = .35) +
    ggplot2::geom_tile(data = cells, ggplot2::aes(x, y, fill = abs(r)), width = cell_width, height = step - .25) +
    text(data = cells, ggplot2::aes(text_x, y, label = text), colour = cells$ink, size = 7) +
    ggplot2::geom_polygon(data = marks, ggplot2::aes(x, y, group = id), fill = marks$ink) +
    text(data = d, ggplot2::aes(name_at, y, label = lipid_label), hjust = 0, size = 7, lineheight = .78) +
    ggplot2::geom_label(data = hubs, ggplot2::aes(left + .8, hub, label = gene), colour = "white", hjust = 0, fill = hubs$colour, border.colour = "black", fontface = "italic", size = 7, size.unit = "pt",
      family = manuscript_panel_font, linewidth = .2, label.r = grid::unit(1.6, "mm"), label.padding = grid::unit(.8, "mm")) +
    ggplot2::geom_polygon(data = wedges, ggplot2::aes(x, y, group = part), fill = wedges$fill) +
    text(data = zone_names, ggplot2::aes(x, y, label = label), colour = zone_names$colour, size = 7, vjust = 0) +
    ggplot2::geom_path(data = sexes, ggplot2::aes(x, y, group = piece), colour = sexes$colour,
      linewidth = msp_linewidth(.5), lineend = "square", linejoin = "mitre") +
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
    ggplot2::labs(x = "Agreement with the FCG cohort<br>(*r* of correlations)", y = NULL) + msp_theme(7) + msp_markdown_titles("x") +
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
