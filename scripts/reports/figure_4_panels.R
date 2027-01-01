# Vector panels of main Figure 4: A (Xenium scatter), D and H (the two cartoons), E (MALDI-MSI scatter) and
# I (sorted hepatocytes against MALDI-MSI). Run from the repository root, one panel a call:
#
#   Rscript scripts/reports/figure_4_panels.R <A|D|E|H|I> [plot height in pt] [--output=DIR]
#
# Each call writes <output>/Figure4<letter>.pdf and <output>/geometry/Figure4<letter>.csv, the measurements
# scripts/reports/figure_4_page.py needs to place the panel (figure_4_helpers.R). A, E and I share one plot size:
# E and I are drawn "like" A, so A must be drawn first (run.sh of the figure does that). Nothing is typed in that
# the repository can compute: every value, name and limit comes from repository data, and the checks below stop
# the panel rather than let a changed input drift past a label.
#
# The layout is James's, the numbers the repository's, as the rest of the revision: see
# docs/handoffs/2026-12-18_revision_panels_first_submission_style.md.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
arg <- commandArgs(TRUE)
OUTPUT <- sub("^--output=", "", grep("^--output=", arg, value = TRUE))
GEOMETRY <- c(sub("^--geometry=", "", grep("^--geometry=", arg, value = TRUE)), "")[1L]
if (!length(OUTPUT)) OUTPUT <- "results/figure_panels/Figure4"
arg <- arg[!grepl("^--", arg)]; job <- arg[1L]; HEIGHT <- as.numeric(arg[2L])
stopifnot("Figure 4 draws panels A, D, E, H and I here" = job %in% c("A", "D", "E", "H", "I"))
source("scripts/config/analysis_release.R"); source("scripts/config/plotting_themes.R")
suppressPackageStartupMessages(source("scripts/core/data_loading.R")); source("scripts/core/lipid_classes.R")
source("scripts/reports/manuscript_panel_io.R")
for (f in c("common", "lipids", "expression", "networks")) source(sprintf("scripts/reports/saved_panels_%s.R", f))
dir.create(OUTPUT, showWarnings = FALSE, recursive = TRUE)
SOURCE_DATA <- file.path(analysis_current(), "04_pericentral_and_periportal_hepatocyte_bias")

save_page <- function(page, w, h, axis, geometry = list()) {
  manuscript_panel_graphics(page, file.path(OUTPUT, paste0("Figure4", job)), msp_page_mm(w), msp_page_mm(h), "transparent")
  fig4_write_geometry(GEOMETRY, job, c(list(axis_pt = axis), geometry))
}
# A ggplot whose plotting area is HEIGHT high, on a page w wide, or with the plotting area of the panel `like`.
save_plot <- function(p, w, like = NULL) {
  p <- p + ggplot2::theme(plot.margin = ggplot2::margin(2, 2, 2, 2))
  ref <- if (is.null(like)) NULL else fig4_read_geometry(GEOMETRY, like)
  if (!is.null(like)) w <- w + ref[["plot_width_pt"]] - msp_panel_rect_pt(p, w, 300)$width
  r <- msp_panel_rect_pt(p, w, 300)
  h <- if (is.null(like)) ceiling(HEIGHT + 300 - r$height) else ref[["plot_height_pt"]] + 300 - r$height
  r <- msp_panel_rect_pt(p, w, h)
  save_page(msp_page(w, h, list(), p, c(0, 0, w, h)), w, h, r$top + r$height,
            list(plot_left_pt = r$left, plot_top_pt = r$top, plot_width_pt = r$width, plot_height_pt = r$height))
  cat(job, "page", w, h, "plot", unlist(r[c("left", "top", "width", "height")]), "\n")
}
swap <- function(code, from, to) { stopifnot(sum(grepl(from, code, fixed = TRUE)) == 1L); sub(from, to, code, fixed = TRUE) }

if (job == "A") {                                   # Xenium scatter: msp_xenium() of the repository with other names: two a quadrant and Aox3, the examples of B and C in bold
  code <- deparse(msp_xenium, width.cutoff = 500L)
  at <- grep("msp_panel(msp_page(page_width", code, fixed = TRUE); stopifnot(length(at) == 1L)
  code <- c(code[seq_len(at - 1L)], "list(plot = p, data = d)", "}"); f <- eval(parse(text = code))
  ix <- jsonlite::fromJSON("docs/manuscript_index.json", simplifyVector = FALSE)
  sec <- stats::setNames(vapply(ix$sections, `[[`, "", "folder"), vapply(ix$sections, `[[`, "", "id"))
  x <- f("4A", msp_readers(), msp_file_paths(analysis_current(), sec)); stopifnot("Up is not female-biased" = all(x$data$sex_logfc[grepl("^Ovaries", x$data$category)] > 0)); x$plot$coordinates$clip <- "off"
  # Gls2 (C) is a cell type marker of the Xenium panel, not one of the 81 sex-biased genes plotted here, so it has no point. Each quadrant: its example, then its strongest genes, two names in all; Aox3 (male, neither zone) in addition.
  kind <- unname(vapply(x$plot$layers, function(l) class(l$geom)[1L], "")); stopifnot(identical(kind, c("GeomVline", "GeomHline", "GeomPoint", "GeomSegment", "GeomText", "GeomSegment", "GeomText", "GeomText"))); x$plot$layers <- x$plot$layers[c(1:3, 8)]
  pts <- data.frame(label = x$data$gene, x = x$data$zonation_logfc, y = x$data$sex_logfc, category = x$data$category, total = abs(x$data$zonation_logfc) + abs(x$data$sex_logfc))
  EXAMPLES <- c("Cyp2c38", "C9", "Aox3"); OTHERS <- unlist(lapply(c("Ovaries PC", "Ovaries PP", "Testes PC", "Testes PP"), function(k) { z <- pts[pts$category == k, ]; z <- z$label[order(-z$total)]; utils::head(setdiff(z, EXAMPLES), 2L - sum(z %in% EXAMPLES)) })); print(OTHERS); stopifnot(!anyDuplicated(c(EXAMPLES, OTHERS)))
  n <- pts[match(c(EXAMPLES, OTHERS), pts$label), ]; n$face <- ifelse(n$label %in% EXAMPLES, "bold.italic", "italic"); print(n)
  LIM <- 1.15 * c(max(abs(pts$x)), max(abs(pts$y)))      # white space for the names: 15% beyond the outermost gene; E likewise
  print(x$plot$coordinates$limits); x$plot <- x$plot + ggplot2::coord_cartesian(xlim = c(-1, 1) * LIM[1L], ylim = c(-1, 1) * LIM[2L], clip = "off")
  spots <- fig4_place_labels(pts, n, LIM, c(.5, .5))
  x$plot <- x$plot + msp_placed_labels(n[names(n) != "face"], spots, "label", "x", "y", c(msp_zonal_colours, `Testes only` = "black"), gap = .06, size = 7)
  save_plot(x$plot + msp_y_end_symbols("female", "male", 18.5), 177)
}
if (job == "E") {                                   # MALDI-MSI scatter of the first submission (its panel H), 6-core dataset
  source("scripts/core/maldi_msi/maldi_msi_analysis.R")
  d <- expt4_statistics(maldi_read("expt4/core_zone_means.csv"), maldi_read("expt4/samples.csv"), maldi_read("expt4/notebook_results_fish.csv"), "fish_zone")
  # Named: two a quadrant, the lipids of F and G in bold, and the two PIs of G: beyond both thresholds, same zonation in all six mice, isotope share within the limit, no stronger lipid of the same mass (figure_4_lipid_search.R).
  MALDI_FIG4 <- FIG4_LIPIDS[c(5L, 1L, 3L, 4L, 2L), c("lipid", "maldi", "mz")]; names(MALDI_FIG4)[2L] <- "expt4_id"
  stopifnot("An imaged ion has another m/z" = all(abs(d$mz[match(MALDI_FIG4$expt4_id, d$id)] - MALDI_FIG4$mz) < .003))
  f <- as.matrix(d[paste0("log2_pc_vs_pp_core0", c(1, 3, 5))]); m <- as.matrix(d[paste0("log2_pc_vs_pp_core0", c(2, 4, 6))]); i <- match(MALDI_FIG4$expt4_id, d$id)
  stopifnot("SM or CerP 40:1;O2 is not pericentral in every male, or not male-biased" = all(m[i[1:2], ] > MALDI_ZONE_THRESHOLD & d$sex_log2fc_combined[i[1:2]] < -MALDI_SEX_THRESHOLD),
    "PI 36:2 or PI 34:2 is not pericentral in every female and periportal in every male" = all(f[i[3:4], ] > 0 & m[i[3:4], ] < 0),
    "PE 38:6 is not periportal in every mouse, or not female-biased" = all(c(f[i[5L], ], m[i[5L], ]) < 0) & d$category[i[5L]] == "Female periportal")
  LIMIT <- c(.85, 1.85); stopifnot(all(abs(d$zonation_log2fc_combined[!d$flagged]) < LIMIT[1L]), all(abs(d$sex_log2fc_combined[!d$flagged]) < LIMIT[2L]))
  OTHERS <- data.frame(label = c("PI 38:4", "PS 38:4", "SM 34:1;O2", "PS 38:6"), id = c("3849", "3780", "3640", "3776")); o <- fig4_isotope_overlap(); at <- match(c(OTHERS$id, "3723"), o$id)
  rivals <- utils::read.csv(file.path(SOURCE_DATA, "sorted_fractions/source_data/Figure4E_lipid_search.csv"), colClasses = c(id = "character")); stopifnot("A stronger lipid of the same mass" = all(rivals$rival_ratio[match(paste(c(OTHERS$id, "3723"), c(OTHERS$label, "PE 38:6")), paste(rivals$id, rivals$sum))] < 1))
  stopifnot("A named lipid of E fails a check" = all(o$m2_share[at] <= FIG4_ISOTOPE_LIMIT & o$m1_max[at] <= FIG4_ISOTOPE_LIMIT & o$flagged[at] == "FALSE" & o$same_sign_six[at] == "True" & abs(o$ppm[at]) <= 5 & grepl("^(Female|Male) peri", o$category[at])))
  # Format of A: its label function, corner labels, axis labels one digit wide, symbols at the same distance, plot of the same size.
  maldi_scatter_labels <- function(labels, main_figure) list(msp_zone_corner_labels(), ggplot2::coord_cartesian(xlim = c(-1, 1) * LIMIT[1L], ylim = c(-1, 1) * LIMIT[2L], clip = "off"))
  shown <- d[d$category != "Excluded (QC flag)", ]; pts <- data.frame(id = shown$id, x = -shown$zonation_log2fc_combined, y = shown$sex_log2fc_combined, category = as.character(shown$category))
  n <- pts[match(c(MALDI_FIG4$expt4_id, OTHERS$id), pts$id), ]; n$label <- c(MALDI_FIG4$lipid, OTHERS$label); n$face <- rep(c("bold", "plain"), c(5L, nrow(OTHERS))); print(n)
  colours <- ifelse(grepl("only|Not", names(MALDI_ZONE_SEX_COLOURS)), "black", MALDI_ZONE_SEX_COLOURS); names(colours) <- names(MALDI_ZONE_SEX_COLOURS)
  names_of_e <- msp_placed_labels(n[names(n) != "face"], fig4_place_labels(pts, n, LIMIT, c(MALDI_ZONE_THRESHOLD, MALDI_SEX_THRESHOLD)), "label", "x", "y", colours, gap = .01, size = 7)
  up <- d$sex_log2fc_combined > .2; stopifnot("The upper half is not female-biased" = all(d$log2fc_female_vs_male_pericentral[up] + d$log2fc_female_vs_male_periportal[up] > 0))
  save_plot(maldi_scatter(d, "", MALDI_FIG4$expt4_id, main_figure = TRUE) + names_of_e + ggplot2::scale_y_continuous(breaks = seq(-1.5, 1.5, .5), labels = msp_sparse_labels(c(-1, 0, 1))) + msp_y_end_symbols("female", "male", 18.5), 158, like = "A")
}
if (job %in% c("D", "H")) {
  setwd <- function(...) invisible(NULL)            # the sourced file sets the folder from --file=, which here is this script
  source("scripts/reports/spatial_lipidomics_design_schematic.R")    # both cartoons' parts; draws nothing when sourced
  tx <- function(s, x, y, h = .5) msp_page_text(s, x, y, size = 7, hjust = h)
  arr <- function(x, y) msp_page_arrow(x, y, line = SSD_ARROW_PT, head = SSD_HEAD_PT, half = SSD_HALF_PT)
}
if (job == "D") {                                   # the spatial-lipidomics cartoon of the first submission (its panel F), with the slide of six cores
  PW <- 128; PH <- 41; s <- fig5f_sections(); L <- 1; WIDE <- 9.3; TOP <- 12; HIGH <- 25;      # icons and slide at 81% of the previous version, arrows 10 pt, type 7 pt
  body <- TOP + .28 * HIGH; r <- L + WIDE; b <- TOP + HIGH; mid <- 24.5
  band <- function(a, z, col) grid::rectGrob(msp_x(L), msp_y(a), grid::unit(WIDE, "bigpts"), grid::unit(z - a, "bigpts"), just = c("left", "top"), gp = grid::gpar(fill = col, col = NA))
  cores <- do.call(c, lapply(c("female", "male"), function(x) { z <- s[s$sex == x, ]; stopifnot(nrow(z) == 3L)
    lapply(1:3, function(i) ssd_disc(L + c(female = 2.75, male = 6.55)[[x]], body + 3.4 + (i - 1) * 5.6, 1.54, z$colour[i])) }))
  g <- c(list(band(TOP, body, FIG5F_SLIDE_FROST), band(body, b, FIG5F_SLIDE_BODY), msp_page_line(c(L, r, r, L, L), c(TOP, TOP, b, b, TOP), .4, FIG5F_SLIDE_EDGE)), cores,
    list(arr(c(13.5, 23.5), c(mid, mid)), arr(c(46.5, 56.5), c(mid, mid)), arr(c(81.5, 91.5), c(mid, mid)),
      tx("lipids", 35, 7), tx("zonation", 69, 7), tx("PP lipids", 95, 22.6, 0), tx("PC lipids", 95, 31.4, 0)))
  stopifnot("A label of the cartoon runs off its page" = 95 + max(msp_width_pt("PP lipids", size = 7)) < PW)
  save_page(Reduce(`+`, list(msp_picture_pt(FIG5F_PICTURES$file[1L], 27.95, 12, 14.1, 25), msp_picture_pt(FIG5F_PICTURES$file[2L], 61.75, 16.75, 14.5, 15.5)), msp_page(PW, PH, g)), PW, PH, PH, list(arrow_row_pt = mid))
}
if (job == "H") {                                   # spatial sorting, read from top to bottom; icons and arrows on the scale of D (tube as wide as its instruments)
  invisible(sorting_design_cohort()); PW <- 66; PH <- 124; mid <- 38; K <- .6; TUBE <- 44; SSD_BEAD_PT <- .65
  X <- function(x) mid + (x - 62) * K; Y <- function(y) TUBE + (y - 72) * K     # the tube's own coordinates to the page
  hep <- function(x, y, r, nuc = TRUE) ssd_hepatocyte(x, y, r, "PP", nucleus = nuc, fill = SSD_CELL_FILL)
  tube <- c(tube_left = X(47), tube_right = X(77), tube_top = Y(72), tube_shoulder = Y(94), magnet_x = X(86), magnet_y = Y(90), magnet_outer = 10.5 * K, magnet_inner = 6 * K, magnet_arm = 4 * K)
  free <- data.frame(x = c(53.5, 52.5, 54, 59), y = c(78, 86.5, 95, 102.5)); bound <- data.frame(x = c(71.2, 71.2, 70), y = c(78, 86.5, 95.5))
  inside <- function(d, r) with(d, all(ifelse(y > 94, sqrt((x - 62)^2 + (y - 94)^2), abs(x - 62)) + r < 15)); stopifnot("A drawn cell leaves the tube" = inside(free, 3.6), "A bound cell leaves the tube" = inside(bound, 3.8))
  cell <- function(d, beads) do.call(c, lapply(seq_len(nrow(d)), function(i) ssd_cell(X(d$x[i]), Y(d$y[i]), 3.6 * K, "PP", beads = beads, nucleus = FALSE, fill = SSD_CELL_FILL)))
  ab <- ssd_antibody(c(cell_x = mid + 9.5, cell_y = 34.5, cell_r = 4.1, stem = 3, arm = 2.3, spread = 40, bead_at = 5.6, bead_r = 1.6))
  fraction <- function(x, y, z, beads) c(hep(x, y, 7.5, FALSE), list(ssd_centred_text(z, x, y, 7, "white")),
    if (beads) lapply((0:5) * pi / 3, function(q) ssd_disc(x + 7.5 * cos(q), y - 7.5 * sin(q), 1.3, SSD_BEAD_COLOUR)))
  g <- c(list(tx("Hepatocytes", mid, 7), arr(c(mid, mid), c(26, 41)), tx("anti-E-", mid - 4, 32, 1), tx("cadherin", mid - 4, 39.5, 1)), hep(mid + 9.5, 34.5, 4.1), ab$grobs,
    list(ssd_tube(tube)), ssd_magnet(tube)$grobs, cell(free, 0L), cell(bound, 3L),
    list(arr(mid + c(-4, -9), c(69, 77)), arr(mid + c(4, 9), c(69, 77))), fraction(mid - 12, 86, "PC", FALSE), fraction(mid + 12, 86, "PP", TRUE),
    list(arr(mid + c(-9, -4), c(95.5, 103.5)), arr(mid + c(9, 4), c(95.5, 103.5)), tx("Lipidomics", mid, 112), tx("RNA-seq", mid, 120.5)))
  page <- Reduce(`+`, lapply(1:3, function(i) msp_picture_pt(file.path("support/artwork/instruments", SSD_ISOLATION$file), mid - 10.4 + SSD_ISOLATION$dx[i] * .83,
    9.5 + SSD_ISOLATION$dy[i] * .83, SSD_ISOLATION$width * .8, SSD_ISOLATION$height * .8)), msp_page(PW, PH, g))
  save_page(page, PW, PH, PH, list(arrow_column_pt = mid))     # the vertical arrow, for the 0.72 pt grid
}
if (job == "I") {                                   # sorted hepatocytes against MALDI-MSI, mean of the two sexes, in the format of A and E: PC left, PP right
  for (f in list.files("scripts/reports", "^cohort_panels_sorted.*R$", full.names = TRUE)) source(f)
  p <- file.path(SOURCE_DATA, "sorted_fractions/source_data/FigureS15F_sorted_maldi_ions.csv"); stopifnot(file.exists(p))
  d <- sorted_maldi_zonation(p); rho <- sorted_maldi_zonation_rho(d); stopifnot(nrow(d) == SORTED_MALDI_ZONATION_N, all(abs(rho$spearman_rho - SORTED_MALDI_ZONATION_RHO) < .005))
  d$x <- -d$sorted_zonation; d$y <- -d$maldi_zonation; LIM <- c(FIG5G_LIMITS$x[2L], FIG5G_LIMITS$y[2L])     # log2 PP / PC, as in A and E
  d$category <- ifelse(d$x < -FIG5G_THRESHOLD & d$y < -FIG5G_THRESHOLD, "PC", ifelse(d$x > FIG5G_THRESHOLD & d$y > FIG5G_THRESHOLD, "PP", "Other")); print(table(d$category))
  GREYS <- c(Other = "grey80", PC = "grey20", PP = "grey50"); d <- d[order(match(d$category, names(GREYS))), ]
  # Named: two in the corner of each zone and the two PIs; the lipids of J and K in bold.
  id <- c("SM 40:1;O2" = "3735", "PI 36:2" = "3827", "PI 34:2" = "3801", "PE 38:6" = "3723", "PS 38:4" = "3780", "FA 16:1" = "2897"); n <- d[match(id, as.character(d$maldi_id)), c("x", "y", "category")]
  n$label <- names(id); n$face <- rep(c("bold", "plain"), c(4L, 2L)); o <- fig4_isotope_overlap(); at <- match(id[4:6], o$id); print(n)
  stopifnot("A named lipid of I fails a check" = all(n$category[4:6] != "Other") & all(o$m2_share[at] <= FIG4_ISOTOPE_LIMIT & o$flagged[at] == "FALSE"))
  utils::write.csv(d[c("species", "maldi_id", "x", "y", "category")], file.path(SOURCE_DATA, "sorted_fractions/source_data/Figure4I_points.csv"), row.names = FALSE)
  spots <- fig4_place_labels(d, n, LIM, rep(FIG5G_THRESHOLD, 2L), c("bl", "tr"))
  corner <- function(name, x, y, h, v) ggplot2::annotate("text", x = x, y = y, label = name, hjust = h, vjust = v, colour = GREYS[[name]], size = 7, size.unit = "pt", family = manuscript_panel_font)   # places of msp_zone_corner_labels()
  plot <- ggplot2::ggplot(d, ggplot2::aes(x, y, colour = category)) +
    ggplot2::geom_vline(xintercept = c(-1, 1) * FIG5G_THRESHOLD, linetype = "dashed", colour = "grey32", linewidth = .24) +
    ggplot2::geom_hline(yintercept = c(-1, 1) * FIG5G_THRESHOLD, linetype = "dashed", colour = "grey32", linewidth = .24) +
    ggplot2::geom_point(size = 1.05) + msp_placed_labels(n[names(n) != "face"], spots, "label", "x", "y", c(GREYS[c("PC", "PP")], Other = "black"), gap = .01, size = 7) +
    corner("PC", -Inf, -Inf, -.45, -.7) + corner("PP", Inf, Inf, 1.45, 1.5) + ggplot2::scale_colour_manual(values = GREYS, guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(-.5, .5, .25), labels = msp_sparse_labels(c(-.5, 0, .5))) + ggplot2::scale_y_continuous(breaks = seq(-.4, .4, .2), labels = msp_sparse_labels(c(-.4, 0, .4))) +
    ggplot2::coord_cartesian(xlim = c(-1, 1) * LIM[1L], ylim = c(-1, 1) * LIM[2L]) +
    ggplot2::labs(x = msp_axis_title("Sorted hepatocytes", "zonation bias (logFC)", second_line = TRUE), y = msp_axis_title("MALDI-MSI", "zonation bias (logFC)", second_line = TRUE)) + msp_theme() +
    ggplot2::theme(axis.title.x = ggtext::element_markdown(halign = .5, lineheight = 1.05), axis.title.y = ggtext::element_markdown(halign = .5, lineheight = 1.05, angle = 90))
  save_plot(plot, 158, like = "A")
}
