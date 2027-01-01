# Shared pieces of Figure 4 (1 January 2027): the sex symbols at the ends of a y axis, the automatic placing of the
# point names of 4A, 4E and 4I, the geometry each panel hands to the page script, and the isotope rule that decides
# which lipids may be named. Sourced by manuscript_panel_io.R; used by figure_4_panels.R, figure_4_jk_panels.R and
# figure_4_image_panels.py (which reads the geometry files). Nothing here draws by itself.

# --- Sex symbols at the two ends of a y axis (the brief of 31 December 2026) -------------------------------------
# top, bottom: "male" or "female". `left` is the distance of their middle from the axis line in points. Same drawing
# and size (9.5 pt) as the symbols written in type, so one symbol size serves every figure.
msp_y_end_symbols <- function(top, bottom, left, size = MSP_INLINE_SEX_PT) {
  # Extents of the glyphs of msp_inline_symbol() in units of 2,048 to the em: lowest and highest point.
  low <- c(male = -262, female = -439); high <- c(male = 1500, female = 1507)
  one <- function(sex, at_top) {
    y <- if (at_top) grid::unit(1, "npc") - grid::unit(high[[sex]] / 2048 * size, "bigpts") else
      grid::unit(-low[[sex]] / 2048 * size, "bigpts")
    symbol <- msp_inline_symbol(sex, 0, 0, MSP_SEX_COLORS[[sex]], size)
    ggplot2::annotation_custom(grid::grobTree(grid::grobTree(symbol, vp = grid::viewport(x = grid::unit(-left - 768 / 2048 * size, "bigpts"), y = y,
      width = grid::unit(1, "bigpts"), height = grid::unit(1, "bigpts"), just = c("left", "bottom"), clip = "off"))))
  }
  # Two trees: annotation_custom() replaces the viewport of the outer one.
  stopifnot(setequal(c(top, bottom), c("male", "female")))
  list(one(top, TRUE), one(bottom, FALSE))
}

# --- Geometry a Figure 4 panel hands to the page --------------------------------------------------------------
# One small CSV a panel, written beside the panels and read by scripts/reports/figure_4_page.py, which needs more
# about a panel than its page size: where its x axis or the foot of its lower images lies, where its plotting area
# sits, how far its images reach (for the caption rule under 4B, 4C, 4F and 4G), and the level or column of a
# connector arrow that has to stand on the page grid. Keys not measured for a panel are simply absent.
FIG4_GEOMETRY_KEYS <- c("axis_pt", "plot_left_pt", "plot_top_pt", "plot_width_pt", "plot_height_pt",
                        "span_left_pt", "span_right_pt", "arrow_row_pt", "arrow_column_pt")
# The panel shelf holds panels and nothing else, so these live with the figure's other source data.
FIG4_GEOMETRY_DIR <- "04_pericentral_and_periportal_hepatocyte_bias/figure_script_source_data/figure4_geometry"
fig4_geometry_dir <- function(override = "") if (nzchar(override)) override else file.path(analysis_current(), FIG4_GEOMETRY_DIR)
fig4_geometry_file <- function(where, panel) file.path(fig4_geometry_dir(where), paste0("Figure4", panel, ".csv"))
fig4_write_geometry <- function(where, panel, values) {
  stopifnot("A Figure 4 geometry key is not one of the keys the page reads" = all(names(values) %in% FIG4_GEOMETRY_KEYS))
  dir.create(fig4_geometry_dir(where), showWarnings = FALSE, recursive = TRUE)
  utils::write.csv(data.frame(key = names(values), value = format(unlist(values), digits = 15)),
                   fig4_geometry_file(where, panel), row.names = FALSE, quote = FALSE)
}
fig4_read_geometry <- function(where, panel) {
  g <- utils::read.csv(fig4_geometry_file(where, panel)); stats::setNames(as.numeric(g$value), g$key)
}

# --- The isotope rule for a named lipid -------------------------------------------------------------------------
# An ion 2 Da above a stronger one carries part of that ion's M+2 isotope peak into the same 20 mDa window, so a
# fraction of its signal is not its own. scripts/core/maldi_msi/maldi_isotope_overlap.py estimates that fraction
# for every ion; a lipid whose estimated share is above this limit is not named in 4E or 4I. Points are neither
# corrected nor removed: the limit decides labels only.
FIG4_ISOTOPE_LIMIT <- .25
FIG4_ISOTOPE_FILE <- "04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/source_data/Figure4E_isotope_overlap.csv"
fig4_isotope_overlap <- function() utils::read.csv(file.path(analysis_current(), FIG4_ISOTOPE_FILE),
                                                   colClasses = c(id = "character"))

# --- The lipids Figure 4 names in more than one panel -----------------------------------------------------------
# Sum composition, the sorted-hepatocyte species behind it, the Experiment 4 ion and the m/z each panel asserts.
# PI 40:6 is no longer drawn; CL 74:8, PE 40:3 and FA 20:3 were dropped on 1 January 2027 because the isotope rule
# above puts more than a quarter of their signal on a lighter lipid (117%, 53% and 28%).
FIG4_LIPIDS <- data.frame(
  lipid = c("SM 40:1;O2", "PE 38:6", "PI 36:2", "PI 34:2", "CerP 40:1;O2"),
  sorted = c("SM(18:1;O2/22:0)", "PE(16:0_22:6)", "PI(18:0_18:2)", "PI(16:0_18:2)", NA),
  maldi = c("3735", "3723", "3827", "3801", "3653"),
  mz = c(771.638, 762.509, 861.550, 833.518, 700.565), stringsAsFactors = FALSE)

# --- Placing the point names of 4A, 4E and 4I -------------------------------------------------------------------
# Places the names of the points of a scatter (A, E, I of Figure 4), all in points of the drawn plot. No name on a point, a dashed line, a corner label or another name; leaders as short as
# possible, off other points and not crossing. all: x, y of every point; named: x, y, label, face, one row a name; lim: half axis lengths; lines: dashed lines at +-lines[1] (x), +-lines[2] (y).
# corners: which corner labels are drawn (of "tl", "tr", "bl", "br"). Returns named with label_x, label_y, hjust, lead_x, lead_y in data units, for msp_placed_labels().
fig4_place_labels <- function(all, named, lim, lines, corners = c("tl", "tr", "bl", "br"), size = c(150.67, 118.04), seed = 4) {
  px <- function(v) (v / lim[1L] / 1.1 + 1) / 2 * size[1L]; py <- function(v) (v / lim[2L] / 1.1 + 1) / 2 * size[2L]
  P <- cbind(px(all$x), py(all$y)); Q <- cbind(px(named$x), py(named$y)); n <- nrow(named); R <- 1.9; H <- 2.9
  w <- vapply(seq_len(n), function(i) msp_width_pt(named$label[i], size = 7, face = sub("\\..*", "", named$face[i])), 0)
  L <- c(px(c(-1, 1) * lines[1L])); M <- c(py(c(-1, 1) * lines[2L]))
  box <- list(tl = c(3.5, 15, size[2L] - 9, size[2L]), tr = c(size[1L] - 15, size[1L] - 3.5, size[2L] - 9, size[2L]), bl = c(3.5, 15, 0, 9), br = c(size[1L] - 15, size[1L] - 3.5, 0, 9))[corners]
  near <- function(a, b, pts, r) { ab <- b - a; t <- pmin(1, pmax(0, ((pts[, 1L] - a[1L]) * ab[1L] + (pts[, 2L] - a[2L]) * ab[2L]) / sum(ab^2))); sqrt((a[1L] + t * ab[1L] - pts[, 1L])^2 + (a[2L] + t * ab[2L] - pts[, 2L])^2) < r }
  candidates <- lapply(seq_len(n), function(i) {
    g <- expand.grid(from = c("left", "right", "top", "bottom"), at = c(.5, .15, .85), angle = seq(0, 355, 7.5) * pi / 180, r = seq(4.5, 40, 2)); g <- g[g$at == .5 | g$from %in% c("top", "bottom"), ];    # at: where along the name the leader starts
    a <- Q[i, 1L] + g$r * cos(g$angle); b <- Q[i, 2L] + g$r * sin(g$angle)
    f <- as.character(g$from); x0 <- ifelse(f == "left", a + 1, ifelse(f == "right", a - 1 - w[i], a - w[i] * g$at)); yc <- ifelse(f == "top", b - H - .6, ifelse(f == "bottom", b + H + .6, b))
    ok <- x0 > 1.5 & x0 + w[i] < size[1L] - 1 & yc - H > 1.5 & yc + H < size[2L] - 1.5
    # the leader leaves the side of the name that faces the point
    ok <- ok & (f == "left" & cos(g$angle) > .25 | f == "right" & cos(g$angle) < -.25 | f == "top" & sin(g$angle) < -.6 | f == "bottom" & sin(g$angle) > .6)
    # two named points that nearly touch: each leader leaves on the side away from the other point
    for (m in setdiff(seq_len(n), i)) { u <- Q[m, ] - Q[i, ]; if (sum(u^2) < 25) ok <- ok & (cos(g$angle) * u[1L] + sin(g$angle) * u[2L]) / sqrt(sum(u^2)) < .1 }
    for (v in L) ok <- ok & (x0 > v + 1.2 | x0 + w[i] < v - 1.2); for (v in M) ok <- ok & (yc - H > v + 1 | yc + H < v - 1)
    for (k in box) ok <- ok & (x0 > k[2L] + 2 | x0 + w[i] < k[1L] - 2 | yc - H > k[4L] + 1 | yc + H < k[3L] - 1)
    g <- data.frame(a, b, x0, yc, f, r = g$r, at = g$at)[ok, ]
    clear <- vapply(seq_len(nrow(g)), function(j) !any(pmax(g$x0[j] - P[, 1L], 0, P[, 1L] - g$x0[j] - w[i])^2 + pmax(abs(P[, 2L] - g$yc[j]) - H, 0)^2 < (R + .8)^2), NA); g <- g[clear, ]
    other <- P[sqrt((P[, 1L] - Q[i, 1L])^2 + (P[, 2L] - Q[i, 2L])^2) > .01, , drop = FALSE]
    away <- Q[-i, , drop = FALSE]; away <- away[sqrt((away[, 1L] - Q[i, 1L])^2 + (away[, 2L] - Q[i, 2L])^2) > 5, , drop = FALSE]    # never over another named point
    if (nrow(away)) g <- g[!vapply(seq_len(nrow(g)), function(j) any(near(c(g$a[j], g$b[j]), Q[i, ], away, R + 1)), NA), ]
    # dashed lines a leader crosses
    cut <- rowSums(vapply(L, function(v) (g$a - v) * (Q[i, 1L] - v) < 0, logical(nrow(g)))) + rowSums(vapply(M, function(v) (g$b - v) * (Q[i, 2L] - v) < 0, logical(nrow(g))))
    g$cost <- g$r + 8 * cut + ifelse(grepl("bold", named$face[i]), 40, 12) * vapply(seq_len(nrow(g)), function(j) sum(near(c(g$a[j], g$b[j]), Q[i, ], other, R + .4)), 0) + 3 * (g$f %in% c("top", "bottom")) + 2 * (g$at != .5); g <- g[order(g$cost), ]
    if (!nrow(g)) stop("no place for ", named$label[i]); utils::head(g, 800L) })
  side <- function(p, q, r) (q[1L] - p[1L]) * (r[2L] - p[2L]) - (q[2L] - p[2L]) * (r[1L] - p[1L])
  clash <- function(i, g, j, h) { if (g$x0 < h$x0 + w[j] + 2.5 && h$x0 < g$x0 + w[i] + 2.5 && abs(g$yc - h$yc) < 2 * H + 1.2) return(TRUE)
    a <- c(g$a, g$b); b <- Q[i, ]; c <- c(h$a, h$b); d <- Q[j, ]; if (side(a, b, c) * side(a, b, d) < 0 && side(c, d, a) * side(c, d, b) < 0) return(TRUE)
    grid <- function(p, q, z, u) { t <- seq(0, 1, .04); x <- p[1L] + t * (q[1L] - p[1L]); y <- p[2L] + t * (q[2L] - p[2L]); any(x > z$x0 - 1 & x < z$x0 + w[u] + 1 & abs(y - z$yc) < H + .8) }
    grid(a, b, h, j) || grid(c, d, g, i) }
  set.seed(seed); best <- NULL; low <- Inf
  for (round in 1:500) { pick <- vector("list", n); cost <- 0
    for (i in sample(n)) { g <- candidates[[i]]; if (round > 20) g <- g[order(g$cost + stats::runif(1L, 0, 40) * stats::runif(nrow(g))), ]; done <- which(!vapply(pick, is.null, NA)); hit <- NULL
      for (j in seq_len(nrow(g))) if (!any(vapply(done, function(k) clash(i, g[j, ], k, pick[[k]]), NA))) { hit <- g[j, ]; break }
      if (is.null(hit)) { cost <- Inf; break }; pick[[i]] <- hit; cost <- cost + hit$cost; if (cost >= low) break }
    if (cost < low && !any(vapply(pick, is.null, NA))) { low <- cost; best <- pick } }
  stopifnot("The names do not fit" = !is.null(best)); b <- do.call(rbind, best)
  ux <- function(v) (v / size[1L] * 2 - 1) * 1.1 * lim[1L]; uy <- function(v) (v / size[2L] * 2 - 1) * 1.1 * lim[2L]
  right <- b$f == "right"; vertical <- b$f %in% c("top", "bottom")
  cat("names placed, cost", round(low, 1), "longest leader", max(b$r), "pt\n")
  data.frame(label = named$label, label_x = ux(b$x0 + ifelse(right, w, 0)), label_y = uy(b$yc), hjust = as.numeric(right), lead_x = ifelse(vertical, ux(b$a), NA), lead_y = ifelse(vertical, uy(b$b), NA), face = named$face)
}
