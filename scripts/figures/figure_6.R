### Figure 6 panels ###
#
# Sections in this file:
#   Fig. 6 - Direct diet x sex effects on whole-liver lipids (6B)
#   Fig. 6 - Anchor-gene zonation shifts between diets (6C)
#   Fig. 6 - Lipid-class association shifts with diet (6D)
#   Fig. 6 - Selected diet-dependent gene-lipid changes (6E)
#   Fig. 6 - Follow-up: diet rewiring of the validated genes (CSVs only, no panel)
#
# Panel letters follow the assembled figure (A: study design schematic, drawn in
# Illustrator). Source-data CSV names keep the old letters
# (Fig6A_ = 6C, Fig6B_ = 6D, Fig6C_ = 6E).
#
# Supplementary panels are in figure_s*.R. Each section loads its own libraries
# and data, so every section can be run on its own. There is no shared preamble.
#
# THIS FILE PRODUCES NO COMMITTED PANEL, checked on 28 December 2026 against the producer column of
# results/figure_panels/README.md. Every panel of Figure 6 is written by saved_manuscript_panels,
# Workflow 19, enzyme_panel_zonation or enzyme_zone_by_sex; the diet panels this file draws moved to
# Figure 7 and are produced there by Workflows 15 and 16 and by cf453_revised_figure6.R. The file is
# kept as James's own source block for those layouts and for the validated-gene CSVs, nothing else.
#
# WHY THAT MATTERS TO THE ARROW SWEEP. The paper's one arrow weight is 0.4 pt however an arrow is
# drawn, and tests/test_panel_arrow_weight.R guards msp_arrow_pt() call sites only; ggplot's own
# arrow() is invisible to it. The December 2026 sweep for `arrow(` finds exactly one site in this
# file, the geom_segment of the 6C anchor-zonation section below, at linewidth 0.3 (0.64 pt). It is
# NOT fixed, because fixing it would change no page the manuscript carries and would put a weight
# the reader never sees under test. Leave it; this note is here so the next sweep does not re-find
# it and wonder.


### Fig. 6 - Direct diet x sex effects on whole-liver lipids (6B) ###
#
# 966 whole-liver lipid features (CF453, Workflow 49 table): x = male WD-vs-SD log2 change minus
# the female change; y = -log10 BH q of the interaction (966-test family).
# 249 features pass q <= 0.05 (dashed line): 221 with a larger diet effect in
# males (blue) and 28 in females (red). The three strongest per direction are
# labelled. Data as the 2026-11-20 PI-meeting redraw.

## ---- locate this script's own directory ------------------------------------
## Replaces a dead absolute path outside the repository (2026-12-08).
## Works under `Rscript file.R` and under run_on_cluster.sh; override with
## FCGL_FIGDIR=/path when sourcing interactively.
FCGL_FIGDIR <- Sys.getenv("FCGL_FIGDIR", "")
if (!nzchar(FCGL_FIGDIR)) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  FCGL_FIGDIR <- if (length(.f)) dirname(normalizePath(.f[1])) else getwd()
}
source(file.path(FCGL_FIGDIR, "fcgl_paths.R"))  # repository paths (2026-12-12)
## ---------------------------------------------------------------------------

library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

f6_dir <- file.path(FCGL_REPO, "results/current/06_western_diet_and_gene_lipid_circuitry")
panel_dir <- fcgl_path("fcgl_paper/figure_panels")

# Final page size of this panel in the assembled figure (mm). The panel is drawn
# at this size, so the point sizes in fcgl_theme.R are the sizes that print.
#
# Figure 6 is laid out in three rows to fit one page at 7 pt:
#   row 1  A (18) + B (42) + C (78)        -> 156 mm wide incl. letters,  56 mm
#   row 2  D (108)                                                        76 mm
#   row 3  E (121)                                                        94 mm
# giving 234 mm, against about 235 mm of usable page height. A four-row stack
# needs 307 mm, which is why B and C are sized to share a row with A.
W6B <- 42; H6B <- 46

## ---- place_labels(): collision-free label placement ----
# Places each label near its point so that neither the text nor its leader line
# touches any point, another label/leader or the panel edge. Works in inches at
# the final page size with real font metrics. p: the finished plot without
# labels; pts: all plotted points (x, y); lab: points to label (x, y, label);
# seg_pts: points the leader lines must avoid (default: all points).
# Several placement orders are tried (fixed seed) and the arrangement with the
# shortest total leader length is kept. Stops if no overlap-free arrangement
# exists.
place_labels <- function(p, pts, lab, width, height, fontsize = 23.4, family = "Arial",
                         fontface = "plain", r_in = 0.03, pad_in = 0.04,
                         seg_pad_in = 0.012, n_orders = 20, max_cand = 400,
                         seg_pts = NULL) {
  tmp <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(tmp, width = width, height = height)
  on.exit({
    grDevices::dev.off()
    unlink(tmp)
  })
  print(p)
  grid::grid.force()
  vps <- grid::grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name
  grid::seekViewport(grep("^panel", vps, value = TRUE)[1])
  pw <- grid::convertWidth(grid::unit(1, "npc"), "in", TRUE)
  ph <- grid::convertHeight(grid::unit(1, "npc"), "in", TRUE)
  gp <- grid::gpar(fontfamily = family, fontsize = fontsize, fontface = fontface)
  tw <- sapply(lab$label, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "in", TRUE))
  # One line's height, then the height of each label's own box: a label may carry a line
  # break, and its box is that many lines tall. A single-line label keeps exactly the
  # height this function has always used, so no existing placement moves.
  th1 <- grid::convertHeight(grid::grobHeight(grid::textGrob("Hg(", gp = gp)), "in", TRUE)
  th <- th1 * (1 + lengths(regmatches(lab$label, gregexpr("\n", lab$label, fixed = TRUE))))

  b <- ggplot_build(p)
  xr <- b$layout$panel_params[[1]]$x.range
  yr <- b$layout$panel_params[[1]]$y.range
  X <- function(x) (x - xr[1]) / diff(xr) * pw
  Y <- function(y) (y - yr[1]) / diff(yr) * ph
  P <- unique(round(cbind(X(pts$x), Y(pts$y)), 3))
  S <- if (is.null(seg_pts)) P else unique(round(cbind(X(seg_pts$x), Y(seg_pts$y)), 3))

  seg_pt_dist <- function(a, c, q) {
    v <- c - a; L2 <- sum(v^2)
    t <- if (L2 == 0) 0 else pmax(0, pmin(1, ((q[, 1] - a[1]) * v[1] + (q[, 2] - a[2]) * v[2]) / L2))
    sqrt((q[, 1] - a[1] - t * v[1])^2 + (q[, 2] - a[2] - t * v[2])^2)
  }
  rect_pt_dist <- function(r, q) {
    dx <- pmax(r[1] - q[, 1], 0, q[, 1] - r[2]); dy <- pmax(r[3] - q[, 2], 0, q[, 2] - r[4])
    sqrt(dx^2 + dy^2)
  }
  rects_overlap <- function(r, s) !(r[2] < s[1] || s[2] < r[1] || r[4] < s[3] || s[4] < r[3])
  seg_hits_rect <- function(a, c, r) {
    s <- seq(0, 1, length.out = 80)
    sx <- a[1] + s * (c[1] - a[1]); sy <- a[2] + s * (c[2] - a[2])
    any(sx >= r[1] & sx <= r[2] & sy >= r[3] & sy <= r[4])
  }
  segs_cross <- function(a, b2, c, d) {
    o <- function(p, q, r) sign((q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1]))
    o(a, b2, c) != o(a, b2, d) && o(c, d, a) != o(c, d, b2)
  }

  # overlap-free candidate positions for one label (nearest first), ignoring other labels
  candidates <- function(k) {
    a <- c(X(lab$x[k]), Y(lab$y[k]))
    near <- sqrt((S[, 1] - a[1])^2 + (S[, 2] - a[2])^2) < 2.2 * r_in
    others <- S[!near, , drop = FALSE]
    out <- list()
    for (d in seq(0.15, 3, by = 0.04)) {
      for (ang in seq(0, 350, by = 10) * pi / 180) {
        u <- c(cos(ang), sin(ang))
        c0 <- a + d * u
        right <- u[1] >= -1e-9
        r <- c(if (right) c0[1] else c0[1] - tw[k], if (right) c0[1] + tw[k] else c0[1], c0[2] - th[k] / 2, c0[2] + th[k] / 2)
        rp <- r + c(-1, 1, -1, 1) * pad_in
        if (rp[1] < 0 || rp[2] > pw || rp[3] < 0 || rp[4] > ph) next
        if (any(rect_pt_dist(rp, P) < r_in)) next
        s0 <- a + 2.2 * r_in * u
        if (any(seg_pt_dist(s0, c0, others) < r_in + seg_pad_in)) next
        out[[length(out) + 1]] <- list(s0 = a + r_in * u, c0 = c0, r = rp, d = d, hjust = if (right) 0 else 1)
        if (length(out) >= max_cand) return(out)
      }
    }
    out
  }
  cand <- lapply(seq_len(nrow(lab)), candidates)
  empty <- which(lengths(cand) == 0)
  if (length(empty)) stop("No overlap-free position for label ", paste(lab$label[empty], collapse = ", "))

  fits <- function(cd, placed) {
    for (q in placed) {
      if (rects_overlap(cd$r, q$r) || seg_hits_rect(cd$s0, cd$c0, q$r) || seg_hits_rect(q$s0, q$c0, cd$r) ||
        segs_cross(cd$s0, cd$c0, q$s0, q$c0)) {
        return(FALSE)
      }
    }
    TRUE
  }
  set.seed(1)
  orders <- unique(c(
    list(seq_len(nrow(lab)), order(lengths(cand))),
    replicate(n_orders, sample(nrow(lab)), simplify = FALSE)
  ))
  best <- NULL
  for (ord in orders) {
    placed <- list()
    for (k in ord) {
      hit <- Find(function(cd) fits(cd, placed), cand[[k]])
      if (is.null(hit)) break
      placed[[as.character(k)]] <- hit
    }
    if (length(placed) == nrow(lab)) {
      total <- sum(sapply(placed, `[[`, "d"))
      if (is.null(best) || total < best$total) best <- list(placed = placed, total = total)
    }
  }
  if (is.null(best)) stop("No overlap-free arrangement for labels: ", paste(lab$label, collapse = ", "))

  do.call(rbind, lapply(seq_len(nrow(lab)), function(k) {
    q <- best$placed[[as.character(k)]]
    gap <- 0.03 * (if (q$hjust == 0) 1 else -1)
    data.frame(
      label = lab$label[k],
      x = xr[1] + q$s0[1] / pw * diff(xr), y = yr[1] + q$s0[2] / ph * diff(yr),
      lx = xr[1] + q$c0[1] / pw * diff(xr), ly = yr[1] + q$c0[2] / ph * diff(yr),
      sx = xr[1] + (q$c0[1] - gap) / pw * diff(xr), hjust = q$hjust
    )
  }))
}

lip6 <- read.csv(file.path(f6_dir, "cf453_direct_diet/tables/lipid_results.csv")) %>%
  filter(contrast == "sex_diet") %>%
  mutate(
    logq = -log10(q),
    grp = case_when(q <= 0.05 & effect > 0 ~ "male", q <= 0.05 & effect < 0 ~ "female", TRUE ~ "ns")
  )
stopifnot(
  nrow(lip6) == 966, !any(duplicated(lip6$lipid)), all(lip6$family == "lipid_interaction"),
  sum(lip6$grp == "male") == 221, sum(lip6$grp == "female") == 28
)
cols6b <- c(ns = "#c8c8c8", female = "#e04848", male = "#4a7fd6")
lip6 <- lip6 %>% mutate(grp = factor(grp, levels = c("ns", "female", "male"))) %>% arrange(grp)
lab6b <- bind_rows(
  lip6 %>% filter(grp == "female") %>% slice_min(q, n = 3, with_ties = FALSE),
  lip6 %>% filter(grp == "male") %>% slice_min(q, n = 3, with_ties = FALSE)
)
xb <- max(abs(lip6$effect)) * 1.05
yt <- max(lip6$logq) * 1.08

p6b <- ggplot(lip6, aes(effect, logq)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey30", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_point(aes(colour = grp), size = 0.65, shape = 16) +
  scale_colour_manual(values = cols6b, guide = "none") +
  # wording and wrapping set for the 42 mm panel: the spelled-out counts met in
  # the middle and the x title overran the panel. The sex symbols match 6D, and
  # the legend carries the full sentence.
  # 23 December 2026: 39 and 228 were the counts before the 22 December lipid deduplication.
  # The section's own stopifnot already asserted 28 and 221, so the panel contradicted its
  # own check. The live panel is Figure 6F from cf453_revised_figure6_plots.R, which carries
  # the same two numbers; this superseded section is corrected so the two cannot disagree.
  annotate("text", x = -xb, y = 0.05, label = "♀ 28", hjust = 0, vjust = 0, colour = "#e04848", size = pt(FCG$annot_small), family = "Arial") +
  annotate("text", x = xb, y = 0.05, label = "♂ 221", hjust = 1, vjust = 0, colour = "#4a7fd6", size = pt(FCG$annot_small), family = "Arial") +
  coord_cartesian(xlim = c(-xb, xb), ylim = c(0, yt), clip = "off") +
  labs(x = "Male − female<br>difference in<br>log<sub>2</sub>(WD / SD)", y = "−log<sub>10</sub>(BH q)") +
  fcgl_theme() +
  theme(
    axis.title.x = ggtext::element_markdown(lineheight = 1.1, size = FCG$axis_title),
    axis.title.y = ggtext::element_markdown(size = FCG$axis_title)
  )

hits6b <- lip6 %>% filter(grp != "ns")
# the two corner counts are drawn by annotate(), which place_labels cannot see;
# declare them as obstacles so lipid labels do not land on top of them
corner6b <- data.frame(x = c(-xb * 0.78, xb * 0.78), y = c(0.3, 0.3))
# A species named with its fatty acyl spelled out is wider than this 42 mm panel: the
# plotting region is 33.0 mm and SM(38:1;O2(FA 18:0)), one of the three strongest female
# hits since the 22 December re-run, is 22.7 mm at 6.5 pt, so no position beside its point
# lies inside the panel and place_labels() stops. Break it before the acyl, exactly as the
# renderer of the manuscript panel that supersedes this one does for the same species at
# the same size (scripts/core/cf453_revised_figure6_plots.R, cf6_revised_plot_b). Labels
# without "(FA" are untouched.
lab6b$plot_label <- sub("(FA", "\n(FA", lab6b$lipid_label, fixed = TRUE)
lp6b <- place_labels(
  p6b, rbind(data.frame(x = hits6b$effect, y = hits6b$logq), corner6b),
  data.frame(x = lab6b$effect, y = lab6b$logq, label = lab6b$plot_label),
  width = W6B / 25.4, height = H6B / 25.4, fontsize = FCG$annot_small,
  # clearances are absolute (inches), so they scale with the panel: the old
  # defaults were tuned on a 178 mm canvas and leave no feasible placement here
  r_in = 0.012, pad_in = 0.016, seg_pad_in = 0.006, n_orders = 60, max_cand = 900,
  seg_pts = data.frame(x = 1e6, y = 1e6)
)
lp6b$col <- cols6b[as.character(lab6b$grp[match(lp6b$label, lab6b$plot_label)])]
p6b <- p6b +
  geom_segment(data = lp6b, aes(x = x, y = y, xend = sx, yend = ly), colour = lp6b$col, linewidth = 0.25) +
  geom_text(data = lp6b, aes(x = lx, y = ly, label = label, hjust = hjust), colour = lp6b$col, size = pt(FCG$annot_small), family = "Arial")

fcgl_save(p6b, "Fig6B_direct_whole_liver_lipid_interaction.pdf", W6B, H6B, dir = panel_dir)


### Fig. 6 - Anchor-gene zonation shifts between diets (6C) ###
#
# CF453 cohort (7 mice per sex and diet). For each sex and RNA zone, five
# anchor genes were selected on one diet (SD, left; WD, right) and tracked on
# the other. Axes: female and male zonation t (PP vs PC). Open points SD, filled
# points WD; arrows run from the anchor diet to the tracked diet. Solid arrows:
# direct diet x sex x zone test BH q <= 0.05 (10 genes, labelled); dashed:
# q > 0.05. Data as the 2026-11-20 PI-meeting redraw.

library(dplyr)
library(ggplot2)
library(ggtext)
library(patchwork)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

f6_dir <- file.path(FCGL_REPO, "results/current/06_western_diet_and_gene_lipid_circuitry")
panel_dir <- fcgl_path("fcgl_paper/figure_panels")

## ---- place_labels(): collision-free label placement ----
# Places each label near its point so that neither the text nor its leader line
# touches any point, another label/leader or the panel edge. Works in inches at
# the final page size with real font metrics. p: the finished plot without
# labels; pts: all plotted points (x, y); lab: points to label (x, y, label);
# seg_pts: points the leader lines must avoid (default: all points).
# Several placement orders are tried (fixed seed) and the arrangement with the
# shortest total leader length is kept. Stops if no overlap-free arrangement
# exists.
place_labels <- function(p, pts, lab, width, height, fontsize = 23.4, family = "Arial",
                         fontface = "plain", r_in = 0.03, pad_in = 0.04,
                         seg_pad_in = 0.012, n_orders = 20, max_cand = 400,
                         seg_pts = NULL) {
  tmp <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(tmp, width = width, height = height)
  on.exit({
    grDevices::dev.off()
    unlink(tmp)
  })
  print(p)
  grid::grid.force()
  vps <- grid::grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name
  grid::seekViewport(grep("^panel", vps, value = TRUE)[1])
  pw <- grid::convertWidth(grid::unit(1, "npc"), "in", TRUE)
  ph <- grid::convertHeight(grid::unit(1, "npc"), "in", TRUE)
  gp <- grid::gpar(fontfamily = family, fontsize = fontsize, fontface = fontface)
  tw <- sapply(lab$label, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "in", TRUE))
  # One line's height, then the height of each label's own box: a label may carry a line
  # break, and its box is that many lines tall. A single-line label keeps exactly the
  # height this function has always used, so no existing placement moves.
  th1 <- grid::convertHeight(grid::grobHeight(grid::textGrob("Hg(", gp = gp)), "in", TRUE)
  th <- th1 * (1 + lengths(regmatches(lab$label, gregexpr("\n", lab$label, fixed = TRUE))))

  b <- ggplot_build(p)
  xr <- b$layout$panel_params[[1]]$x.range
  yr <- b$layout$panel_params[[1]]$y.range
  X <- function(x) (x - xr[1]) / diff(xr) * pw
  Y <- function(y) (y - yr[1]) / diff(yr) * ph
  P <- unique(round(cbind(X(pts$x), Y(pts$y)), 3))
  S <- if (is.null(seg_pts)) P else unique(round(cbind(X(seg_pts$x), Y(seg_pts$y)), 3))

  seg_pt_dist <- function(a, c, q) {
    v <- c - a; L2 <- sum(v^2)
    t <- if (L2 == 0) 0 else pmax(0, pmin(1, ((q[, 1] - a[1]) * v[1] + (q[, 2] - a[2]) * v[2]) / L2))
    sqrt((q[, 1] - a[1] - t * v[1])^2 + (q[, 2] - a[2] - t * v[2])^2)
  }
  rect_pt_dist <- function(r, q) {
    dx <- pmax(r[1] - q[, 1], 0, q[, 1] - r[2]); dy <- pmax(r[3] - q[, 2], 0, q[, 2] - r[4])
    sqrt(dx^2 + dy^2)
  }
  rects_overlap <- function(r, s) !(r[2] < s[1] || s[2] < r[1] || r[4] < s[3] || s[4] < r[3])
  seg_hits_rect <- function(a, c, r) {
    s <- seq(0, 1, length.out = 80)
    sx <- a[1] + s * (c[1] - a[1]); sy <- a[2] + s * (c[2] - a[2])
    any(sx >= r[1] & sx <= r[2] & sy >= r[3] & sy <= r[4])
  }
  segs_cross <- function(a, b2, c, d) {
    o <- function(p, q, r) sign((q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1]))
    o(a, b2, c) != o(a, b2, d) && o(c, d, a) != o(c, d, b2)
  }

  # overlap-free candidate positions for one label (nearest first), ignoring other labels
  candidates <- function(k) {
    a <- c(X(lab$x[k]), Y(lab$y[k]))
    near <- sqrt((S[, 1] - a[1])^2 + (S[, 2] - a[2])^2) < 2.2 * r_in
    others <- S[!near, , drop = FALSE]
    out <- list()
    for (d in seq(0.15, 3, by = 0.04)) {
      for (ang in seq(0, 350, by = 10) * pi / 180) {
        u <- c(cos(ang), sin(ang))
        c0 <- a + d * u
        right <- u[1] >= -1e-9
        r <- c(if (right) c0[1] else c0[1] - tw[k], if (right) c0[1] + tw[k] else c0[1], c0[2] - th[k] / 2, c0[2] + th[k] / 2)
        rp <- r + c(-1, 1, -1, 1) * pad_in
        if (rp[1] < 0 || rp[2] > pw || rp[3] < 0 || rp[4] > ph) next
        if (any(rect_pt_dist(rp, P) < r_in)) next
        s0 <- a + 2.2 * r_in * u
        if (any(seg_pt_dist(s0, c0, others) < r_in + seg_pad_in)) next
        out[[length(out) + 1]] <- list(s0 = a + r_in * u, c0 = c0, r = rp, d = d, hjust = if (right) 0 else 1)
        if (length(out) >= max_cand) return(out)
      }
    }
    out
  }
  cand <- lapply(seq_len(nrow(lab)), candidates)
  empty <- which(lengths(cand) == 0)
  if (length(empty)) stop("No overlap-free position for label ", paste(lab$label[empty], collapse = ", "))

  fits <- function(cd, placed) {
    for (q in placed) {
      if (rects_overlap(cd$r, q$r) || seg_hits_rect(cd$s0, cd$c0, q$r) || seg_hits_rect(q$s0, q$c0, cd$r) ||
        segs_cross(cd$s0, cd$c0, q$s0, q$c0)) {
        return(FALSE)
      }
    }
    TRUE
  }
  set.seed(1)
  orders <- unique(c(
    list(seq_len(nrow(lab)), order(lengths(cand))),
    replicate(n_orders, sample(nrow(lab)), simplify = FALSE)
  ))
  best <- NULL
  for (ord in orders) {
    placed <- list()
    for (k in ord) {
      hit <- Find(function(cd) fits(cd, placed), cand[[k]])
      if (is.null(hit)) break
      placed[[as.character(k)]] <- hit
    }
    if (length(placed) == nrow(lab)) {
      total <- sum(sapply(placed, `[[`, "d"))
      if (is.null(best) || total < best$total) best <- list(placed = placed, total = total)
    }
  }
  if (is.null(best)) stop("No overlap-free arrangement for labels: ", paste(lab$label, collapse = ", "))

  do.call(rbind, lapply(seq_len(nrow(lab)), function(k) {
    q <- best$placed[[as.character(k)]]
    gap <- 0.03 * (if (q$hjust == 0) 1 else -1)
    data.frame(
      label = lab$label[k],
      x = xr[1] + q$s0[1] / pw * diff(xr), y = yr[1] + q$s0[2] / ph * diff(yr),
      lx = xr[1] + q$c0[1] / pw * diff(xr), ly = yr[1] + q$c0[2] / ph * diff(yr),
      sx = xr[1] + (q$c0[1] - gap) / pw * diff(xr), hjust = q$hjust
    )
  }))
}

anc <- read.csv(file.path(f6_dir, "cf453_rewiring/source_data/Fig6A_anchor_gene_shifts.csv"))
stopifnot(
  nrow(anc) == 40, length(unique(anc$gene)) == 35,
  length(unique(anc$gene[anc$threeway_q <= 0.05])) == 10,
  all(table(anc$anchor_diet, anc$context) == 5)
)
ctx_cols6 <- c(female_PC = "#bf2e2e", female_PP = "#ff6969", male_PC = "#205cbc", male_PP = "#7ba7ff")
anc <- anc %>% mutate(direct = ifelse(threeway_q <= 0.05, "Direct test q ≤ 0.05", "Direct test q > 0.05"))

# Canvas for label placement: a single plot drawn at 6.5 x 6.69 in has the same
# panel size (5.06 x 5.06 in) as each facet in the final 13 x 7.4 in layout with
# the collected legend (checked after assembly below), so the label spacing
# computed here holds in the saved figure
# Final page size of this panel in the assembled figure (mm), and the matching
# single-sub-panel canvas used for label placement (half the width; the 1.08
# accounts for the collected legend row added by plot_layout below).
W6C <- 78; H6C <- 56
canvas6c <- c(W6C / 2 / 25.4, H6C / 1.19 / 25.4)
plot6c_anchor <- function(anchor) {
  d <- anc %>% filter(anchor_diet == anchor) %>% arrange(desc(threeway_q))
  pts <- bind_rows(
    d %>% transmute(x = x_SD, y = y_SD, context, diet = "SD"),
    d %>% transmute(x = x_WD, y = y_WD, context, diet = "WD")
  )
  p <- ggplot() +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.25) +
    geom_segment(
      data = d, aes(x = x_start, y = y_start, xend = x_end, yend = y_end, colour = context, linetype = direct),
      linewidth = 0.3, arrow = arrow(length = unit(0.045, "in"), type = "closed")
    ) +
    geom_point(data = pts %>% filter(diet == "SD"), aes(x, y, colour = context, shape = "SD"), fill = "white", size = 1.0, stroke = 0.4) +
    geom_point(data = pts %>% filter(diet == "WD"), aes(x, y, colour = context, shape = "WD"), size = 1.0) +
    scale_colour_manual(values = ctx_cols6, guide = "none") +
    scale_linetype_manual(values = c("Direct test q ≤ 0.05" = "solid", "Direct test q > 0.05" = "22"), breaks = c("Direct test q ≤ 0.05", "Direct test q > 0.05"), name = NULL) +
    scale_shape_manual(values = c(SD = 21, WD = 16), name = NULL) +
    scale_x_continuous(breaks = c(-20, -10, 0, 10, 20), labels = c("−20", "", "0", "", "20")) +
    scale_y_continuous(breaks = c(-20, -10, 0, 10, 20), labels = c("−20", "", "0", "", "20")) +
    coord_fixed(xlim = c(-23, 23), ylim = c(-23, 23), expand = FALSE, clip = "off") +
    labs(
      # wrapped: at 39 mm per sub-panel a single-line title or axis title
      # overruns the panel
      title = sprintf("Selected on %s →\ntracked on %s", anchor, ifelse(anchor == "SD", "WD", "SD")),
      x = "**Female** zonation<br>bias (t-value)",
      y = if (anchor == "SD") "**Male** zonation<br>bias (t-value)" else NULL
    ) +
    fcgl_theme() +
    theme(
      plot.title = element_text(size = FCG$plot_title, hjust = 0.5, lineheight = 1.05),
      axis.title.x = element_markdown(size = FCG$axis_title, lineheight = 1.1, halign = 0.5),
      axis.title.y = element_markdown(size = FCG$axis_title, lineheight = 1.1, halign = 0.5),
      legend.position = "none"
    )
  # labels for genes passing the direct test, at the tracked-diet end of the arrow
  lab <- d %>% filter(threeway_q <= 0.05)
  # obstacles: all points plus 30 samples along every arrow, so text avoids both
  s <- seq(0, 1, length.out = 30)
  arrow_pts <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
    data.frame(x = d$x_start[i] + s * (d$x_end[i] - d$x_start[i]), y = d$y_start[i] + s * (d$y_end[i] - d$y_start[i]))
  }))
  obst <- rbind(pts[, c("x", "y")], arrow_pts)
  if (nrow(lab)) {
    lp <- place_labels(
      p, obst, data.frame(x = lab$x_end, y = lab$y_end, label = lab$gene),
      width = canvas6c[1], height = canvas6c[2], fontsize = FCG$annot_small, fontface = "italic",
      # see the note on the 6B call: clearances scale with the panel
      r_in = 0.012, pad_in = 0.016, seg_pad_in = 0.006, n_orders = 60, max_cand = 900,
      seg_pts = data.frame(x = 1e6, y = 1e6)
    )
    lp$col <- ctx_cols6[lab$context[match(lp$label, lab$gene)]]
    p <- p +
      geom_segment(data = lp, aes(x = x, y = y, xend = sx, yend = ly), colour = lp$col, linewidth = 0.25) +
      geom_text(data = lp, aes(x = lx, y = ly, label = label, hjust = hjust), colour = lp$col, size = pt(FCG$annot_small), family = "Arial", fontface = "italic")
  }
  p
}

build6c <- function() {
  # the two collected legends stack (legend.box = "vertical"): side by side they
  # need about 100 mm and this panel is 78 mm wide, so they were clipped
  p <- (plot6c_anchor("SD") | plot6c_anchor("WD")) / guide_area() +
    plot_layout(heights = c(1, 0.19), guides = "collect") &
    theme(legend.position = "bottom", legend.box = "vertical",
          legend.text = element_text(size = FCG$legend_text),
          legend.margin = margin(0, 0, 0, 0),
          legend.spacing.y = unit(0.4, "mm"))
  # show the shape/linetype keys once
  p[[1]][[1]] <- p[[1]][[1]] + theme(legend.position = "bottom")
  p
}

# check: panel size at the placement canvas == panel size in the saved layout
panel_in <- function(p, width, height) {
  tmp <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(tmp, width = width, height = height)
  on.exit({
    grDevices::dev.off()
    unlink(tmp)
  })
  print(p)
  grid::grid.force()
  vps <- grid::grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name
  sapply(unique(grep("^panel", vps, value = TRUE)), function(v) {
    grid::seekViewport(v)
    grid::convertWidth(grid::unit(1, "npc"), "in", TRUE)
  })
}
# Calibrate the label-placement canvas against the assembled layout. The two
# sub-panels are square (coord_fixed) and height-limited, so panel width tracks
# canvas height 1:1 and this converges in a step or two. Label geoms sit inside
# the panel and do not change its size, so calibrating on the finished plots is
# safe. Previously these were hand-set constants that only matched at one size.
final6c <- function() {
  w <- panel_in(build6c(), W6C / 25.4, H6C / 25.4)
  w <- w[w < canvas6c[1]] # the square ggplot panels (patchwork wrappers are wider)
  stopifnot(length(w) >= 2, diff(range(w)) < 0.01)
  mean(w)
}
# The sub-panel is square, so it is limited by whichever of the canvas width or
# height is binding - at 78 mm it is the width, at 120 mm it was the height.
# Nudging both by the same delta moves the binding one and leaves the other
# slack, so this converges either way.
for (i in 1:20) {
  pw_single <- panel_in(plot6c_anchor("SD"), canvas6c[1], canvas6c[2])[1]
  pw_final <- final6c()
  if (abs(pw_single - pw_final) < 0.005) break
  canvas6c <- canvas6c + (pw_final - pw_single)
}
stopifnot(abs(pw_single - pw_final) < 0.005)

p6c <- build6c()
fcgl_save(p6c, "Fig6C_anchor_zonation_shifts.pdf", W6C, H6C, dir = panel_dir)


### Fig. 6 - Lipid-class association shifts with diet (6D) ###
#
# Within each sex and RNA zone, E = fraction of gene-lipid pairs in a lipid
# class with |r| >= 0.65 minus the fraction in all other classes (same gene
# union and 966 eligible lipids on both diets). Tiles: 100 x (E_WD - E_SD), in
# percentage points; n = lipid species per class. All 108 conditional bootstrap
# intervals include zero. Data as the 2026-11-20 PI-meeting redraw. Shown: the
# Fig. 1 classes in Fig. 1 order with at least 5 species in CF453
# (scripts/core/lipid_classes.R; FAHFA species are in FA); shading = |change|.

library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

f6_dir <- file.path(FCGL_REPO, "results/current/06_western_diet_and_gene_lipid_circuitry")
panel_dir <- fcgl_path("fcgl_paper/figure_panels")

# Final page size of this panel in the assembled figure (mm).
W6D <- 110; H6D <- 76

cls6 <- read.csv(file.path(f6_dir, "cf453_rewiring/source_data/Fig6B_lipid_class_shift.csv"))
n_cls <- cls6 %>% group_by(lipid_class) %>% summarise(n = first(n_lipids), .groups = "drop")
stopifnot(
  nrow(cls6) == 4 * nrow(n_cls), sum(n_cls$n) == 966,
  all(cls6$bootstrap_low <= 0 & cls6$bootstrap_high >= 0)
)
# Display the Fig. 1 lipid classes in Fig. 1 order that have at least 5 species
# in CF453. E is still computed against all 966 eligible lipids.
source(file.path(FCGL_REPO, "scripts/core/lipid_classes.R"))
f1_dir <- file.path(FCGL_REPO, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic")
cls_f1 <- read.csv(file.path(f1_dir, "enrichment/lipid_class_enrichment_gonadal.csv"))$lipid_class
ord6 <- cls_f1[cls_f1 %in% n_cls$lipid_class[n_cls$n >= lipid_class_min_species]]
stopifnot(length(ord6) %% 2 == 0) # two equal columns of tiles (9 + 9 since the 22 December deduplication)
n_half <- length(ord6) / 2
tile6 <- cls6 %>%
  filter(lipid_class %in% ord6) %>%
  left_join(n_cls, by = "lipid_class") %>%
  mutate(
    block = ifelse(match(lipid_class, ord6) <= n_half, "a", "b"),
    row = sprintf("%s (%d)", lipid_class, n),
    row = factor(row, levels = rev(sprintf("%s (%d)", ord6, n_cls$n[match(ord6, n_cls$lipid_class)]))),
    context = factor(context, levels = c("female_PC", "female_PP", "male_PC", "male_PP")),
    val = round(delta_percentage_points),
    txt = ifelse(val == 0, "0", sub("-", "−", sprintf("%+d", val)))
  )
# 18 classes split 9 + 9 into two side-by-side columns. It was 20 (10 + 10) before the
# 22 December lipid deduplication, which folded FAHFA into FA and left LPI below the
# five-species minimum; the count is read from the data, not fixed here.

p6d <- ggplot(tile6, aes(x = context, y = row, fill = abs(delta_percentage_points))) +
  geom_tile() + # no cell borders, as in Fig. 3A
  geom_text(aes(label = txt, colour = abs(delta_percentage_points) >= 12), size = pt(FCG$annot_small), family = "Arial", na.rm = TRUE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey10"), guide = "none") +
  # unidirectional white-to-black scale on the magnitude |WD - SD|; the sign is
  # given by the printed tile values. The cap at 25 keeps the scale readable:
  # values above 25 are drawn at 25, while
  # the printed labels keep the true values
  scale_fill_gradient(
    low = "white", high = "black",
    limits = c(0, 25), oob = scales::squish, na.value = NA,
    breaks = c(0, 5, 10, 15, 20, 25), labels = c("0", "5", "10", "15", "20", "≥ 25")
  ) +
  scale_x_discrete(position = "top", labels = c("♀ PC", "♀ PP", "♂ PC", "♂ PP")) +
  facet_wrap(~block, scales = "free_y", nrow = 1) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = FCG$axis_title, base_family = "Arial") +
  theme(
    strip.text = element_blank(), panel.grid = element_blank(),
    axis.text = element_text(size = FCG$axis_text, colour = "black"),
    legend.position = "bottom",
    legend.title = element_text(size = FCG$legend_title, vjust = 1),
    legend.text = element_text(size = FCG$legend_text),
    legend.key.width = unit(0.25, "in"), legend.key.height = unit(0.09, "in"),
    plot.margin = margin(1, 1, 1, 1, "mm")
  ) +
  guides(fill = guide_colourbar(title = "|WD − SD| (% points)", title.position = "left", title.vjust = 0.9))

fcgl_save(p6d, "Fig6D_lipid_class_association_shifts.pdf", W6D, H6D, dir = panel_dir)


### Fig. 6 - Selected diet-dependent gene-lipid changes (6E) ###
#
# One representative gene per sex and RNA zone with six selected lipid
# partners (CF453; 7 mice per sex and diet). Numbers give Pearson r on SD -> WD.
# Layout as Fig. 5D: gene ellipse on top, two rows of three lipid boxes below.
# Edge colour: black, higher |r| on WD; light grey, lower |r| on WD (line style
# is not used, because in Fig. 5D dashed means negative r). Exploratory: 0 of
# 67,620 conditional correlation tests pass BH q <= 0.05. Data as the
# 2026-11-20 PI-meeting redraw.

library(dplyr)
library(ggplot2)
library(ggforce)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

f6_dir <- file.path(FCGL_REPO, "results/current/06_western_diet_and_gene_lipid_circuitry")
panel_dir <- fcgl_path("fcgl_paper/figure_panels")

net6 <- read.csv(file.path(f6_dir, "cf453_rewiring/source_data/Fig6C_network_gain_loss.csv")) %>%
  filter(row_type == "selected_edge")
# edges.csv is excluded from the repository (.gitignore), so it is kept in figure_source_data
edges_all <- read.csv(fcgl_path("fcgl_paper/figure_source_data/cf453_rewiring_edges.csv"))
stopifnot(
  nrow(net6) == 24, all(table(net6$context) == 6),
  sum(!is.na(edges_all$p_SD)) + sum(!is.na(edges_all$p_WD)) == 67620,
  sum(edges_all$q_SD <= 0.05, na.rm = TRUE) + sum(edges_all$q_WD <= 0.05, na.rm = TRUE) == 0,
  all((net6$plot_direction == "gained") == (abs(net6$r_WD) > abs(net6$r_SD)))
)
rm(edges_all)

wrap_lipid <- function(s, max_chars = 12) {
  if (nchar(s) <= max_chars) return(s)
  pos <- gregexpr("[;_]", s)[[1]]
  pos <- pos[pos <= max_chars & pos > 2]
  if (!length(pos)) {
    pos <- gregexpr(":", s)[[1]]
    pos <- pos[pos <= max_chars & pos > 2]
  }
  cut <- if (length(pos)) max(pos) else max_chars
  paste0(substr(s, 1, cut), "\n", substr(s, cut + 1, nchar(s)))
}
fmt_r <- function(v) sub("-", "\u2212", sprintf("%+.2f", v))

# coord_fixed ties one data unit to one inch, so the whole panel is scaled by a
# single factor: S6E shrinks the geometry until the box text prints at
# FCG$annot. The layout below is unchanged, just expressed at the page size.
S6E <- FCG$annot / 19.5   # 19.5 pt was the old box-label size

bw <- 2.05 * S6E  # box width
bh <- 1.15 * S6E  # box height
gap <- 0.1 * S6E  # gap between boxes (horizontal and vertical)
dy <- 2.0 * S6E   # gene centre to first box-row centre
W6E <- 13.25 * S6E; H6E <- 10.3 * S6E # page size (in) = plot extent
lay6e <- list(
  female_PP = c(3.3, 9.65) * S6E, male_PP = c(9.95, 9.65) * S6E,
  female_PC = c(3.3, 4.8) * S6E, male_PC = c(9.95, 4.8) * S6E
)
cols6e <- c(female_PC = "#bf2e2e", female_PP = "#ff6969", male_PC = "#205cbc", male_PP = "#7ba7ff")

nodes <- list(); edges <- list(); genes <- list()
for (ctx in names(lay6e)) {
  d <- net6 %>% filter(context == ctx) %>% arrange(desc(plot_direction == "gained"), display_rank)
  cx <- lay6e[[ctx]][1]; cy <- lay6e[[ctx]][2]
  sx <- cx + c(-1, 0, 1, -1, 0, 1) * (bw + gap)
  sy <- cy - dy - c(0, 0, 0, 1, 1, 1) * (bh + gap)
  nodes[[ctx]] <- data.frame(
    x = sx, y = sy, col = cols6e[[ctx]],
    label = paste0(sapply(d$lipid_label, wrap_lipid), "\n", fmt_r(d$r_SD), " \u2192 ", fmt_r(d$r_WD))
  )
  edges[[ctx]] <- data.frame(
    x = cx, y = cy - 0.3 * S6E, xend = sx, yend = sy + bh / 2,
    gained = d$plot_direction == "gained"
  )
  stopifnot(length(unique(d$gene)) == 1) # one representative gene per context
  genes[[ctx]] <- data.frame(x = cx, y = cy, gene = unique(d$gene), col = cols6e[[ctx]])
}
nodes <- bind_rows(nodes); edges <- bind_rows(edges); genes <- bind_rows(genes)
edges <- edges %>% arrange(gained) # draw black (gained) edges on top of grey

key6e <- data.frame(x = c(0.3, 4.3) * S6E, xend = c(1.1, 5.1) * S6E, y = 0.5 * S6E,
  gained = c(TRUE, FALSE), lab = c("|r| higher on WD", "|r| lower on WD"))

p6e <- ggplot() +
  geom_segment(data = edges, aes(x = x, y = y, xend = xend, yend = yend, colour = gained), linewidth = 0.25) +
  geom_segment(data = key6e, aes(x = x, y = y, xend = xend, yend = y, colour = gained), linewidth = 0.25) +
  geom_text(data = key6e, aes(x = xend + 0.15 * S6E, y = y, label = lab), hjust = 0, size = pt(FCG$annot), family = "Arial") +
  annotate("text", x = W6E - 0.1 * S6E, y = 0.5 * S6E, label = "Box values: r on SD \u2192 WD", hjust = 1, size = pt(FCG$annot), family = "Arial") +
  scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey70"), guide = "none") +
  geom_tile(data = nodes, aes(x = x, y = y, fill = col), width = bw, height = bh, colour = "grey15", linewidth = 0.15) +
  geom_text(data = nodes, aes(x = x, y = y, label = label), colour = "white", size = pt(FCG$annot), family = "Arial", lineheight = 0.9) +
  geom_ellipse(data = genes, aes(x0 = x, y0 = y, a = 1.05 * S6E, b = 0.36 * S6E, angle = 0, fill = col), colour = "grey15", linewidth = 0.15) +
  geom_text(data = genes, aes(x = x, y = y, label = gene), colour = "white", size = pt(FCG$axis_title), family = "Arial", fontface = "italic") +
  scale_fill_identity() +
  coord_fixed(xlim = c(0, W6E), ylim = c(0, H6E), expand = FALSE) +
  theme_void(base_family = "Arial")

ggsave(file.path(panel_dir, "Fig6E_selected_diet_network_changes.pdf"), p6e,
  width = W6E, height = H6E, units = "in", device = cairo_pdf
)

# Same panel as SVG, written directly so that each multi-line label is ONE text
# object (lines as <tspan>s); R graphics devices write every line separately,
# which splits labels into several text objects in Illustrator. Units: 1 data
# unit = 1 in = 72 pt, so font sizes are in pt; y is flipped for SVG.
svg_w <- W6E; svg_h <- H6E
X <- function(x) round(x * 72, 2)
Y <- function(y) round((svg_h - y) * 72, 2)
esc <- function(s) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", s)))
lw_pt <- function(lw) round(lw * 72.27 / 25.4 * 0.75 * 72 / 72.27, 2) # ggplot linewidth (0.75 mm units) -> pt
svg_text <- function(x, y, label, size, fill = "black", anchor = "middle", style = "normal", weight = "normal", lh = 1.05) {
  lines <- strsplit(label, "\n", fixed = TRUE)[[1]]
  n <- length(lines)
  first_dy <- -(n - 1) / 2 * lh + 0.35 # vertically centre the block on y
  tsp <- vapply(seq_len(n), function(i) {
    sprintf('<tspan x="%s" dy="%sem">%s</tspan>', X(x), if (i == 1) round(first_dy, 3) else lh, esc(lines[i]))
  }, "")
  sprintf('<text x="%s" y="%s" stroke="none" font-family="Arial" font-size="%s" font-style="%s" font-weight="%s" fill="%s" text-anchor="%s">%s</text>',
    X(x), Y(y), size, style, weight, fill, anchor, paste(tsp, collapse = ""))
}
ecol <- function(g) ifelse(g, "#000000", "#B3B3B3") # black / grey70
svg <- c(
  '<?xml version="1.0" encoding="UTF-8"?>',
  sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%sin" height="%sin" viewBox="0 0 %s %s">', svg_w, svg_h, X(svg_w), X(svg_h)),
  sprintf('<rect x="0" y="0" width="%s" height="%s" fill="white" stroke="none"/>', X(svg_w), X(svg_h)),
  '<g id="edges">',
  sprintf('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" stroke-width="%s"/>',
    X(edges$x), Y(edges$y), X(edges$xend), Y(edges$yend), ecol(edges$gained), lw_pt(0.25)),
  '</g>', '<g id="lipid_boxes">',
  sprintf('<rect x="%s" y="%s" width="%s" height="%s" fill="%s" stroke="#262626" stroke-width="%s"/>',
    X(nodes$x - bw / 2), Y(nodes$y + bh / 2), X(bw), X(bh), nodes$col, lw_pt(0.15)),
  '</g>', '<g id="lipid_labels">',
  mapply(function(x, y, l) svg_text(x, y, l, FCG$annot, fill = "white", lh = 0.95), nodes$x, nodes$y, nodes$label),
  '</g>', '<g id="genes">',
  sprintf('<ellipse cx="%s" cy="%s" rx="%s" ry="%s" fill="%s" stroke="#262626" stroke-width="%s"/>',
    X(genes$x), Y(genes$y), X(1.05 * S6E), X(0.36 * S6E), genes$col, lw_pt(0.15)),
  mapply(function(x, y, l) svg_text(x, y, l, FCG$axis_title, fill = "white", style = "italic"), genes$x, genes$y, genes$gene),
  '</g>', '<g id="key">',
  sprintf('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" stroke-width="%s"/>',
    X(key6e$x), Y(key6e$y), X(key6e$xend), Y(key6e$y), ecol(key6e$gained), lw_pt(0.25)),
  mapply(function(x, y, l) svg_text(x, y, l, FCG$annot, anchor = "start"), key6e$xend + 0.15 * S6E, key6e$y, key6e$lab),
  svg_text(W6E - 0.1 * S6E, 0.5 * S6E, "Box values: r on SD → WD", FCG$annot, anchor = "end"),
  '</g>', '</svg>'
)
# written through a UTF-8 connection: the labels contain non-ASCII characters
# (arrow, minus sign), whatever the session locale
con <- file(file.path(panel_dir, "Fig6E_selected_diet_network_changes.svg"), open = "w", encoding = "UTF-8")
writeLines(svg, con)
close(con)


### Fig. 6 - Follow-up: diet rewiring of the functionally validated genes (no panel) ###
#
# Was analysis_fig6_validated_genes.R until 2026-11-30. Writes CSVs only, to
# fcgl_paper/fig6_validated_genes/; it is not a published panel and nothing
# in the manuscript cites it. Kept here because it re-uses the Figure 6 model.
#
# Question (from the 29 Nov discussion): Figure 6 reports that Western diet
# rewires gene-lipid associations, but only for its 35 ANCHOR genes, which are
# selected for sex-polarised zonation and include none of the genes we
# functionally validated. Do the validated genes show the same thing?
#
# Genes. Only two have an established causal link in the confirmatory n = 4
# knockdown round (2025-04-23). Scores are the matched-lipid ULMs of Table S19
# (TableS19_knockdown_efficiency_all_rounds.csv), all on the deduplicated lipids:
#   Cyp2c38  global network -3.39, p 8.3e-4, plus the in vivo hetKO (Fig 3H-K)
#   Mtmr11   male-PP network -7.19, p 4.5e-12 (Fig 5E-F, which prints -6.65: the
#            same lipids scored together with the unmatched ones at zero)
# Cyp2d9 is carried as a NEGATIVE CONTROL: it was knocked down in the same
# round and showed no concordance (0.72, p 0.47). Cyp2b9 and Sult3a1 are not
# validated and are left out.
#
# NOTE on Cyp2b9 and Sult3a1: Table S19 scores both, but neither siRNA lowered
# its target. Cyp2b9 rose 1.5-fold (-3.46, p 6.6e-4), and Sult3a1 is not
# expressed in these cells and its score changes sign between the rounds
# (-4.04 on 25 March, +2.13 on 23 April).
#
# Method. Deliberately NOT a reimplementation: this sources the repository's own
# intake and model code and its own correlation function, so the numbers are
# produced the same way as the published edges. Before reporting anything, it
# reproduces r_SD and r_WD for the 35 published anchor edges and stops if they
# do not match - that check is what makes the new numbers comparable.
#
# WHAT THIS CAN AND CANNOT SAY. Each correlation is over 7 mice (5 df), and the
# comparison is between two such correlations. Figure 6's own methods call the
# partner selection exploratory and state that the bootstrap bounds are not
# null-test p-values. This script therefore reports counts of edges meeting
# Figure 6's gained/lost thresholds, alongside the background rate over all
# eligible genes, so a reader can see whether the validated genes behave
# unusually. It does not test a hypothesis, and a difference from background
# here is a lead, not evidence.
#
# Outputs, in fcgl_paper/fig6_validated_genes/:
#   validated_gene_edges.csv   every gene x lipid x context edge for the three genes
#   rewiring_summary.csv       per gene x context counts vs the background rate
#   anchor_reproduction.csv    the control check against the published edges

repo <- FCGL_REPO
out_dir <- file.path(FCGL_REPO, "results/current/06_western_diet_and_gene_lipid_circuitry/fig6_validated_genes")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

old_wd <- setwd(repo)
source("scripts/core/wdsd_intake.R")
source("scripts/core/cf453_standalone.R")

# bootstraps are only used by the downstream resampling, which this script does
# not run; the model object itself is deterministic given the seed
a <- cf6_models(root = repo, seed = 20261102L, bootstraps = 1L)

stopifnot(nrow(a$metadata) == 28L, nrow(a$profile_metadata) == 56L)
cat(sprintf("modeled_rna %d x %d | lipid_matrix %d x %d\n",
            nrow(a$modeled_rna), ncol(a$modeled_rna),
            nrow(a$lipid_matrix), ncol(a$lipid_matrix)))

CONTEXTS <- list(
  female_PC = c("female", "PC"), female_PP = c("female", "PP"),
  male_PC   = c("male",   "PC"), male_PP   = c("male",   "PP")
)

# r for every gene in `genes` against every lipid, in one sex/diet/zone cell.
# cf6_cor() is the repository's own Pearson over the 7 mice of that cell.
cor_cell <- function(genes, sex, diet, zone) {
  mice <- a$metadata$mouse_id[a$metadata$sex == sex & a$metadata$diet == diet]
  pm <- a$profile_metadata
  profiles <- pm$profile_id[match(paste(mice, zone), paste(pm$mouse_id, pm$zone))]
  stopifnot(length(mice) == 7L, !anyNA(profiles))
  cf6_cor(a$modeled_rna[genes, profiles, drop = FALSE],
          a$lipid_matrix[, mice, drop = FALSE])
}


## ---- control: reproduce the published anchor edges -------------------------
#
# If this does not match, nothing below is comparable with Figure 6 and the
# script stops rather than reporting numbers that look like the paper's.

pub <- read.csv(fcgl_path("fcgl_paper/figure_source_data/cf453_rewiring_edges.csv"),
                stringsAsFactors = FALSE)
anchors <- sort(unique(pub$gene))
cat(sprintf("published edges: %d over %d anchor genes\n", nrow(pub), length(anchors)))
stopifnot(all(anchors %in% rownames(a$modeled_rna)))

chk <- do.call(rbind, lapply(names(CONTEXTS), function(ctx) {
  sex <- CONTEXTS[[ctx]][1]; zone <- CONTEXTS[[ctx]][2]
  rSD <- cor_cell(anchors, sex, "SD", zone)
  rWD <- cor_cell(anchors, sex, "WD", zone)
  p <- pub[pub$context == ctx, ]
  data.frame(context = ctx, gene = p$gene, lipid = p$lipid,
             r_SD_pub = p$r_SD, r_WD_pub = p$r_WD,
             r_SD_new = rSD[cbind(p$gene, p$lipid)],
             r_WD_new = rWD[cbind(p$gene, p$lipid)],
             stringsAsFactors = FALSE)
}))
chk$d_SD <- abs(chk$r_SD_new - chk$r_SD_pub)
chk$d_WD <- abs(chk$r_WD_new - chk$r_WD_pub)
cat(sprintf("anchor reproduction: %d edges, max |diff| SD %.3g, WD %.3g\n",
            nrow(chk), max(chk$d_SD, na.rm = TRUE), max(chk$d_WD, na.rm = TRUE)))
write.csv(chk, file.path(out_dir, "anchor_reproduction.csv"), row.names = FALSE)
stopifnot(!anyNA(chk$r_SD_new), !anyNA(chk$r_WD_new),
          max(chk$d_SD, na.rm = TRUE) < 1e-8,
          max(chk$d_WD, na.rm = TRUE) < 1e-8)
cat("control passed: the published anchor correlations reproduce exactly\n\n")


## ---- the validated genes ---------------------------------------------------

GENES <- c(Cyp2c38 = "validated (global network + in vivo hetKO)",
           Mtmr11  = "validated (prespecified male PP network)",
           Cyp2d9  = "negative control (knocked down, no concordance)")
missing <- setdiff(names(GENES), rownames(a$modeled_rna))
if (length(missing)) {
  # eligibility is "detected in >= 7 profiles and non-constant" (cf6_models)
  stop("not eligible in the CF453 model matrix: ", paste(missing, collapse = ", "))
}

# Figure 6's definitions, from cf453_rewiring METHODS.md:
#   gained: |r_SD| <= 0.4, |r_WD| >= 0.8, D|r| >= 0.5;  lost: diets reversed
gained <- function(rs, rw) abs(rs) <= 0.4 & abs(rw) >= 0.8 & (abs(rw) - abs(rs)) >= 0.5
lost   <- function(rs, rw) abs(rw) <= 0.4 & abs(rs) >= 0.8 & (abs(rs) - abs(rw)) >= 0.5

lipid_map <- unique(pub[, c("lipid", "lipid_label", "lipid_class")])

edges <- do.call(rbind, lapply(names(CONTEXTS), function(ctx) {
  sex <- CONTEXTS[[ctx]][1]; zone <- CONTEXTS[[ctx]][2]
  rSD <- cor_cell(names(GENES), sex, "SD", zone)
  rWD <- cor_cell(names(GENES), sex, "WD", zone)
  do.call(rbind, lapply(names(GENES), function(g) {
    data.frame(context = ctx, sex = sex, zone = zone, gene = g,
               lipid = colnames(rSD),
               r_SD = as.vector(rSD[g, ]), r_WD = as.vector(rWD[g, ]),
               stringsAsFactors = FALSE)
  }))
}))
edges$delta_abs_r <- abs(edges$r_WD) - abs(edges$r_SD)
edges$direction <- ifelse(gained(edges$r_SD, edges$r_WD), "gained",
                   ifelse(lost(edges$r_SD, edges$r_WD), "lost", "other"))
edges <- merge(edges, lipid_map, by = "lipid", all.x = TRUE)
edges$role <- GENES[edges$gene]
write.csv(edges[order(edges$gene, edges$context, -abs(edges$delta_abs_r)), ],
          file.path(out_dir, "validated_gene_edges.csv"), row.names = FALSE)


## ---- background rate over every eligible gene ------------------------------
#
# The comparator. Without it a count of "12 gained edges" means nothing: the
# thresholds are lenient enough at n = 7 that a typical gene produces some.

bg <- do.call(rbind, lapply(names(CONTEXTS), function(ctx) {
  sex <- CONTEXTS[[ctx]][1]; zone <- CONTEXTS[[ctx]][2]
  all_genes <- rownames(a$modeled_rna)
  rSD <- cor_cell(all_genes, sex, "SD", zone)
  rWD <- cor_cell(all_genes, sex, "WD", zone)
  g <- rowSums(gained(rSD, rWD), na.rm = TRUE)
  l <- rowSums(lost(rSD, rWD), na.rm = TRUE)
  n <- ncol(rSD)
  data.frame(context = ctx, gene = all_genes,
             n_lipids = n, n_gained = g, n_lost = l,
             pct_rewired = 100 * (g + l) / n, stringsAsFactors = FALSE)
}))
write.csv(bg, file.path(out_dir, "background_rewiring_per_gene.csv.gz"), row.names = FALSE)

summ <- do.call(rbind, lapply(names(CONTEXTS), function(ctx) {
  b <- bg[bg$context == ctx, ]
  do.call(rbind, lapply(names(GENES), function(g) {
    e <- edges[edges$context == ctx & edges$gene == g, ]
    ng <- sum(e$direction == "gained"); nl <- sum(e$direction == "lost")
    pct <- 100 * (ng + nl) / nrow(e)
    data.frame(
      context = ctx, gene = g, role = unname(GENES[g]),
      n_lipids = nrow(e), n_gained = ng, n_lost = nl, pct_rewired = round(pct, 2),
      bg_median_pct = round(median(b$pct_rewired), 2),
      bg_p90_pct = round(quantile(b$pct_rewired, 0.90), 2),
      # where this gene sits in the distribution of all eligible genes
      percentile = round(100 * mean(b$pct_rewired <= pct), 1),
      stringsAsFactors = FALSE)
  }))
}))
print(summ, row.names = FALSE)
write.csv(summ, file.path(out_dir, "rewiring_summary.csv"), row.names = FALSE)

cat(sprintf("\nwritten to %s\n", out_dir))
cat("NOTE: 7 mice per sex x diet arm (5 df). These are descriptive counts\n")
cat("against a background distribution, not a test of diet-dependent rewiring.\n")

setwd(old_wd)
