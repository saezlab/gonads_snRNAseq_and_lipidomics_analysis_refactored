### Figure 5 panels ###
#
# Sections in this file:
#   Fig. 5 - Sex-polarised zonation scatter (5A)
#   Fig. 5 - Selected genes per context (5B)
#   Fig. 5 - Lipid class associations with zonal RNA (5C)
#   Fig. 5 - Representative zonal gene-lipid subnetworks (5D)
#   Fig. 5 - Mtmr11 KD efficiency plot (5E)
#   Fig. 5 - Mtmr11 knockdown concordance, male periportal network (5F)
#
# Supplementary panels are in figure_s*.R. Each section loads its own libraries
# and data, so every section can be run on its own. There is no shared preamble.


### Fig. 5 - Sex-polarised zonation scatter (5A) ###
#
# Zonation t (periportal vs pericentral) in the ovary group (x) vs the testis
# group (y) for all 20,123 hepatocyte genes; data as the 2026-11-20 PI-meeting
# redraw. Coloured: the 173 selected genes (|sex x zone interaction t| > 4.4 and
# |zonation t| < 1 in the opposite gonadal group; shaded bands). t beyond
# +/-15 is drawn at +/-15. Aox3 (grey) is a zonation inversion, not selected.

## ---- locate this script's own directory ------------------------------------
## Replaces the dead absolute path /home/j083d/scripts/fcgl_paper (2026-12-08).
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
library(ggtext)

f5_dir <- file.path(FCGL_REPO, "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05")

## ---- place_labels(): collision-free label placement ----
# Places each label near its point so that neither the text nor its leader line
# touches any point, another label/leader or the panel edge. Works in inches at
# the final page size with real font metrics. p: the finished plot without
# labels; pts: all plotted points (x, y); lab: points to label (x, y, label);
# seg_pts: points the leader lines must avoid (default: all points).
# Several placement orders are tried (fixed seed) and the arrangement with the
# shortest total leader length is kept. Stops if no overlap-free arrangement
# exists.
place_labels <- function(p, pts, lab, width, height, fontsize = 18, family = "Arial",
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
  th <- grid::convertHeight(grid::grobHeight(grid::textGrob("Hg(", gp = gp)), "in", TRUE)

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
        r <- c(if (right) c0[1] else c0[1] - tw[k], if (right) c0[1] + tw[k] else c0[1], c0[2] - th / 2, c0[2] + th / 2)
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

tz <- read.csv(file.path(f5_dir, "t_table_zonation.csv")) %>%
  transmute(gene, x = portalova_vs_centralova, y = portaltestes_vs_centraltestes)
sel5 <- read.csv(file.path(f5_dir, "sex_specific_zonation_genes_summary.csv"))
stopifnot(nrow(tz) == 20123, nrow(sel5) > 1, all(abs(sel5$interaction_t) > 4.4))  # 173 at 4.4; 134 at 4.7 (22 Dec 2026)

ctx_cols <- c(
  "Ovaries pericentral" = "#bf2e2e", "Ovaries periportal" = "#ff6969",
  "Testes pericentral" = "#205cbc", "Testes periportal" = "#7ba7ff"
)
tz <- tz %>%
  mutate(
    category = sel5$category[match(gene, sel5$gene)],
    xc = pmax(pmin(x, 15), -15),
    yc = pmax(pmin(y, 15), -15)
  )
hit5 <- tz %>% filter(!is.na(category))
stopifnot(all(abs(ifelse(grepl("^Ovaries", hit5$category), hit5$y, hit5$x)) < 1))

lab5a <- c(
  "Cyp2b13" = "Ovaries pericentral", "Sult3a1" = "Ovaries pericentral", "Rnf170" = "Ovaries pericentral",
  "Setbp1" = "Ovaries periportal", "Fmo3" = "Ovaries periportal", "Stambpl1" = "Ovaries periportal",
  "Elovl3" = "Testes pericentral", "Kitl" = "Testes pericentral", "Esco2" = "Testes pericentral",
  "Cyp2u1" = "Testes periportal", "Grm8" = "Testes periportal", "Mtmr11" = "Testes periportal",
  "Aox3" = NA
)
labd <- tz %>% filter(gene %in% names(lab5a))
stopifnot(nrow(labd) == length(lab5a), identical(labd$category, unname(lab5a[labd$gene])))
labd$col <- ifelse(is.na(labd$category), "#b5b5b5", ctx_cols[labd$category])

# Final page size of this panel in the assembled figure (in). It was
# 165 x 165 mm with 16-20 pt type, placed at about 0.26 scale.
# Sized so that A, B and C share row 1: Figure 5 needs three rows to fit one
# page (five rows would be 306 mm against about 235 mm of usable height).
w5a <- 53 / 25.4
h5a <- 60 / 25.4
p5a <- ggplot(tz, aes(x = xc, y = yc)) +
  geom_point(colour = "#c8c8c8", size = 0.55, shape = 16) +
  annotate("rect", xmin = -15.6, xmax = 15.6, ymin = -1, ymax = 1, fill = "#e04848", alpha = 0.45) +
  annotate("rect", xmin = -1, xmax = 1, ymin = -15.6, ymax = 15.6, fill = "#4a7fd6", alpha = 0.45) +
  geom_point(data = hit5, aes(colour = category), size = 0.7, shape = 16) +
  scale_colour_manual(values = ctx_cols, guide = "none") +
  scale_x_continuous(breaks = c(-15, -7.5, 0, 7.5, 15), labels = c("−15", "", "0", "", "15")) +
  scale_y_continuous(breaks = c(-15, -7.5, 0, 7.5, 15), labels = c("−15", "", "0", "", "15")) +
  coord_cartesian(xlim = c(-15.6, 15.6), ylim = c(-15.6, 15.6), expand = FALSE, clip = "off") +
  labs(x = "**Female** zonation bias (t-value)", y = "**Male** zonation bias (t-value)") +
  fcgl_theme() +
  theme(
    axis.title.x = element_markdown(size = FCG$axis_title),
    axis.title.y = element_markdown(size = FCG$axis_title),
    plot.margin = margin(1, 2, 1, 1, "mm")
  )

# labels: text never touches a coloured point or another label/leader; leaders
# may cross the grey background (no fully clear space inside the cloud)
lp5a <- place_labels(
  p5a, data.frame(x = hit5$xc, y = hit5$yc),
  data.frame(x = labd$xc, y = labd$yc, label = labd$gene),
  width = w5a, height = h5a, fontsize = FCG$annot_dense, fontface = "italic",
  # clearances are absolute (inches), so they scale with the panel
  r_in = 0.010, pad_in = 0.012, seg_pad_in = 0.004, n_orders = 120,
  seg_pts = data.frame(x = 1e6, y = 1e6)
)
lp5a$col <- labd$col[match(lp5a$label, labd$gene)]
p5a <- p5a +
  geom_point(data = labd %>% filter(gene == "Aox3"), colour = "#b5b5b5", size = 0.9) +
  geom_segment(data = lp5a, aes(x = x, y = y, xend = sx, yend = ly), colour = lp5a$col, linewidth = 0.25) +
  geom_text(
    data = lp5a, aes(x = lx, y = ly, label = label, hjust = hjust),
    colour = lp5a$col, size = pt(FCG$annot_dense), family = "Arial", fontface = "italic", vjust = 0.5
  )

fcgl_save(p5a, "Fig5A_sex_polarised_zonation.pdf", w5a * 25.4, h5a * 25.4)


### Fig. 5 - Selected genes per context (5B) ###
#
# Number of selected sex-polarised zonation genes per context (threshold
# |interaction t| > 4.4), data as the 2026-11-20 PI-meeting redraw (173 genes).
# The correlation-matrix icons and arrows of the published panel are drawn in
# Illustrator.

library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

f5_dir <- file.path(FCGL_REPO, "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05")

cnt5b <- read.csv(file.path(f5_dir, "panel_source_data/Fig5B_selected_gene_counts.csv")) %>%
  filter(version == "revised_reoptimized")
stopifnot(nrow(cnt5b) == 4, sum(cnt5b$n_genes) == nrow(sel5))
cnt5b$context <- factor(cnt5b$context, levels = rev(c("OPP", "OPC", "TPC", "TPP"))) # top to bottom
cols5b <- c(OPP = "#ff6969", OPC = "#bf2e2e", TPC = "#205cbc", TPP = "#7ba7ff")

p5b <- ggplot(cnt5b, aes(x = n_genes, y = context, fill = context)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = n_genes), hjust = 1.15, colour = "white", size = pt(FCG$annot_small), family = "Arial") +
  scale_fill_manual(values = cols5b, guide = "none") +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100), labels = c("0", "", "100"), expand = c(0, 0)) +
  labs(x = "Gene no.", y = NULL) +
  fcgl_theme() +
  theme(
    axis.text.y = element_blank(), axis.ticks.y = element_blank(),
    plot.margin = margin(1, 2, 1, 1, "mm")
  )

# Final page size of this panel in the assembled figure (mm). It was
# 76 x 165 mm with 16-20 pt type.
fcgl_save(p5b, "Fig5B_selected_gene_counts.pdf", 18, 60)


### Fig. 5 - Lipid class associations with zonal RNA (5C) ###
#
# For each of the 20 manuscript lipid classes, whole-liver lipid species are
# split by the sign of the ovary-vs-testis abundance contrast (top: higher in
# ovaries; bottom: higher in testes). Stacked bars: fraction of species with a
# gene-lipid pair at |r| >= 0.65 to pericentral RNA only, periportal RNA only,
# both, or neither (data as the 2026-11-20 PI-meeting redraw; 1,069 species in
# total, of which the 1,048 in the 20 displayed classes are shown).
# Middle strip: per-species gonadal sex bias (limma t, ovaries vs testes; the
# saved Testes vs Ovaries t is sign-reversed), clamped at +/-20.
# (Before the 22 December deduplication, Workflow 49, this read 1,254 species in
# total and 1,232 in the 20 displayed classes. The 29 classes of the saved
# proportions and the 20 the panel draws are unchanged; only the species counts
# moved. Both numbers were re-measured from the saved panel source data,
# 23 December 2026.)

library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(patchwork)

f5_dir <- file.path(FCGL_REPO, "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05")
f1_dir <- file.path(FCGL_REPO, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic")

cls_order <- read.csv(file.path(f1_dir, "enrichment/lipid_class_enrichment_gonadal.csv"))$lipid_class
prop5c <- read.csv(file.path(f5_dir, "panel_source_data/Fig5C_faithful_butterfly_proportions.csv")) %>%
  filter(version == "revised")
stopifnot(length(cls_order) == 20, sum(prop5c$count) == 1069) # all classes (was 1254)
prop5c <- prop5c %>%
  filter(lipid_class %in% cls_order) %>%
  mutate(
    lipid_class = factor(lipid_class, levels = cls_order),
    zonation = factor(zonation, levels = c("no_association", "both", "periportal", "pericentral"))
  )
stopifnot(sum(prop5c$count) == 1048) # species in the 20 displayed classes (was 1232)
stopifnot(all(abs(tapply(prop5c$proportion, interaction(prop5c$gonad_bias, prop5c$lipid_class, drop = TRUE), sum) - 1) < 1e-9))

memb <- read.csv(file.path(f5_dir, "panel_source_data/Fig5C_lipid_species_membership.csv")) %>%
  filter(version == "revised", lipid_class %in% cls_order)
stopifnot(nrow(memb) == 1048, !anyDuplicated(memb$lipid)) # was 1232
e1 <- new.env()
load(file.path(f1_dir, "ttop_full_list.RData"), envir = e1)
tt_sex <- e1$ttop_full_list[["Testes vs Ovaries"]]
if (!is.data.frame(tt_sex)) tt_sex <- tt_sex[[1]] # stored as a one-element list
strip5c <- memb %>%
  mutate(
    t = -tt_sex$t[match(lipid, tt_sex$ID)],
    lipid_class = factor(lipid_class, levels = cls_order)
  )
stopifnot(!any(is.na(strip5c$t)), all((strip5c$t > 0) == (strip5c$gonad_bias == "Ovaries")))
strip5c$tc <- pmax(pmin(strip5c$t, 20), -20)

fill5c <- c(
  "Ovaries.pericentral" = "#bf2e2e", "Ovaries.periportal" = "#ff6969",
  "Testes.pericentral" = "#205cbc", "Testes.periportal" = "#7ba7ff",
  "Ovaries.both" = "#bdbdbd", "Testes.both" = "#bdbdbd",
  "Ovaries.no_association" = "white", "Testes.no_association" = "white"
)
prop5c$key <- paste(prop5c$gonad_bias, prop5c$zonation, sep = ".")

# Final page size of this panel in the assembled figure (mm). It was
# 254 x 190 mm with 14.4-18 pt type, placed at about 0.3 scale.
W5C <- 70; H5C <- 52

theme5c <- fcgl_theme() +
  theme(
    # 20 rotated class labels across 70 mm: they touch at 7 pt
    axis.text = element_text(size = FCG$annot_dense, colour = "black"),
    axis.line = element_blank(),
    legend.position = "none"
  )

bars5c <- function(side) {
  d <- prop5c %>% filter(gonad_bias == side)
  # stack order (from the 0 line outwards): PC, PP, both, none
  p <- ggplot(d, aes(x = lipid_class, y = proportion, fill = key, group = zonation)) +
    geom_col(width = 0.78, colour = "black", linewidth = 0.15, position = position_stack(reverse = FALSE)) +
    scale_fill_manual(values = fill5c) +
    scale_x_discrete(drop = FALSE, position = "top") +
    labs(x = NULL, y = NULL) +
    theme5c
  if (side == "Ovaries") {
    p + scale_y_continuous(position = "right", breaks = c(0, 1), expand = c(0, 0)) +
      coord_cartesian(ylim = c(0, 1.001)) +
      theme(axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5), axis.ticks.x.top = element_blank())
  } else {
    p + scale_y_reverse(position = "right", breaks = c(0, 1), expand = c(0, 0)) +
      coord_cartesian(ylim = c(1.001, 0)) +
      theme(axis.text.x.top = element_blank(), axis.ticks.x.top = element_blank())
  }
}

strip_p <- ggplot(strip5c, aes(x = lipid_class, y = tc, colour = gonad_bias)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25) +
  geom_point(position = position_jitter(width = 0.22, height = 0, seed = 1), size = 0.45, shape = 16) +
  scale_colour_manual(values = c(Ovaries = "#e04848", Testes = "#4a7fd6")) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(limits = c(-20, 20), breaks = c(-20, 20), labels = c("−20", "20")) +
  labs(x = NULL, y = "Gonadal\nsex bias") +
  theme5c +
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    axis.line.y = element_line(linewidth = 0.3), axis.title.y = element_text(size = FCG$annot_small)
  )

legend5c <- ggplot(data.frame(k = factor(c("PC- and PP-associated", "No association"), levels = c("PC- and PP-associated", "No association")), x = 1, y = 1), aes(x, y, fill = k)) +
  geom_tile(colour = "black", linewidth = 0.15, width = 0, height = 0) +
  scale_fill_manual(values = c("#bdbdbd", "white"), name = NULL) +
  guides(fill = guide_legend(override.aes = list(width = 1, height = 1), nrow = 1)) +
  theme_void(base_size = FCG$annot_dense, base_family = "Arial") +
  theme(legend.text = element_text(size = FCG$annot_dense),
        legend.key.size = unit(2.6, "mm"),
        legend.position = "inside", legend.position.inside = c(0.5, 0.5))

side_title <- ggplot() +
  annotate("text", x = 0, y = 0, label = "Proportion of lipid species", angle = -90, size = pt(FCG$annot_small), family = "Arial") +
  coord_cartesian(clip = "off") +
  theme_void()

p5c <- (bars5c("Ovaries") + side_title + strip_p + bars5c("Testes") + legend5c + plot_spacer()) +
  plot_layout(ncol = 2, widths = c(1, 0.07), heights = c(1, 0.5, 1, 0.12), design = "
AB
CB
EB
GH
")

fcgl_save(p5c, "Fig5C_lipid_class_zonal_associations.pdf", W5C, H5C)


### Fig. 5 - Representative zonal gene-lipid subnetworks (5D) ###
#
# For one selected gene per context, its strongest lipid partners at
# |Pearson r| >= 0.65 (up to six, ranked by |r|) in the matching gonadal group
# and RNA zone; data as the 2026-11-20 PI-meeting redraw. Solid edges: positive
# r; dashed: negative r. Geometry, fonts and line weights match Fig. 6E (same
# page width), with a gap between the upper and lower subnetworks for the
# zonation wedges drawn in Illustrator. Also written as SVG with one text object
# per label (see Fig. 6E).

library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(ggforce)

f5_dir <- file.path(FCGL_REPO, "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05")
panel_dir <- fcgl_path("fcgl_paper/figure_panels")

# wrap long lipid names onto two lines after a ";", "_" or ":" (as Fig. 6E)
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

# geometry as Fig. 6E. coord_fixed ties one data unit to one inch, so the whole
# panel is scaled by a single factor: S5D shrinks the geometry until the box
# text prints at FCG$annot. The layout is unchanged, just at the page size.
S5D <- FCG$annot / 19.5   # 19.5 pt was the old box-label size

bw <- 2.05 * S5D  # box width
bh <- 1.15 * S5D  # box height
gap <- 0.1 * S5D  # gap between boxes
dy <- 2.0 * S5D   # gene centre to first box-row centre
W5D <- 13.25 * S5D; H5D <- 11.65 * S5D # page size (in) = plot extent
nets5d <- list(
  list(gene = "Fmo3", ctx = "OPP", col = "#ff6969", cx = 3.3 * S5D, cy = 11.03 * S5D),
  list(gene = "Mtmr11", ctx = "TPP", col = "#7ba7ff", cx = 9.95 * S5D, cy = 11.03 * S5D),
  list(gene = "Sult3a1", ctx = "OPC", col = "#bf2e2e", cx = 3.3 * S5D, cy = 4.8 * S5D),
  list(gene = "Kitl", ctx = "TPC", col = "#205cbc", cx = 9.95 * S5D, cy = 4.8 * S5D)
)

nodes <- list(); edges <- list(); genes <- list()
for (nt in nets5d) {
  d <- read.csv(file.path(f5_dir, "panel_source_data", sprintf("Fig5D_%s_%s.csv", nt$gene, nt$ctx)))
  d <- d[order(-abs(d$r_new)), ]
  stopifnot(nrow(d) <= 6, all(abs(d$r_new) >= 0.65), length(unique(d$n_animals)) == 1)
  slot_x <- nt$cx + c(-1, 0, 1, -1, 0, 1) * (bw + gap)
  slot_y <- nt$cy - dy - c(0, 0, 0, 1, 1, 1) * (bh + gap)
  k <- seq_len(nrow(d))
  nodes[[nt$gene]] <- data.frame(
    x = slot_x[k], y = slot_y[k], label = sapply(d$lipid, wrap_lipid), col = nt$col
  )
  edges[[nt$gene]] <- data.frame(
    x = nt$cx, y = nt$cy - 0.3 * S5D, xend = slot_x[k], yend = slot_y[k] + bh / 2,
    neg = d$r_new < 0
  )
  genes[[nt$gene]] <- data.frame(x = nt$cx, y = nt$cy, gene = nt$gene, col = nt$col)
}
nodes <- bind_rows(nodes); edges <- bind_rows(edges); genes <- bind_rows(genes)

key5d <- data.frame(x = c(0.3, 4.3) * S5D, xend = c(1.1, 5.1) * S5D, y = 0.5 * S5D,
  neg = c(FALSE, TRUE), lab = c("positive r", "negative r"))

p5d <- ggplot() +
  geom_segment(data = edges, aes(x = x, y = y, xend = xend, yend = yend, linetype = neg), linewidth = 0.25, colour = "black") +
  geom_segment(data = key5d, aes(x = x, y = y, xend = xend, yend = y, linetype = neg), linewidth = 0.25, colour = "black") +
  geom_text(data = key5d, aes(x = xend + 0.15 * S5D, y = y, label = lab), hjust = 0, size = pt(FCG$annot), family = "Arial") +
  scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "22"), guide = "none") +
  geom_tile(data = nodes, aes(x = x, y = y, fill = col), width = bw, height = bh, colour = "grey15", linewidth = 0.15) +
  geom_text(data = nodes, aes(x = x, y = y, label = label), colour = "white", size = pt(FCG$annot), family = "Arial", lineheight = 0.9) +
  geom_ellipse(data = genes, aes(x0 = x, y0 = y, a = 1.05 * S5D, b = 0.36 * S5D, angle = 0, fill = col), colour = "grey15", linewidth = 0.15) +
  geom_text(data = genes, aes(x = x, y = y, label = gene), colour = "white", size = pt(FCG$axis_title), family = "Arial", fontface = "italic") +
  scale_fill_identity() +
  coord_fixed(xlim = c(0, W5D), ylim = c(0, H5D), expand = FALSE) +
  theme_void(base_family = "Arial")

ggsave(file.path(panel_dir, "Fig5D_zonal_subnetworks.pdf"), p5d,
  width = W5D, height = H5D, units = "in", device = cairo_pdf
)

# SVG with one text object per label (lines as <tspan>s); 1 in = 72 pt
X <- function(x) round(x * 72, 2)
Y <- function(y) round((H5D - y) * 72, 2)
esc <- function(s) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", s)))
lw_pt <- function(lw) round(lw * 72.27 / 25.4 * 0.75 * 72 / 72.27, 2) # ggplot linewidth -> pt
dash <- function(neg, lw) ifelse(neg, sprintf(' stroke-dasharray="%s %s"', 2 * lw_pt(lw), 2 * lw_pt(lw)), "")
svg_text <- function(x, y, label, size, fill = "black", anchor = "middle", style = "normal", lh = 1.05) {
  lines <- strsplit(label, "\n", fixed = TRUE)[[1]]
  n <- length(lines)
  first_dy <- -(n - 1) / 2 * lh + 0.35
  tsp <- vapply(seq_len(n), function(i) {
    sprintf('<tspan x="%s" dy="%sem">%s</tspan>', X(x), if (i == 1) round(first_dy, 3) else lh, esc(lines[i]))
  }, "")
  sprintf('<text x="%s" y="%s" stroke="none" font-family="Arial" font-size="%s" font-style="%s" fill="%s" text-anchor="%s">%s</text>',
    X(x), Y(y), size, style, fill, anchor, paste(tsp, collapse = ""))
}
svg <- c(
  '<?xml version="1.0" encoding="UTF-8"?>',
  sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%sin" height="%sin" viewBox="0 0 %s %s">', W5D, H5D, X(W5D), X(H5D)),
  sprintf('<rect x="0" y="0" width="%s" height="%s" fill="white" stroke="none"/>', X(W5D), X(H5D)),
  '<g id="edges">',
  sprintf('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="#000000" stroke-width="%s"%s/>',
    X(edges$x), Y(edges$y), X(edges$xend), Y(edges$yend), lw_pt(0.25), dash(edges$neg, 0.7)),
  '</g>', '<g id="lipid_boxes">',
  sprintf('<rect x="%s" y="%s" width="%s" height="%s" fill="%s" stroke="#262626" stroke-width="%s"/>',
    X(nodes$x - bw / 2), Y(nodes$y + bh / 2), X(bw), X(bh), nodes$col, lw_pt(0.15)),
  '</g>', '<g id="lipid_labels">',
  mapply(function(x, y, l) svg_text(x, y, l, FCG$annot, fill = "white", lh = 0.9), nodes$x, nodes$y, nodes$label),
  '</g>', '<g id="genes">',
  sprintf('<ellipse cx="%s" cy="%s" rx="%s" ry="%s" fill="%s" stroke="#262626" stroke-width="%s"/>',
    X(genes$x), Y(genes$y), X(1.05 * S5D), X(0.36 * S5D), genes$col, lw_pt(0.15)),
  mapply(function(x, y, l) svg_text(x, y, l, FCG$axis_title, fill = "white", style = "italic"), genes$x, genes$y, genes$gene),
  '</g>', '<g id="key">',
  sprintf('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="#000000" stroke-width="%s"%s/>',
    X(key5d$x), Y(key5d$y), X(key5d$xend), Y(key5d$y), lw_pt(0.25), dash(key5d$neg, 0.7)),
  mapply(function(x, y, l) svg_text(x, y, l, FCG$annot, anchor = "start"), key5d$xend + 0.15 * S5D, key5d$y, key5d$lab),
  '</g>', '</svg>'
)
# the labels contain non-ASCII characters (e.g. arrows, minus signs): convert
# to UTF-8 and write the bytes unchanged, matching the XML declaration whatever
# the session locale
svg_con <- file(file.path(panel_dir, "Fig5D_zonal_subnetworks.svg"), open = "wb")
writeLines(enc2utf8(svg), svg_con, useBytes = TRUE)
close(svg_con)


### Fig. 5 - Mtmr11 KD efficiency plot (5E) ###

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(dplyr)

data <- read.csv(
  fcgl_path("fcgl_paper/primary_heps_rnaseq/20250423transfections/merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE,
  header = FALSE
)

groups <- as.character(unlist(data[1, -1]))
samples <- as.character(unlist(data[2, -1]))

counts <- data[-c(1, 2), -1]
rownames(counts) <- as.character(unlist(data[-c(1, 2), 1]))
colnames(counts) <- samples

# read.csv with header = FALSE gives character columns: convert to numeric
counts_mat <- as.matrix(counts)
mode(counts_mat) <- "numeric"
stopifnot(!anyNA(counts_mat), all(counts_mat == round(counts_mat))) # raw counts


coldata <- data.frame(
  sample = samples,
  condition = trimws(groups),
  row.names = samples,
  stringsAsFactors = FALSE
)

gene <- "Mtmr11"

if (!(gene %in% rownames(counts_mat))) {
  stop("Gene not found in rownames(counts_mat): ", gene)
}

gene_lc <- tolower(gene)
keep_levels <- c("neg2", gene_lc)

plot_df <- data.frame(
  sample = colnames(counts_mat),
  condition = tolower(coldata[colnames(counts_mat), "condition"]),
  counts = as.numeric(counts_mat[gene, , drop = TRUE]), # raw counts, as in the published panel
  stringsAsFactors = FALSE
) %>%
  filter(condition %in% keep_levels) %>%
  mutate(
    # unify x-axis: neg2 vs KD
    condition = ifelse(condition == "neg2", "neg2", "KD"),
    condition = factor(condition, levels = c("neg2", "KD")),
    norm_expr = counts / max(counts) # relative to the highest sample
  )

wt <- wilcox.test(norm_expr ~ condition, data = plot_df, exact = FALSE)
pval <- signif(wt$p.value, 3)

# drawn in the style of Fig. 3E
ann_df <- data.frame(
  label = sprintf("italic(p)~'='~'%.2f'", pval), # plotmath: italic p
  x1 = 1, x2 = 2, x = 1.5,
  y_tip = 1.08, y_line = 1.13, y_text = 1.17
)

fill_col <- "#7ba7ff" # TPP (male periportal) colour: Mtmr11 is the TPP gene in 5D

p5e <- ggplot(plot_df, aes(x = condition, y = norm_expr)) +
  geom_boxplot(
    fill = fill_col,
    width = 0.55,
    outlier.shape = NA,
    color = "black",
    linewidth = 0.25
  ) +
  geom_point(
    position = position_jitter(width = 0.08, height = 0, seed = 1),
    size = 0.95,
    shape = 16
  ) +
  # significance bracket
  geom_segment(
    data = ann_df, aes(x = x1, xend = x2, y = y_line, yend = y_line),
    inherit.aes = FALSE, linewidth = 0.25
  ) +
  geom_segment(
    data = rbind(transform(ann_df, xb = x1), transform(ann_df, xb = x2)),
    aes(x = xb, xend = xb, y = y_tip, yend = y_line),
    inherit.aes = FALSE, linewidth = 0.25
  ) +
  geom_text(
    data = ann_df, aes(x = x, y = y_text, label = label),
    inherit.aes = FALSE, parse = TRUE, size = pt(FCG$annot), vjust = 0, family = "Arial"
  ) +
  # gene name under the panel, coloured like the box
  annotate("text",
    x = 1.5, y = -0.3, label = gene, colour = fill_col,
    size = pt(FCG$annot), fontface = "bold.italic", family = "Arial"
  ) +
  scale_x_discrete(labels = c(neg2 = "Ctrl", KD = "KD")) +
  scale_y_continuous(breaks = c(0, 1), expand = expansion(mult = c(0.03, 0.03))) +
  # limits set on the coordinates so the bracket and gene name are not dropped
  coord_cartesian(ylim = c(0, 1), clip = "off") +
  labs(y = "Gene expression\n(max-normalised)", x = NULL) +
  fcgl_theme() +
  theme(
    legend.position = "none",
    # margins were points on an 81 mm canvas; scaled to this one
    plot.margin = margin(t = 19, r = 3, b = 16, l = 3)
  )

# Final page size of this panel in the assembled figure (mm). It was
# 81 x 127 mm with 17.6-22 pt type.
fcgl_save(p5e, "Fig5E_KD_efficiency_Mtmr11.pdf", 26, 40)


### Fig. 5 - Mtmr11 knockdown concordance, male periportal network (5F) ###
#
# x: Mtmr11-lipid Pearson r in periportal hepatocytes of the 22 testis-bearing
# FCG mice (prespecified male periportal network); y: limma t for Mtmr11 siRNA
# vs control lipid changes in primary hepatocytes (4 replicates each); 325
# matched lipid species. Data and ULM score (-6.65) as the 2026-11-20 PI-meeting
# redraw (ULM uses all 554 knockdown lipids, unmatched with zero weight; its p
# value treats lipids as independent and is descriptive). t beyond +/-15 is
# drawn at +/-15. Layout as Fig. 3F-G.
# (Before the 22 December deduplication, Workflow 49, this read 345 matched
# species, ULM -6.79 and 661 knockdown lipids. The three counts were re-measured
# from Mtmr11_male_PP_prespecified_source.csv and _ULM.csv, 23 December 2026;
# the score is printed from the file, not typed, so only the comment moved.)

library(dplyr)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(ggtext)

# Final page size of this panel in the assembled figure (mm). It was
# 165 x 198 mm with 16-20 pt type, placed at about 0.29 scale.
W5F <- 50; H5F <- 58

f7_dir <- file.path(FCGL_REPO, "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07")

## ---- place_labels(): collision-free label placement ----
# Places each label near its point so that neither the text nor its leader line
# touches any point, the fit band, the ULM box, another label/leader or the
# panel edge. Works in inches at the final page size with real Arial metrics.
# p: the finished plot without labels; pts: all plotted points (x, y);
# lab: points to label (x, y, label); box: the ULM score box as drawn by
# annotate("label", hjust = 0.5, vjust = 1), given as list(x, y, label,
# lineheight, pad_pt). Several placement orders are tried (fixed seed) and the
# arrangement with the shortest total leader length is kept. Stops if no
# overlap-free arrangement exists.
place_labels <- function(p, pts, lab, width, height, fontsize = 18, family = "Arial",
                         box = NULL, r_in = 0.055, pad_in = 0.06, seg_pad_in = 0.015,
                         n_orders = 40) {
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
  gp <- grid::gpar(fontfamily = family, fontsize = fontsize)
  tw <- sapply(lab$label, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "in", TRUE))
  th <- grid::convertHeight(grid::grobHeight(grid::textGrob("Hg(", gp = gp)), "in", TRUE)

  b <- ggplot_build(p)
  xr <- b$layout$panel_params[[1]]$x.range
  yr <- b$layout$panel_params[[1]]$y.range
  X <- function(x) (x - xr[1]) / diff(xr) * pw
  Y <- function(y) (y - yr[1]) / diff(yr) * ph
  P <- cbind(X(pts$x), Y(pts$y))

  # fit band (from geom_smooth), in inches
  sm <- b$data[[which(sapply(p$layers, function(l) inherits(l$geom, "GeomSmooth")))]]
  band <- data.frame(x = X(sm$x), lo = Y(sm$ymin) - pad_in, hi = Y(sm$ymax) + pad_in)
  band_hits_rect <- function(r) {
    if (r[2] < min(band$x) || r[1] > max(band$x)) return(FALSE)
    sx <- seq(max(r[1], min(band$x)), min(r[2], max(band$x)), length.out = 30)
    any(approx(band$x, band$hi, sx)$y >= r[3] & approx(band$x, band$lo, sx)$y <= r[4])
  }
  band_hits_seg <- function(a, c) {
    s <- seq(0, 1, length.out = 60)
    sx <- a[1] + s * (c[1] - a[1]); sy <- a[2] + s * (c[2] - a[2])
    i <- sx >= min(band$x) & sx <= max(band$x)
    any(i) && any(sy[i] >= approx(band$x, band$lo, sx[i])$y & sy[i] <= approx(band$x, band$hi, sx[i])$y)
  }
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
  boxr <- NULL
  if (!is.null(box)) {
    bg <- grid::textGrob(box$label, gp = grid::gpar(fontfamily = family, fontsize = fontsize, lineheight = box$lineheight))
    bw <- grid::convertWidth(grid::grobWidth(bg), "in", TRUE) + 2 * box$pad_pt / 72
    bh <- grid::convertHeight(grid::grobHeight(bg), "in", TRUE) + 2 * box$pad_pt / 72
    boxr <- c(X(box$x) - bw / 2, X(box$x) + bw / 2, Y(box$y) - bh, Y(box$y)) + c(-1, 1, -1, 1) * pad_in
  }

  # all overlap-free candidate positions for one label, nearest first, ignoring other labels
  candidates <- function(k) {
    a <- c(X(lab$x[k]), Y(lab$y[k]))
    near <- sqrt((P[, 1] - a[1])^2 + (P[, 2] - a[2])^2) < 2.2 * r_in # own marker and markers touching it
    others <- P[!near, , drop = FALSE]
    out <- list()
    for (d in seq(0.18, 3.5, by = 0.04)) {
      for (ang in seq(0, 350, by = 10) * pi / 180) {
        u <- c(cos(ang), sin(ang))
        c0 <- a + d * u
        right <- u[1] >= -1e-9
        r <- c(if (right) c0[1] else c0[1] - tw[k], if (right) c0[1] + tw[k] else c0[1], c0[2] - th / 2, c0[2] + th / 2)
        rp <- r + c(-1, 1, -1, 1) * pad_in
        if (rp[1] < 0 || rp[2] > pw || rp[3] < 0 || rp[4] > ph) next
        if (any(rect_pt_dist(rp, P) < r_in)) next
        s0 <- a + 2.2 * r_in * u # leader starts outside the marker cluster
        if (any(seg_pt_dist(s0, c0, others) < r_in + seg_pad_in)) next
        if (band_hits_rect(rp) || band_hits_seg(s0, c0)) next
        if (!is.null(boxr) && (rects_overlap(rp, boxr) || seg_hits_rect(s0, c0, boxr))) next
        out[[length(out) + 1]] <- list(a = a, s0 = a + r_in * u, c0 = c0, r = rp, d = d, hjust = if (right) 0 else 1)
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

  # back to data units; the leader runs from the marker edge to just short of the text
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

pts5f <- read.csv(file.path(f7_dir, "Mtmr11_male_PP_prespecified_source.csv"))
st5f <- read.csv(file.path(f7_dir, "Mtmr11_male_PP_prespecified_ULM.csv"))
stopifnot(nrow(pts5f) == 325, st5f$n_lipids == 325, all(pts5f$n_animals == 22)) # was 345
pts5f <- pts5f %>% mutate(x = r, y = pmax(pmin(KD_t, 15), -15))

col5f <- "#7ba7ff"
lab5f <- pts5f %>% filter(lipid %in% c("BMP(22:6_22:6)", "PC(18:0_18:1)", "PI(18:0_18:1)", "PI(36:1)", "PS(18:0_18:1)"))
stopifnot(nrow(lab5f) == 5)
box5f <- sprintf("ULM score\n%s", signif(st5f$score, 2))
gene5f <- sprintf("<i style='color:%s'>Mtmr11</i>", col5f)

p5f <- ggplot(pts5f, aes(x = x, y = y)) +
  geom_point(colour = col5f, size = 0.8, shape = 16) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "grey35", fill = "grey55", alpha = 0.55, linewidth = 0.3) +
  annotate(
    "label",
    x = 0.48, y = 15.6, label = box5f, hjust = 0.5, vjust = 1, size = pt(FCG$annot_small),
    family = "Arial", lineheight = 0.95, label.r = unit(0, "pt"), label.padding = unit(2, "pt")
  ) +
  scale_x_continuous(breaks = c(-0.7, -0.35, 0, 0.35, 0.7), labels = c("−0.7", "", "0", "", "0.7")) +
  scale_y_continuous(breaks = c(-15, -7.5, 0, 7.5, 15), labels = c("−15", "", "0", "", "15")) +
  coord_cartesian(xlim = c(-0.75, 0.75), ylim = c(-18.5, 16), clip = "off") +
  labs(
    x = paste0(gene5f, " in vivo association<br>(correlation coefficient)"),
    y = paste0(gene5f, " in vitro<br>knockdown effect (t-value)")
  ) +
  fcgl_theme() +
  theme(
    axis.title.x = element_markdown(lineheight = 1.1, size = FCG$axis_title),
    axis.title.y = element_markdown(lineheight = 1.1, size = FCG$axis_title)
  )

lp5f <- place_labels(
  p5f, pts5f[, c("x", "y")], data.frame(x = lab5f$x, y = lab5f$y, label = lab5f$lipid),
  width = W5F / 25.4, height = H5F / 25.4, fontsize = FCG$annot_small,
  box = list(x = 0.48, y = 15.6, label = box5f, lineheight = 0.95, pad_pt = 2),
  # clearances are absolute (inches), so they scale with the panel
  r_in = 0.010, pad_in = 0.010, seg_pad_in = 0.003, n_orders = 150
)
p5f <- p5f +
  geom_segment(data = lp5f, aes(x = x, y = y, xend = sx, yend = ly), colour = col5f, linewidth = 0.25) +
  geom_text(
    data = lp5f, aes(x = lx, y = ly, label = label, hjust = hjust),
    colour = col5f, size = pt(FCG$annot_small), family = "Arial", vjust = 0.5
  )

fcgl_save(p5f, "Fig5F_Mtmr11_KD_concordance.pdf", W5F, H5F)
