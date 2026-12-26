### Figure 1 panels ###
#
# Sections in this file:
#   Fig. 1 - Lipidomic PCA by gonadal sex (1B)
#   Fig. 1 - FCG vs gonadectomy lipid gonadal sex bias (1C)
#   Fig. 1 - Lipid class gonadal sex bias strip plot (1D)
#   Fig. 1 - Carbon number vs double bonds logFC tiles for SM, BMP, PG, TG (1E-1H)
#   Fig. 1 - Human plasma lipidome comparison (1J-L)
#
# Panels 1A and 1I are schematics (not generated here); 1I is the cartoon of how
# the mouse and human comparison is made. Panels 1B-1H are redrawn from the
# analysis repository results (gonads_snRNAseq_and_lipidomics_analysis_refactored,
# results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis; workflow 03).
#
# Supplementary panels are in figure_s*.R. Each section loads its own libraries
# and data, so every section can be run on its own. There is no shared preamble.


### Fig. 1 - Lipidomic PCA by gonadal sex (1B) ###
#
# PCA of the FCG liver lipidome, recomputed exactly as in Aurelien's workflow
# 03_fcg_lipidomic_analysis.R (step 2, nicePCA): log2 of
# fcg_liver_csb126_matrix.csv, samples restricted to the 43 mice that also
# have snRNA-seq (21 ovaries, 22 testes), prcomp(center = TRUE, scale. = FALSE)
# on all 1,069 lipids. Explained variance must be PC1 39.16%, PC2 15.69%.
#
# 2026-12-23: the input was repointed from the superseded
# data/metabolomics/Lipid_data_file_JPC_cleaned.csv (1,254 features) to the
# canonical data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv
# (1,069 features), which the 22 December deduplication (Workflow 49) made the
# matrix every saved result is now fitted on. The two files have the same
# layout, so only the path changed; every count below was re-measured on the
# new matrix. The old explained variance was PC1 38.37%, PC2 15.84% (as printed
# in Aurelien's pca/pca_lipidomic_gonadal_type.pdf, drawn on the 1,254 features).
# Red = gonadal female (ovaries), blue = gonadal male (testes).
# The assembled panel's y range (about -13 to 17) hid 3 of the 43 mice
# (PC2 = 32.3, -23.2, -24.6); here all 43 are drawn. Set crop_to_assembled to
# TRUE to reproduce the old crop.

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
library(readr)
library(readxl)
library(ggplot2)
library(ggtext)

# ggplot2 linewidth -> stroke width in points. R's lwd unit is 1/96 in and ggplot2
# passes lwd = linewidth * .pt, so one linewidth unit draws .pt * 0.75 = 2.134 pt.
# Verified against the cairo_pdf output: linewidth 0.3 emits "0.640187 w".
pt_lw <- function(pt) pt / (.pt * 0.75)

repo_1b <- FCGL_REPO
crop_to_assembled <- FALSE

## ---- data (load_lipidomic_data() + load_metadata() of workflow 03) ----
lip1b <- as.data.frame(read_csv(file.path(repo_1b, "data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv"), show_col_types = FALSE))
rownames(lip1b) <- lip1b[["Unnamed: 0"]]
lip1b <- log2(as.data.frame(t(lip1b[, -1])))
names(lip1b) <- gsub("-", "_", gsub("-0", "-", names(lip1b)))

meta1b <- as.data.frame(read_excel(file.path(repo_1b, "data/Suppl_Table_1_OverviewData.xlsx")))[, 2:5]
names(meta1b)[1] <- "sample"

# 48 lipidomic mice -> the 43 shared with the RNA cohort
rna_mice_1b <- unique(gsub("-", "_", read.csv(file.path(repo_1b, "data/RNA/meta_data_df.csv"))$sample_name))
lip1b <- lip1b[, colnames(lip1b) %in% rna_mice_1b & colnames(lip1b) %in% meta1b$sample]
meta1b <- meta1b[match(colnames(lip1b), meta1b$sample), ]
stopifnot(ncol(lip1b) == 43, nrow(lip1b) == 1069, all(is.finite(as.matrix(lip1b))))

## ---- PCA (nicePCA: centred, not scaled) ----
pca1b <- prcomp(t(lip1b[complete.cases(lip1b), ]), center = TRUE, scale. = FALSE)
expl1b <- 100 * pca1b$sdev^2 / sum(pca1b$sdev^2)
stopifnot(round(expl1b[1], 2) == 39.16, round(expl1b[2], 2) == 15.69)

d1b <- data.frame(
  sample = colnames(lip1b),
  pc1 = pca1b$x[, 1],
  pc2 = pca1b$x[, 2],
  gonad = meta1b$gonadal_type
)
stopifnot(sum(d1b$gonad == "Ovaries") == 21, sum(d1b$gonad == "Testes") == 22)
if (crop_to_assembled) d1b <- filter(d1b, pc2 > -13, pc2 < 17)

minus <- function(v) sub("^-", "−", format(v, trim = TRUE))

p1b <- ggplot(d1b, aes(x = pc1, y = pc2, colour = gonad)) +
  geom_point(size = 1.9, shape = 16) +
  scale_colour_manual(values = c(Ovaries = "#e54141", Testes = "#4173d8"), guide = "none") +
  scale_x_continuous(breaks = seq(-20, 20, 20), labels = minus) +
  scale_y_continuous(breaks = seq(-20, 30, 10), labels = minus) +
  labs(
    x = sprintf("PC1 (%.0f%%)", expl1b[1]),
    y = sprintf("PC2 (%.0f%%)", expl1b[2]),
    title = "<span style='color:#e54141'>Gonadal female</span>&emsp;&emsp;<span style='color:#4173d8'>Gonadal male</span>"
  ) +
  theme_classic(base_size = 11, base_family = "Arial") +
  theme(
    plot.title = element_markdown(size = 8.5, hjust = 0.5, family = "Arial", margin = margin(b = 8)),
    plot.title.position = "plot",
    axis.title = element_text(size = 9),
    axis.text = element_text(size = 7, colour = "black"),
    axis.line = element_line(linewidth = pt_lw(0.2)),
    axis.ticks = element_line(linewidth = pt_lw(0.2), colour = "black")
  )

ggsave(
  filename = fcgl_path("fcgl_paper/figure_panels/Fig1B_lipid_pca.pdf"),
  plot = p1b,
  width = 2.15,
  height = 2.05,
  units = "in",
  device = cairo_pdf
)


### Fig. 1 - FCG vs gonadectomy lipid gonadal sex bias (1C) ###
#
# x: FCG gonadal sex bias, limma t for Testes vs Ovaries (43 mice; positive =
#    male/testes-biased). y: male gonadectomy, limma t for castrated vs intact
#    males (GDX experiment). Both from Aurelien's saved
#    fcg_gdx_correlation_source.csv (workflow 03, step 4.5), the 699 lipids
#    measured in both experiments. Colour = FCG direction (red: t < 0,
#    ovaries; blue: t > 0, testes).
# Pearson r and the regression line + 95% band use the raw t values; r must
# equal fcg_gdx_correlation_statistics.csv (r = -0.718, n = 699). Points with
# |x| > 20 are drawn at +/-20, as in the assembled panel.
# Labelled lipids (three per direction) as in the assembled panel.
#
# 2026-12-23: the saved source table was refitted on the deduplicated lipidome
# (Workflow 49, 22 December), so the matched set fell from 730 to 699 lipids; r
# is unchanged at -0.718. The y range was widened from the assembled panel's
# (-8, 7.4) to (-11, 7.4) because the refit moved three points below -8, one of
# them the labelled TG(16:0_15:2_22:6) (gonadectomy t -4.11 -> -10.35); with the
# old range that point fell outside the panel and place_labels() could not place
# its label at all. Widening keeps every one of the 699 points visible, as the
# 1B section already does for the three mice the assembled panel cropped.

library(dplyr)
library(ggplot2)
library(ggtext)

dir_1c <- file.path(FCGL_REPO, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic")

## ---- place_labels(): collision-free label placement ----
# Places each label near its point so that neither the text nor its leader line
# touches any point, another label/leader or the panel edge. Works in inches at
# the final page size with real font metrics. p: the finished plot without
# labels; pts: all plotted points (x, y); lab: points to label (x, y, label);
# seg_pts: points the leader lines must avoid (default: all points).
# Several placement orders are tried (fixed seed) and the arrangement with the
# shortest total leader length is kept. Stops if no overlap-free arrangement
# exists.
# (Copied from figure_4.R 4C; one addition: angles = optional list giving, per
# label, the allowed leader directions in degrees, default every 10 degrees.)
place_labels <- function(p, pts, lab, width, height, fontsize = 18, family = "Arial",
                         fontface = "plain", r_in = 0.03, pad_in = 0.04,
                         seg_pad_in = 0.012, n_orders = 20, max_cand = 400,
                         seg_pts = NULL, angles = NULL) {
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
      for (ang in (if (is.null(angles)) seq(0, 350, by = 10) else angles[[k]]) * pi / 180) {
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

## ---- data ----
d1c <- read.csv(file.path(dir_1c, "fcg_gdx_correlation_source.csv")) %>%
  filter(contrast == "testes_gonadosectomy") %>%
  transmute(ID, x = fcgl, y = gdx_t, direction = ifelse(color == "testes", "Testes", "Ovaries"))
stats_1c <- read.csv(file.path(dir_1c, "fcg_gdx_correlation_statistics.csv")) %>%
  filter(contrast == "testes_gonadosectomy")
r_1c <- cor(d1c$x, d1c$y)
stopifnot(
  nrow(d1c) == 699, !any(duplicated(d1c$ID)), stats_1c$n_lipids == 699,
  abs(r_1c - stats_1c$r) < 1e-12, round(r_1c, 3) == -0.718,
  all((d1c$x > 0) == (d1c$direction == "Testes"))
)
d1c$xc <- pmax(pmin(d1c$x, 20), -20)

# regression line and 95% confidence band (fit on raw values)
fit_1c <- lm(y ~ x, data = d1c)
line_1c <- data.frame(x = seq(-20.5, 20.5, length.out = 200))
line_1c <- cbind(line_1c, predict(fit_1c, line_1c, interval = "confidence"))

labs_1c <- c(
  "SM(18:1;O2/14:0)" = "Ovaries", "HexCer(18:1;O2/16:0)" = "Ovaries", "SM(41:0;O2)" = "Ovaries",
  "TG(16:0_15:2_22:6)" = "Testes", "PC(19:0_20:3)" = "Testes", "SM(18:1;O2/22:1)" = "Testes"
)
lab1c <- d1c %>% filter(ID %in% names(labs_1c))
stopifnot(nrow(lab1c) == 6, all(lab1c$direction == labs_1c[lab1c$ID]))

minus <- function(v) sub("^-", "−", format(v, trim = TRUE))
cols_1c <- c(Ovaries = "#e54141", Testes = "#4173d8")

w1c <- 2.45
h1c <- 2.65

# r annotation: 23 December 2026, James, "move the r = -0.718 up to a free white
# space". The correlation is negative, so the cloud runs from upper left to lower
# right and the top right corner is empty: 0 of the 699 points sit above y = 4.33
# at x > 5.12, and the angle preference below keeps the red leaders in the upper
# left. The value sits there on its own - with one series and one line a leader
# would only cross the white space the value was moved into.
p1c <- ggplot(d1c, aes(x = xc, y = y)) +
  geom_point(aes(colour = direction), size = 0.75, shape = 16) +
  geom_ribbon(data = line_1c, aes(x = x, ymin = lwr, ymax = upr), inherit.aes = FALSE, fill = "grey50", alpha = 0.5) +
  # trendline at the axis weight (James, 23 December 2026), was 0.35 linewidth = 0.75 pt
  geom_line(data = line_1c, aes(x = x, y = fit), inherit.aes = FALSE, colour = "black", linewidth = pt_lw(0.2)) +
  annotate("text", x = 20.0, y = 7.0, hjust = 1, vjust = 1, size = 8 / .pt, family = "Arial",
           label = sprintf("italic(r)~'= %s'", minus(sprintf("%.3f", r_1c))), parse = TRUE) +
  scale_colour_manual(values = cols_1c, guide = "none") +
  scale_x_continuous(breaks = c(-20, 0, 20), labels = minus) +
  scale_y_continuous(breaks = c(-6, 0, 6), labels = minus) +
  coord_cartesian(xlim = c(-20.5, 20.5), ylim = c(-11, 7.4), expand = FALSE, clip = "off") +
  labs(
    x = "<b>Four Core Genotypes</b><br>gonadal sex bias (t-value)",
    y = "<b>Gonadectomy</b><br>gonadal sex bias (t-value)"
  ) +
  theme_classic(base_size = 9, base_family = "Arial") +
  theme(
    axis.title.x = element_markdown(size = 9, family = "Arial", lineheight = 1.2, halign = 0.5),
    axis.title.y = element_markdown(size = 9, family = "Arial", lineheight = 1.2, halign = 0.5),
    axis.text = element_text(size = 7.5, colour = "black"),
    axis.line = element_line(linewidth = pt_lw(0.2)),
    axis.ticks = element_line(linewidth = pt_lw(0.2), colour = "black"),
    plot.margin = margin(4, 6, 4, 4)
  )

# collision-free label placement: text never touches a point, another label
# or another leader; leaders may cross points (dense cloud)
lp1c <- place_labels(
  p1c, data.frame(x = d1c$xc, y = d1c$y),
  data.frame(x = lab1c$xc, y = lab1c$y, label = lab1c$ID),
  width = w1c, height = h1c, fontsize = 7.5,
  r_in = 0.008, pad_in = 0.008, seg_pad_in = 0.004,
  seg_pts = data.frame(x = 1e6, y = 1e6),
  # Leaders point away from the cloud centre. Ovary points sit at x < 0 and testis
  # points at x > 0, so the assembled panel's sectors (ovary up-right 0-110, testis
  # down-left 180-290, kept until 2026-12-23) sent every red leader rightward and
  # every blue leader leftward, and the two colours reached across each other.
  # Mirroring the same 110-degree spans outward removes that by construction.
  # place_labels takes the first feasible angle in the list, so order is preference.
  # The leading block keeps red leaders in the upper half and blue in the lower half,
  # which is what stops them reaching across each other; the trailing block is a
  # fallback so a long label (TG(16:0_15:2_22:6)) still has a position rather than
  # aborting the script.
  angles = lapply(lab1c$direction, function(d) {
    if (d == "Ovaries") c(seq(25, 115, 5), seq(120, 160, 5), seq(0, 20, 5))
    else c(seq(205, 295, 5), seq(300, 340, 5), seq(185, 200, 5))
  })
)
lp1c$direction <- lab1c$direction[match(lp1c$label, lab1c$ID)]
p1c <- p1c +
  geom_segment(data = lp1c, aes(x = x, y = y, xend = sx, yend = ly, colour = direction), linewidth = 0.3) +
  geom_text(
    data = lp1c, aes(x = lx, y = ly, label = label, hjust = hjust, colour = direction),
    size = 7.5 / .pt, family = "Arial", vjust = 0.5
  )

ggsave(
  filename = fcgl_path("fcgl_paper/figure_panels/Fig1C_fcg_vs_gdx_lipid_sex_bias.pdf"),
  plot = p1c,
  width = w1c,
  height = h1c,
  units = "in",
  device = cairo_pdf
)


### Fig. 1 - Lipid class gonadal sex bias strip plot (1D) ###
#
# Per-lipid FCG gonadal sex bias (limma t, Testes vs Ovaries, 43 mice;
# positive = male/testes, blue; negative = female/ovaries, red) from Aurelien's
# ttop_full_list.RData (workflow 03, step 3), grouped by lipid class
# (class = name before "("; as in workflow 03, step 6).
# The 20 classes are those of the class enrichment (ulm, >= 5 lipids;
# enrichment/lipid_class_enrichment_gonadal.csv), ordered top to bottom by
# increasing enrichment score (Cer most female-biased, TG most male-biased).
# 1,048 of the 1,069 lipids fall in these classes. Vertical jitter is seeded. Class-name typos of the assembled panel fixed
# (LPG = Lysophosphatidylglycerols; Lysophosphatidyl-ethanolamines).

library(dplyr)
library(ggplot2)
library(ggtext)

dir_1d <- file.path(FCGL_REPO, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic")

## ---- data ----
env_1d <- new.env()
load(file.path(dir_1d, "ttop_full_list.RData"), envir = env_1d)
tt1d <- env_1d$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
rm(env_1d)
stopifnot(nrow(tt1d) == 1069, !any(duplicated(tt1d$ID)))

enr_1d <- read.csv(file.path(dir_1d, "enrichment/lipid_class_enrichment_gonadal.csv"))
class_order_1d <- enr_1d$lipid_class[order(enr_1d$enrichment_score)] # top (female) to bottom (male)
stopifnot(identical(class_order_1d, c(
  "Cer", "HexCer", "SM", "ST", "BMP", "LPG", "FA", "CL", "PS", "LPC",
  "PC", "CE", "PG", "DG", "LPI", "PA", "LPE", "PE", "PI", "TG"
)))

d1d <- tt1d %>%
  transmute(ID, class = gsub("[(].*", "", ID), t) %>%
  filter(class %in% class_order_1d) %>%
  mutate(
    class = factor(class, levels = rev(class_order_1d)),
    direction = ifelse(t > 0, "Testes", "Ovaries")
  )
n_1d <- table(d1d$class)
stopifnot(sum(n_1d) == 1048, all(n_1d >= 5))

# y labels: full name + bold abbreviation (line breaks as in the assembled panel)
names_1d <- c(
  Cer = "Ceramides<br>**(Cer)**",
  SM = "Sphingomyelins<br>**(SM)**",
  HexCer = "Hexosylceramides<br>**(HexCer)**",
  ST = "Sterols<br>**(ST)**",
  BMP = "Bis(monoacylglycero)-<br>phosphates **(BMP)**",
  LPG = "Lysophosphatidylglycerols<br>**(LPG)**",
  FA = "Fatty acids<br>**(FA)**",
  CL = "Cardiolipins<br>**(CL)**",
  PS = "Phosphatidylserines<br>**(PS)**",
  LPC = "Lysophosphatidylcholines<br>**(LPC)**",
  CE = "Cholesteryl esters<br>**(CE)**",
  PC = "Phosphatidylcholines<br>**(PC)**",
  PG = "Phosphatidylglycerols<br>**(PG)**",
  LPI = "Lysophosphatidyl-<br>inositols **(LPI)**",
  PA = "Phosphatidic acids<br>**(PA)**",
  DG = "Diglycerides<br>**(DG)**",
  LPE = "Lysophosphatidyl-<br>ethanolamines **(LPE)**",
  PE = "Phosphatidylethanol-<br>amines **(PE)**",
  PI = "Phosphatidylinositols<br>**(PI)**",
  TG = "Triglycerides<br>**(TG)**"
)

minus <- function(v) sub("^-", "−", format(v, trim = TRUE))

p1d <- ggplot(d1d, aes(x = t, y = class, colour = direction)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35) +
  geom_point(position = position_jitter(width = 0, height = 0.25, seed = 1), size = 0.95, shape = 16) +
  scale_colour_manual(values = c(Ovaries = "#e54141", Testes = "#4173d8"), guide = "none") +
  scale_y_discrete(labels = names_1d) +
  scale_x_continuous(breaks = c(-20, 0, 20), labels = minus) +
  coord_cartesian(xlim = c(-23.6, 29.5), ylim = c(0.35, 20.65), expand = FALSE) +
  labs(x = "Gonadal sex bias<br>(t-value)", y = NULL) +
  theme_classic(base_size = 9, base_family = "Arial") +
  theme(
    axis.text.y = element_markdown(size = 7.4, colour = "black", family = "Arial", halign = 1, hjust = 1, lineheight = 1.15),
    axis.text.x = element_text(size = 7.5, colour = "black"),
    axis.title.x = element_markdown(size = 9, family = "Arial", halign = 0.5, lineheight = 1.2),
    # 0.2 pt axes, as 1B and 1C (James, 23 December 2026). The dashed zero line
    # above is data, not furniture, so it keeps its own weight.
    axis.line = element_line(linewidth = pt_lw(0.2)),
    axis.ticks = element_line(linewidth = pt_lw(0.2), colour = "black"),
    plot.margin = margin(4, 4, 4, 2)
  )

# 2026-12-24: the page is drawn 1.085 x the old 2.35 x 6.85 in. FCGL_Fig1.ai placed the old page
# (169 x 493 pt) in a 183.362 x 534.892 pt frame, so the link was 108.5% and the 9 pt x axis title
# printed at 9.765 pt, outside the 7-9 pt band 1B and 1C keep. Drawn at the size it is placed, a
# 100% link prints the sizes set above. Kept in step with FIG1D_LINK_SCALE in
# scripts/reports/saved_panels_lipids.R, the canonical renderer.
ggsave(
  filename = fcgl_path("fcgl_paper/figure_panels/Fig1D_lipid_class_sex_bias.pdf"),
  plot = p1d,
  width = 2.35 * 1.085,
  height = 6.85 * 1.085,
  units = "in",
  device = cairo_pdf
)


### Fig. 1 - Carbon number vs double bonds logFC tiles for SM, BMP, PG, TG (1E-1H) ###
#
# One tile per lipid at (total carbons, total double bonds), filled by the FCG
# gonadal log2 fold change (limma, Testes vs Ovaries, 43 mice): blue = higher
# in males (testes), red = higher in females (ovaries), capped at +/-1.
# Source: Aurelien's structural_model/lipids_with_structure.csv (workflow 06;
# chain_length = total carbons incl. the sphingoid base, db_position = total
# double bonds, logfc = Testes vs Ovaries logFC); checked here to equal the
# logFC in ttop_full_list.RData. Lipids sharing a (C, DB) cell overlap; the
# last one in the table is drawn on top, as in his bubbles_DBC plots.
# (His bubbles_DBC PDFs use the older data/metabolomics/for_bubbles tables,
# whose LogFC is a different, ovary-positive fold change; not used here.)
# Writes Fig1E (SM, with the colour legend), Fig1F (BMP), Fig1G (PG), Fig1H (TG).

library(dplyr)
library(ggplot2)

dir_1eh <- file.path(FCGL_REPO, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic")

## ---- data ----
str_1eh <- read.csv(file.path(dir_1eh, "structural_model/lipids_with_structure.csv"))
env_1eh <- new.env()
load(file.path(dir_1eh, "ttop_full_list.RData"), envir = env_1eh)
tt_1eh <- env_1eh$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
rm(env_1eh)
stopifnot(
  all(str_1eh$lipid_name %in% tt_1eh$ID),
  max(abs(str_1eh$logfc - tt_1eh$logFC[match(str_1eh$lipid_name, tt_1eh$ID)])) < 1e-10
)

panels_1eh <- data.frame(
  panel = c("E", "F", "G", "H"),
  class = c("SM", "BMP", "PG", "TG"),
  n = c(35, 22, 48, 164) # all lipids of the class in the FCG table
)

minus <- function(v) sub("^-", "−", format(v, trim = TRUE))
pal_1eh <- c(low = "#e54141", mid = "white", high = "#4173d8")

for (i in seq_len(nrow(panels_1eh))) {
  cl <- panels_1eh$class[i]
  d <- str_1eh %>%
    filter(lipid_class == cl) %>%
    mutate(fc = pmax(pmin(logfc, 1), -1))
  stopifnot(nrow(d) == panels_1eh$n[i], sum(gsub("[(].*", "", tt_1eh$ID) == cl) == nrow(d))

  p <- ggplot(d, aes(x = chain_length, y = db_position, fill = fc)) +
    geom_tile(width = 1, height = 0.65) +
    scale_fill_gradient2(
      low = pal_1eh[["low"]], mid = pal_1eh[["mid"]], high = pal_1eh[["high"]],
      midpoint = 0, limits = c(-1, 1), guide = "none"
    ) +
    scale_x_continuous(breaks = seq(30, 60, 10), labels = c("30", "", "", "60")) +
    scale_y_continuous(breaks = seq(0, 15, 5), labels = c("0", "", "", "15")) +
    coord_cartesian(xlim = c(28, 67), ylim = c(-1.4, 15.6), expand = FALSE, clip = "off") +
    labs(x = "Total carbons", y = "Double bonds") +
    theme_classic(base_size = 9, base_family = "Arial") +
    theme(
      axis.title = element_text(size = 8.3),
      axis.title.x = element_text(margin = margin(t = -5)),
      axis.text = element_text(size = 6.8, colour = "black"),
      axis.line = element_line(linewidth = 0.3),
      axis.ticks = element_line(linewidth = 0.3, colour = "black"),
      plot.background = element_rect(fill = "white", colour = "black", linewidth = 0.4),
      plot.margin = margin(12, 6, 4, 5)
    )

  if (cl == "SM") {
    # colour legend drawn in data units in the empty top-right corner
    bar <- data.frame(v = seq(-1, 1, length.out = 101)) %>%
      mutate(x = 62.6, y = 10.4 + v * 2.8)
    p <- p +
      geom_tile(data = bar, aes(x = x, y = y, fill = v), width = 2.4, height = 5.6 / 100, inherit.aes = FALSE) +
      annotate("text", x = 60.8, y = 10.4 + c(1, 0, -1) * 2.8, label = minus(c(1, 0, -1)),
               hjust = 1, vjust = 0.5, size = 6.8 / .pt, family = "Arial") +
      annotate("text", x = 64.3, y = 10.4 + c(1, -1) * 2.8, label = c("♂", "♀"),
               colour = c(pal_1eh[["high"]], pal_1eh[["low"]]), hjust = 0, vjust = 0.5,
               size = 7.5 / .pt, family = "Arial") +
      annotate("text", x = 61.5, y = 14, label = "LogFC", hjust = 0.5, vjust = 0,
               size = 7.3 / .pt, family = "Arial")
  }

  ggsave(
    filename = sprintf(fcgl_path("fcgl_paper/figure_panels/Fig1%s_%s_carbons_vs_double_bonds.pdf"),
                       panels_1eh$panel[i], cl),
    plot = p,
    width = 1.88,
    height = 1.62,
    units = "in",
    device = cairo_pdf
  )
}


### Fig. 1 - Human plasma lipidome comparison (1I-K) ###
#
# Third row of Figure 1: does the mouse hepatic gonadal sex effect appear in
# humans? Condensed from Figure S3, which keeps the full comparison (both
# species-level contrasts, all three class-level columns and the per-class
# agreement counts).
#
# Source: figure_source_data/TableS3b_human_plasma_lipidome_comparison.csv,
# written by the S3A section of figure_s3.R - mouse hepatic Testes vs Ovaries
# (FCG, 43 mice) matched to published human plasma lipid effects of Beyene
# et al. 2020 PLoS Biol 18:e3000870 on lipid class and sum composition
# (270 species). Human contrasts: men vs women (AusDiab n = 10,339, adjusted
# for age, BMI and lipoprotein lipids) and post- vs pre-menopausal women aged
# 40-60 y (n = 1,920, HRT excluded).
#
#   1I  cartoon of the comparison (schematic, drawn at assembly)
#   1J  species level, mouse vs post- vs pre-menopause
#   1K  sphingomyelin sex bias by N-acyl chain length, mouse and human
#   1L  class level, mean effect in each contrast

library(dplyr)
library(ggplot2)
library(patchwork)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

panel_dir <- fcgl_path("fcgl_paper/figure_panels")

# Final page sizes in the assembled figure (mm). The row is 159 mm wide and
# holds four panels: the 1I cartoon (25 mm, drawn at assembly) plus these three.
# 4 letters x 3.5 mm + 3 gaps x 2 mm leaves 139 mm of panel width.
W1I_CARTOON <- 25
W1J <- 42; W1K <- 39; W1L <- 68; H1HUM <- 66

hum1 <- read.csv(fcgl_path("fcgl_paper/figure_source_data", "TableS3b_human_plasma_lipidome_comparison.csv"))
stopifnot(nrow(hum1) == 270, !any(duplicated(hum1$lipid)))

cols_hum <- c(male = "#4173d8", female = "#e54141", ns = "grey75")

## ---- 1J: species level, mouse vs post- vs pre-menopause ----
rho_meno <- cor(hum1$fcg_log2FC, hum1$human_meno_log2, method = "spearman")
p_meno <- cor.test(hum1$fcg_log2FC, hum1$human_meno_log2, method = "spearman",
                   exact = FALSE)$p.value
agree_meno <- 100 * mean(hum1$agree_meno)
cat(sprintf("1J: rho = %.2f (p = %.3g), sign agreement %.0f%% of %d species\n",
            rho_meno, p_meno, agree_meno, nrow(hum1)))

hum1$dir <- ifelse(hum1$fcg_log2FC > 0 & hum1$human_meno_log2 > 0, "male",
            ifelse(hum1$fcg_log2FC < 0 & hum1$human_meno_log2 < 0, "female", "ns"))

p1j <- ggplot(hum1, aes(fcg_log2FC, human_meno_log2)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey70") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey70") +
  geom_point(aes(colour = dir), size = 0.6, shape = 16) +
  scale_colour_manual(values = cols_hum, guide = "none") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.3, family = "Arial",
           size = pt(FCG$annot_small), lineheight = 1.05,
           label = sprintf("ρ = %.2f\n%.0f%% agree", rho_meno, agree_meno)) +
  labs(x = "Mouse log<sub>2</sub><br>(gonadal male /<br>gonadal female)",
       y = "Human plasma, females<br>log<sub>2</sub>(post / pre)") +
  fcgl_theme() +
  # 7 pt titles: at 8.5 the two-line axis titles overrun a 38 mm panel
  theme(axis.title.x = ggtext::element_markdown(size = FCG$annot_small, lineheight = 1.1, halign = 0.5),
        axis.title.y = ggtext::element_markdown(size = FCG$annot_small, lineheight = 1.1, halign = 0.5))

fcgl_save(p1j, "Fig1J_human_menopause_species.pdf", W1J, H1HUM, dir = panel_dir)

## ---- 1K: sphingomyelin sex bias by N-acyl chain length ----
# SM d18:1 backbone assumed, so N-acyl carbons = sum composition - 18, as S1L.
sm1 <- hum1 %>%
  filter(class == "SM") %>%
  mutate(total_c = as.integer(sub("^SM (\\d+):.*$", "\\1", lipid)),
         nacyl = total_c - 18) %>%
  filter(!is.na(nacyl))
stopifnot(nrow(sm1) == 21, all(sm1$nacyl >= 14 & sm1$nacyl <= 25))

sm_long <- bind_rows(
  sm1 %>% transmute(nacyl, value = fcg_log2FC,
                    panel = "Mouse liver\ngonadal male / female"),
  sm1 %>% transmute(nacyl, value = human_sex_log2,
                    panel = "Human plasma\nmale / female")
) %>%
  group_by(panel, nacyl) %>%
  summarise(value = mean(value), .groups = "drop") %>%
  mutate(panel = factor(panel, levels = c("Mouse liver\ngonadal male / female",
                                          "Human plasma\nmale / female")),
         dir = ifelse(value > 0, "male", "female"))
# the very-long-chain species that interrupt the female bias in both species
vlc <- sm_long %>% filter(value > 0) %>% group_by(panel) %>% slice_max(nacyl, n = 1)
cat("1K: highest male-biased SM N-acyl chain per species:\n"); print(as.data.frame(vlc))

p1k <- ggplot(sm_long, aes(nacyl, value, fill = dir)) +
  geom_col(width = 0.75) +
  geom_hline(yintercept = 0, linewidth = 0.25) +
  facet_wrap(~panel, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = cols_hum, guide = "none") +
  scale_x_continuous(breaks = seq(14, 24, 4)) +
  labs(x = "N-acyl carbons", y = "log<sub>2</sub> ratio") +
  fcgl_theme() +
  theme(axis.title = element_text(size = FCG$annot_small),
        axis.title.y = ggtext::element_markdown(size = FCG$annot_small),
        strip.text = element_text(size = FCG$annot_dense, lineheight = 1.05),
        panel.spacing.y = unit(2.5, "mm"))

fcgl_save(p1k, "Fig1K_human_SM_chain_length.pdf", W1K, H1HUM, dir = panel_dir)

## ---- 1L: class level, mean effect in each contrast ----
cls1 <- hum1 %>%
  group_by(class) %>%
  summarise(n = n(),
            `Mouse liver<br>gonadal<br>male / female` = 100 * (2^mean(fcg_log2FC) - 1),
            `Human plasma<br>male / female`           = 100 * (2^mean(human_sex_log2) - 1),
            `Human plasma<br>females<br>post / pre`   = 100 * (2^mean(human_meno_log2) - 1),
            .groups = "drop") %>%
  arrange(`Mouse liver<br>gonadal<br>male / female`)
cat(sprintf("1L: %d classes over %d species\n", nrow(cls1), sum(cls1$n)))
print(as.data.frame(cls1 %>% filter(class %in% c("SM", "PI", "TG", "Cer"))), digits = 3)

lv1k <- cls1$class
cls_long <- cls1 %>%
  tidyr::pivot_longer(-c(class, n), names_to = "contrast", values_to = "pct") %>%
  mutate(class = factor(class, levels = lv1k),
         contrast = factor(contrast, levels = c("Mouse liver<br>gonadal<br>male / female",
                                                "Human plasma<br>male / female",
                                                "Human plasma<br>females<br>post / pre")),
         dir = ifelse(pct > 0, "male", "female"))

p1l <- ggplot(cls_long, aes(pct, class, fill = dir)) +
  geom_col(width = 0.72) +
  geom_vline(xintercept = 0, linewidth = 0.25) +
  facet_wrap(~contrast, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = cols_hum, guide = "none") +
  scale_x_continuous(n.breaks = 3) +
  labs(x = "Mean difference (%)", y = NULL) +
  fcgl_theme() +
  theme(axis.text.y = element_text(size = FCG$annot_dense, colour = "black"),
        axis.title.x = element_text(size = FCG$annot_small),
        strip.text = ggtext::element_markdown(size = FCG$annot_dense, lineheight = 1.05),
        panel.spacing.x = unit(1.6, "mm"))

fcgl_save(p1l, "Fig1L_human_class_level.pdf", W1L, H1HUM, dir = panel_dir)
