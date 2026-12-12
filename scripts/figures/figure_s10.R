### Figure S10 panels ###
#
# Chain-length enzymes: sex bias, gonadectomy, expression across cell types.
#
# Sections in this file:
#   S10A
#   S10B
#   S10C
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS10*.pdf, assembled into
# supp_figures/FigureS10.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S10 - Chain-length enzyme gonadal sex bias (S10A) ###
#
# Hepatocyte gonadal sex bias (Testes - Ovaries t; positive = male-biased) of
# the a priori panel of chain-length / saturation enzymes (Table S15; 97 genes,
# figure_source_data/enzyme_panel_97_list.csv). One point per expressed enzyme
# (89 = genes passing filterByExpr in hepatocytes), grouped by enzyme group;
# red / blue = female- / male-biased (BH FDR < 0.05), grey = not biased.
# Enzymes named in the Results are labelled.
#
# SOURCE of t / FDR: the panel CSV is reproduced by limma-voom on the raw-count
# FCG pseudobulks (fcg_sci/fcg_pseudobulks.rds, hepatocytes, 43 mice; edgeR
# filterByExpr(group) + TMM, voom, design ~ gonadal_type) - the S3F pipeline -
# to |delta t| <= 0.11 (median |delta t| ~ 0.005; same 89 expressed genes, same
# 26 sex-biased calls). The saved scaled-data limma results (ttop_full_list.RData,
# "Testes vs Ovaries" Hepatocytes) do not reproduce it (|delta t| up to 2.7).
# t is recomputed here with the voom pipeline and plotted; the CSV t is only
# compared. The residual differences are not removed by any standard option
# tried (keep.lib.sizes, filterByExpr design, robust eBayes, quality weights).
# NOTE (numbers, computed with this pipeline): 89 of 97 expressed, 26 sex-biased
# (29.2%) vs 4,005 / 13,827 expressed genes (29.0%), Fisher OR 1.01, p = 1.00 -
# as in the Results. Recomputed t vs Results/CSV: Elovl3 8.27 (8.22), Elovl1
# 5.31, Scd1 2.78 (2.79), Elovl5 -2.72, Hacd2 -4.37, Hacd3 -3.27 (-3.26), Cers6
# -9.46 (-9.39), Acot3 -12.93 (-12.85), Acot4 -11.40.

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
## ---------------------------------------------------------------------------

library(Seurat)
library(edgeR)
library(limma)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

panel_s5a <- read.csv("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data/enzyme_panel_97_list.csv")
stopifnot(nrow(panel_s5a) == 97, !anyDuplicated(panel_s5a$gene))

voom_s5a <- function(counts, group, design) {
  y <- DGEList(counts)
  keep <- filterByExpr(y, group = group)
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  lmFit(voom(y, design), design)
}

pb_s5a <- readRDS("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/fcg_pseudobulks.rds")
md_s5a <- pb_s5a@meta.data[pb_s5a@meta.data$cell_type == "Hepatocytes", ]
cnt_s5a <- as.matrix(SeuratObject::LayerData(pb_s5a, assay = "RNA", layer = "counts"))[, rownames(md_s5a)]
rm(pb_s5a)
stopifnot(ncol(cnt_s5a) == 43, length(unique(md_s5a$sample_name)) == 43)
gon_s5a <- factor(md_s5a$gonadal_type, levels = c("Ovaries", "Testes"))
des_s5a <- model.matrix(~gon_s5a)
fcg_s5a <- topTable(eBayes(voom_s5a(cnt_s5a, gon_s5a, des_s5a)), coef = "gon_s5aTestes", number = Inf)

i_s5a <- match(panel_s5a$gene, rownames(fcg_s5a))
panel_s5a$t_voom <- fcg_s5a$t[i_s5a]
panel_s5a$fdr_voom <- fcg_s5a$adj.P.Val[i_s5a]
panel_s5a$expr <- !is.na(i_s5a)
stopifnot(identical(panel_s5a$expr, panel_s5a$expressed == "True"))
ex_s5a <- panel_s5a[panel_s5a$expr, ]
ex_s5a$sb <- ex_s5a$fdr_voom < 0.05
stopifnot(identical(ex_s5a$sb, ex_s5a$sex_biased == "True"))
cat(sprintf("CSV vs recomputed voom t: max |dt| = %.3f, median |dt| = %.4f, identical at 2 dp: %d / %d\n",
            max(abs(ex_s5a$t - ex_s5a$t_voom)), median(abs(ex_s5a$t - ex_s5a$t_voom)),
            sum(round(ex_s5a$t_voom, 2) == ex_s5a$t), nrow(ex_s5a)))

# panel vs all other expressed genes (Fisher)
sb_all_s5a <- fcg_s5a$adj.P.Val < 0.05
inpan_s5a <- rownames(fcg_s5a) %in% ex_s5a$gene
ft_s5a <- fisher.test(table(factor(inpan_s5a, c(TRUE, FALSE)), factor(sb_all_s5a, c(TRUE, FALSE))))
cat(sprintf("Expressed: %d of 97; sex-biased: %d (%.1f%%); all expressed genes: %d / %d (%.1f%%); Fisher OR %.2f, p = %.2f\n",
            nrow(ex_s5a), sum(ex_s5a$sb), 100 * mean(ex_s5a$sb), sum(sb_all_s5a), nrow(fcg_s5a),
            100 * mean(sb_all_s5a), ft_s5a$estimate, ft_s5a$p.value))
txt_s5a <- c("Elovl3", "Elovl1", "Scd1", "Elovl5", "Hacd2", "Hacd3", "Cers6", "Acot3", "Acot4")
print(ex_s5a[match(txt_s5a, ex_s5a$gene), c("gene", "t", "t_voom", "fdr_voom")], digits = 4, row.names = FALSE)

## ---- plot ----
grp_lv_s5a <- c("De novo synthesis", "Elongation cycle", "Desaturation",
                "Sphingoid base and N-acyl length", "Acyl-CoA pool")
grp_lab_s5a <- c("De novo\nsynthesis", "Elongation\ncycle", "Desaturation",
                 "Sphingoid base\n& N-acyl length", "Acyl-CoA\npool")
stopifnot(all(ex_s5a$group %in% grp_lv_s5a))
ex_s5a$gx <- match(ex_s5a$group, grp_lv_s5a)
ex_s5a$x <- ex_s5a$gx + vipor::offsetX(ex_s5a$t_voom, ex_s5a$gx, width = 0.32, method = "quasirandom", varwidth = FALSE)
ex_s5a$dir <- ifelse(!ex_s5a$sb, "ns", ifelse(ex_s5a$t_voom < 0, "female", "male"))
ex_s5a$dir <- factor(ex_s5a$dir, levels = c("female", "male", "ns"))
n_s5a <- table(factor(ex_s5a$group, grp_lv_s5a))
minus_s5a <- function(v) gsub("-", "−", format(v, trim = TRUE))

# ONE definition of the panel size, used by both place_labels() and ggsave().
# These were 4.3 x 3.3 in while ggsave wrote 2.74 x 2.10: place_labels solved
# the collisions on a canvas 1.57x larger than the one printed, so the labels
# it "placed" came out overlapping and ran off the edge whatever the clearances
# were set to. Full width as well, so the five x-category labels stop touching.
w_s5a <- SUPP$full / 25.4
h_s5a <- 60 / 25.4
p_s5a <- ggplot(ex_s5a, aes(x, t_voom)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_point(aes(colour = dir), size = 1.4) +
  scale_colour_manual(
    values = c(female = "#e54141", male = "#4173d8", ns = "grey70"),
    labels = c(female = "Female-biased", male = "Male-biased", ns = "Not biased"),
    name = NULL, drop = FALSE
  ) +
  scale_x_continuous(breaks = 1:5, labels = sprintf("%s\n(n = %d)", grp_lab_s5a, as.integer(n_s5a))) +
  scale_y_continuous(breaks = seq(-15, 10, 5), labels = minus_s5a) +
  # widened from 0.5-5.5: with expand = FALSE the Acot3/Acot4 labels on the
  # outermost groups ran past the panel edge and were clipped
  coord_cartesian(xlim = c(0.3, 5.7), ylim = c(-14.5, 10.5), expand = FALSE) +
  labs(x = NULL, y = "Gonadal sex bias in hepatocytes\n(t, male vs female)") +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(colour = "black", size = FCG$axis_text),
    axis.text.x = element_text(size = FCG$axis_text, lineheight = 0.9),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    axis.ticks.x = element_blank(),
    legend.position = "top",
    legend.text = element_text(size = FCG$legend_text),
    legend.key.size = unit(0.3, "cm"),
    legend.margin = margin(0, 0, -4, 0)
  )

## ---- place_labels() (copied from figure_4.R, 4D): collision-free label placement ----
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
  th1 <- grid::convertHeight(grid::grobHeight(grid::textGrob("Hg(", gp = gp)), "in", TRUE)
  # label heights, allowing multi-line labels (lineheight 0.9)
  th <- sapply(lab$label, function(s) th1 * (1 + 0.9 * (lengths(strsplit(s, "\n")) - 1)))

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

lab_s5a <- ex_s5a[ex_s5a$gene %in% txt_s5a, ]
lp_s5a <- place_labels(
  p_s5a, data.frame(x = ex_s5a$x, y = ex_s5a$t_voom),
  data.frame(x = lab_s5a$x, y = lab_s5a$t_voom, label = lab_s5a$gene),
  width = w_s5a, height = h_s5a, fontsize = 6.5, fontface = "italic",
  r_in = 0.025, pad_in = 0.015
)
lp_s5a$dir <- lab_s5a$dir[match(lp_s5a$label, lab_s5a$gene)]
p_s5a <- p_s5a +
  geom_segment(data = lp_s5a, aes(x = x, y = y, xend = sx, yend = ly), colour = "grey35", linewidth = 0.25) +
  geom_text(data = lp_s5a, aes(x = lx, y = ly, label = label, hjust = hjust, colour = dir),
            size = pt(FCG$annot_small), family = "Arial", fontface = "italic", vjust = 0.5, show.legend = FALSE)

ggsave(
  filename = "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels/FigS10A_chain_enzyme_gonadal_sex_bias.pdf",
  plot = p_s5a,
  width = w_s5a,
  height = h_s5a,
  units = "in",
  device = cairo_pdf
)


### Fig. S10 - Chain-length enzymes and male gonadectomy (S10B) ###
#
# For the 26 gonadal sex-biased enzymes of S5A (hepatocyte FDR < 0.05): x =
# FCG gonadal sex bias t (Testes - Ovaries), y = male gonadectomy t (GDX m-g-v
# - sham m-s-v; hepatocytes). Colour = direction of the sex bias. Pearson r
# across the 26 enzymes; grey line = least-squares fit.
# Pipelines as S5A / S3F: limma-voom on the raw-count pseudobulks; FCG design
# ~ gonadal_type (43 mice); GDX gdx_sci/gdx_pseudobulks.rds, design ~ 0 + group
# (all 22 vehicle mice: f-g-v, f-s-v, m-g-v, m-s-v), contrast m-g-v - m-s-v.
# NOTE (numbers, computed): r = -0.859, p = 1.9e-8 (22 / 26 enzymes change sign;
# only Elovl3 and Acnat2 reach GDX FDR < 0.05). The Results' "r = -0.85,
# p = 2.8e-8" is not reproduced exactly: with the panel-CSV sex t, r = -0.859,
# p = 2.0e-8; with the saved scaled-data GDX limma (gdhxr_groups_ttop_list),
# r = -0.82, p = 3.1e-7; Spearman rho = -0.80.

library(Seurat)
library(edgeR)
library(limma)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

panel_s5b <- read.csv("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data/enzyme_panel_97_list.csv")

voom_s5b <- function(counts, group, design) {
  y <- DGEList(counts)
  keep <- filterByExpr(y, group = group)
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  lmFit(voom(y, design), design)
}

## ---- FCG: Testes vs Ovaries, hepatocytes ----
pb_s5b <- readRDS("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/fcg_pseudobulks.rds")
md_s5b <- pb_s5b@meta.data[pb_s5b@meta.data$cell_type == "Hepatocytes", ]
cnt_s5b <- as.matrix(SeuratObject::LayerData(pb_s5b, assay = "RNA", layer = "counts"))[, rownames(md_s5b)]
rm(pb_s5b)
stopifnot(ncol(cnt_s5b) == 43)
gon_s5b <- factor(md_s5b$gonadal_type, levels = c("Ovaries", "Testes"))
des_s5b <- model.matrix(~gon_s5b)
fcg_s5b <- topTable(eBayes(voom_s5b(cnt_s5b, gon_s5b, des_s5b)), coef = "gon_s5bTestes", number = Inf)

## ---- GDX: male gonadectomy (m-g-v - m-s-v), hepatocytes ----
pg_s5b <- readRDS("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gdx_sci/gdx_pseudobulks.rds")
mg_s5b <- pg_s5b@meta.data[pg_s5b@meta.data$cell_type == "Hepatocytes", ]
cg_s5b <- as.matrix(SeuratObject::LayerData(pg_s5b, assay = "RNA", layer = "counts"))[, rownames(mg_s5b)]
rm(pg_s5b)
grp_s5b <- factor(gsub("-", "_", mg_s5b$group))
stopifnot(ncol(cg_s5b) == 22)
gdes_s5b <- model.matrix(~ 0 + grp_s5b)
colnames(gdes_s5b) <- levels(grp_s5b)
gdx_s5b <- topTable(eBayes(contrasts.fit(voom_s5b(cg_s5b, grp_s5b, gdes_s5b),
                                         makeContrasts(m_g_v - m_s_v, levels = gdes_s5b))),
                    coef = 1, number = Inf)

d_s5b <- data.frame(gene = panel_s5b$gene)
d_s5b$sex_t <- fcg_s5b$t[match(d_s5b$gene, rownames(fcg_s5b))]
d_s5b$sex_fdr <- fcg_s5b$adj.P.Val[match(d_s5b$gene, rownames(fcg_s5b))]
d_s5b$gdx_t <- gdx_s5b$t[match(d_s5b$gene, rownames(gdx_s5b))]
d_s5b$gdx_fdr <- gdx_s5b$adj.P.Val[match(d_s5b$gene, rownames(gdx_s5b))]
d_s5b <- d_s5b[!is.na(d_s5b$sex_fdr) & d_s5b$sex_fdr < 0.05, ]
stopifnot(nrow(d_s5b) == 26, !anyNA(d_s5b$gdx_t))
ct_s5b <- cor.test(d_s5b$sex_t, d_s5b$gdx_t)
cat(sprintf("S5B: n = %d sex-biased enzymes; Pearson r = %.3f, p = %.3g; reversed sign: %d / %d; GDX FDR < 0.05: %d\n",
            nrow(d_s5b), ct_s5b$estimate, ct_s5b$p.value, sum(sign(d_s5b$gdx_t) != sign(d_s5b$sex_t)), nrow(d_s5b),
            sum(d_s5b$gdx_fdr < 0.05)))
print(d_s5b[order(d_s5b$sex_t), ], digits = 3, row.names = FALSE)

## ---- plot ----
d_s5b$dir <- ifelse(d_s5b$sex_t < 0, "female", "male")
minus_s5b <- function(v) gsub("-", "−", format(v, trim = TRUE))
fit_s5b <- coef(lm(gdx_t ~ sex_t, d_s5b))
xl_s5b <- c(-14, 10)
pv_s5b <- strsplit(formatC(ct_s5b$p.value, format = "e", digits = 1), "e")[[1]]
ann_s5b <- sprintf("paste(italic(r), \" = %s, \", italic(p), \" = %s × \", 10^\"%s\")",
                   minus_s5b(sprintf("%.2f", ct_s5b$estimate)), pv_s5b[1], minus_s5b(as.integer(pv_s5b[2])))

# as for S5A: one size, used by both place_labels() and ggsave() (was 3.4 x 3.2
# declared against a 2.74 x 2.58 save, a 1.24x squeeze on every placed label)
w_s5b <- SUPP$half / 25.4
h_s5b <- 65 / 25.4
p_s5b <- ggplot(d_s5b, aes(sex_t, gdx_t)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
  annotate("segment", x = xl_s5b[1] + 0.5, xend = xl_s5b[2] - 0.5,
           y = fit_s5b[1] + fit_s5b[2] * (xl_s5b[1] + 0.5), yend = fit_s5b[1] + fit_s5b[2] * (xl_s5b[2] - 0.5),
           colour = "grey45", linewidth = 0.4) +
  geom_point(aes(colour = dir), size = 1.5) +
  annotate("text", x = xl_s5b[2] - 0.3, y = 7.4, label = ann_s5b, parse = TRUE, hjust = 1,
           family = "Arial", size = pt(FCG$annot_small)) +
  scale_colour_manual(values = c(female = "#e54141", male = "#4173d8"), guide = "none") +
  scale_x_continuous(breaks = seq(-10, 10, 5), labels = minus_s5b) +
  scale_y_continuous(breaks = seq(-5, 10, 5), labels = minus_s5b) +
  coord_cartesian(xlim = xl_s5b, ylim = c(-6, 8), expand = FALSE) +
  labs(x = "Gonadal sex bias (t, male vs female)", y = "Male gonadectomy (t, GDX vs sham)") +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(colour = "black", size = FCG$axis_text),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    plot.margin = margin(4, 6, 4, 4)
  )

## ---- place_labels() (copied from figure_4.R, 4D): collision-free label placement ----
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
  th1 <- grid::convertHeight(grid::grobHeight(grid::textGrob("Hg(", gp = gp)), "in", TRUE)
  # label heights, allowing multi-line labels (lineheight 0.9)
  th <- sapply(lab$label, function(s) th1 * (1 + 0.9 * (lengths(strsplit(s, "\n")) - 1)))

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

# label all 26 enzymes; the fit line and the r/p annotation are obstacles too
fl_s5b <- seq(xl_s5b[1] + 0.5, xl_s5b[2] - 0.5, length.out = 60)
ob_s5b <- rbind(
  data.frame(x = d_s5b$sex_t, y = d_s5b$gdx_t),
  data.frame(x = fl_s5b, y = fit_s5b[1] + fit_s5b[2] * fl_s5b),
  data.frame(x = seq(0, xl_s5b[2] - 0.3, length.out = 25), y = 7.4)
)
lp_s5b <- place_labels(
  p_s5b, ob_s5b,
  data.frame(x = d_s5b$sex_t, y = d_s5b$gdx_t, label = d_s5b$gene),
  width = w_s5b, height = h_s5b, fontsize = 6, fontface = "italic",
  r_in = 0.022, pad_in = 0.008, seg_pts = data.frame(x = d_s5b$sex_t, y = d_s5b$gdx_t)
)
lp_s5b$dir <- d_s5b$dir[match(lp_s5b$label, d_s5b$gene)]
p_s5b <- p_s5b +
  geom_segment(data = lp_s5b, aes(x = x, y = y, xend = sx, yend = ly), colour = "grey35", linewidth = 0.2) +
  geom_text(data = lp_s5b, aes(x = lx, y = ly, label = label, hjust = hjust, colour = dir),
            size = pt(FCG$annot_small), family = "Arial", fontface = "italic", vjust = 0.5)

ggsave(
  filename = "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels/FigS10B_chain_enzymes_gonadectomy.pdf",
  plot = p_s5b,
  width = w_s5b,
  height = h_s5b,
  units = "in",
  device = cairo_pdf
)


### Fig. S10 - Chain-length enzyme expression across liver cell types (S10C) ###
#
# Mean expression, log2(CPM + 1), of the 89 hepatocyte-expressed panel enzymes
# in each liver cell type: FCG raw-count pseudobulks (fcg_sci/fcg_pseudobulks.rds,
# one pseudobulk per mouse and cell type, 43 mice), CPM on each pseudobulk's
# library size, averaged over the 43 mice. Columns grouped by enzyme group;
# gene names coloured red / blue when female- / male-biased in hepatocytes
# (S10A; FDR < 0.05), black otherwise.
# Also writes Table S15 source data (all 97 panel genes): recomputed hepatocyte
# sex-bias t / FDR (limma-voom, as S5A), male-gonadectomy t / FDR (as S5B), the
# t in the original panel CSV, and mean log2(CPM + 1) per cell type.
# NOTE (computed): 53 of the 89 expressed enzymes are highest in hepatocytes;
# Cers6 is highest in immune cells.

library(Seurat)
library(edgeR)
library(limma)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

panel_s5c <- read.csv("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data/enzyme_panel_97_list.csv")

voom_s5c <- function(counts, group, design) {
  y <- DGEList(counts)
  keep <- filterByExpr(y, group = group)
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  lmFit(voom(y, design), design)
}

## ---- cell-type expression ----
pb_s5c <- readRDS("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/fcg_pseudobulks.rds")
md_s5c <- pb_s5c@meta.data
cnt_s5c <- as.matrix(SeuratObject::LayerData(pb_s5c, assay = "RNA", layer = "counts"))[, rownames(md_s5c)]
rm(pb_s5c)
ct_lv_s5c <- c("Hepatocytes", "Endothelial cells", "Stellate cells", "Immune cells", "Cholangiocytes")
stopifnot(setequal(unique(md_s5c$cell_type), ct_lv_s5c), all(table(md_s5c$cell_type) == 43))
lcpm_s5c <- log2(cpm(cnt_s5c[intersect(panel_s5c$gene, rownames(cnt_s5c)), ], lib.size = colSums(cnt_s5c)) + 1) # full library size
mean_s5c <- sapply(ct_lv_s5c, function(ct) rowMeans(lcpm_s5c[, md_s5c$cell_type == ct, drop = FALSE]))
cat("Panel genes in count matrix:", nrow(mean_s5c), "of", nrow(panel_s5c), "\n")

## ---- hepatocyte sex bias (as S5A) ----
hep_s5c <- md_s5c$cell_type == "Hepatocytes"
gon_s5c <- factor(md_s5c$gonadal_type[hep_s5c], levels = c("Ovaries", "Testes"))
des_s5c <- model.matrix(~gon_s5c)
fcg_s5c <- topTable(eBayes(voom_s5c(cnt_s5c[, hep_s5c], gon_s5c, des_s5c)), coef = "gon_s5cTestes", number = Inf)
rm(cnt_s5c)

## ---- male gonadectomy (as S5B) ----
pg_s5c <- readRDS("/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gdx_sci/gdx_pseudobulks.rds")
mg_s5c <- pg_s5c@meta.data[pg_s5c@meta.data$cell_type == "Hepatocytes", ]
cg_s5c <- as.matrix(SeuratObject::LayerData(pg_s5c, assay = "RNA", layer = "counts"))[, rownames(mg_s5c)]
rm(pg_s5c)
grp_s5c <- factor(gsub("-", "_", mg_s5c$group))
gdes_s5c <- model.matrix(~ 0 + grp_s5c)
colnames(gdes_s5c) <- levels(grp_s5c)
gdx_s5c <- topTable(eBayes(contrasts.fit(voom_s5c(cg_s5c, grp_s5c, gdes_s5c),
                                         makeContrasts(m_g_v - m_s_v, levels = gdes_s5c))),
                    coef = 1, number = Inf)

## ---- Table S15 source data ----
i_s5c <- match(panel_s5c$gene, rownames(fcg_s5c))
j_s5c <- match(panel_s5c$gene, rownames(gdx_s5c))
k_s5c <- match(panel_s5c$gene, rownames(mean_s5c))
tab_s5c <- data.frame(
  gene = panel_s5c$gene,
  group = panel_s5c$group,
  expressed_hepatocytes = !is.na(i_s5c),
  sex_t = round(fcg_s5c$t[i_s5c], 3),
  sex_logFC = round(fcg_s5c$logFC[i_s5c], 3),
  sex_FDR = signif(fcg_s5c$adj.P.Val[i_s5c], 3),
  sex_biased = !is.na(i_s5c) & fcg_s5c$adj.P.Val[i_s5c] < 0.05,
  direction = ifelse(is.na(i_s5c) | fcg_s5c$adj.P.Val[i_s5c] >= 0.05, "",
                     ifelse(fcg_s5c$t[i_s5c] > 0, "male-biased", "female-biased")),
  gdx_t = round(gdx_s5c$t[j_s5c], 3),
  gdx_FDR = signif(gdx_s5c$adj.P.Val[j_s5c], 3),
  sex_t_panel_csv = panel_s5c$t
)
tab_s5c$sex_biased[is.na(i_s5c)] <- NA
for (ct in ct_lv_s5c) {
  tab_s5c[[paste0("log2CPM_", gsub(" ", "_", ct))]] <- round(mean_s5c[k_s5c, ct], 3)
}
stopifnot(sum(tab_s5c$expressed_hepatocytes) == 89, sum(tab_s5c$sex_biased, na.rm = TRUE) == 26)
write.csv(tab_s5c, "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_source_data/TableS15_enzyme_panel.csv",
          row.names = FALSE)
# where are the enzymes highest?
ex_s5c <- tab_s5c[tab_s5c$expressed_hepatocytes, ]
top_s5c <- ct_lv_s5c[apply(mean_s5c[ex_s5c$gene, ], 1, which.max)]
print(table(top_s5c))

## ---- plot ----
grp_lv_s5c <- c("De novo synthesis", "Elongation cycle", "Desaturation",
                "Sphingoid base and N-acyl length", "Acyl-CoA pool")
grp_lab_s5c <- c("De novo\nsynthesis", "Elongation\ncycle", "Desatu-\nration",
                 "Sphingoid base &\nN-acyl length", "Acyl-CoA pool")
ex_s5c$group <- factor(ex_s5c$group, levels = grp_lv_s5c, labels = grp_lab_s5c)
ex_s5c <- ex_s5c[order(ex_s5c$group, ex_s5c$gene), ]
ex_s5c$dir <- ifelse(ex_s5c$direction == "female-biased", "female",
                     ifelse(ex_s5c$direction == "male-biased", "male", "ns"))
h_s5c <- data.frame(
  gene = rep(ex_s5c$gene, each = length(ct_lv_s5c)),
  group = rep(ex_s5c$group, each = length(ct_lv_s5c)),
  cell_type = rep(ct_lv_s5c, times = nrow(ex_s5c))
)
h_s5c$value <- mean_s5c[cbind(match(h_s5c$gene, rownames(mean_s5c)), match(h_s5c$cell_type, ct_lv_s5c))]
h_s5c$gene <- factor(h_s5c$gene, levels = ex_s5c$gene)
h_s5c$y <- match(h_s5c$cell_type, rev(ct_lv_s5c))
# gene names drawn as text under the tiles so they can be coloured by sex bias
gl_s5c <- data.frame(gene = factor(ex_s5c$gene, levels = ex_s5c$gene), group = ex_s5c$group, dir = ex_s5c$dir)

# Two rows, not one. All 89 genes in a single 148 mm row gave each gene a
# 1.66 mm column, and a vertical 6.5 pt gene name needs ~2.3 mm, so every label
# overprinted its neighbours - no font size fixes that. Split 4 groups (38
# genes) over the top row and the Acyl-CoA pool (51) over the bottom, each row
# still proportional within itself, so the columns are 3.9 and 2.9 mm.
library(patchwork)

row_s5c <- function(groups, show_legend) {
  d <- droplevels(h_s5c[h_s5c$group %in% groups, ])
  gl <- droplevels(gl_s5c[gl_s5c$group %in% groups, ])
  ggplot(d, aes(gene, y)) +
    geom_tile(aes(fill = value), colour = "white", linewidth = 0.25) +
    geom_text(data = gl, aes(x = gene, y = 0.38, label = gene, colour = dir), angle = 90, hjust = 1,
              size = pt(FCG$annot_small), family = "Arial", fontface = "italic") +
    facet_grid(. ~ group, scales = "free_x", space = "free_x") +
    scale_fill_viridis_c(option = "mako", direction = -1, name = expression("Mean log"[2] * "(CPM + 1)"),
                         breaks = seq(0, 12, 3), limits = range(h_s5c$value, na.rm = TRUE),
                         guide = if (show_legend) "colourbar" else "none") +
    scale_colour_manual(values = c(female = "#e54141", male = "#4173d8", ns = "black"), guide = "none") +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_along(ct_lv_s5c), labels = rev(ct_lv_s5c), expand = c(0, 0)) +
    coord_cartesian(ylim = c(0.5, length(ct_lv_s5c) + 0.5), clip = "off") +
    labs(x = NULL, y = NULL) +
    fcgl_theme_supp(grid = TRUE) +
    theme(
      axis.text.x = element_blank(),
      axis.text.y = element_text(colour = "black", size = FCG$axis_text),
      panel.grid = element_blank(),
      panel.spacing.x = unit(0.08, "cm"),
      strip.text = element_text(size = FCG$strip_text, lineheight = 0.9, vjust = 0),
      legend.position = "right",
      legend.title = element_text(size = FCG$legend_title, angle = 90, vjust = 0.5),
      legend.title.position = "left",
      legend.text = element_text(size = FCG$legend_text),
      legend.key.width = unit(0.25, "cm"),
      legend.key.height = unit(0.45, "cm"),
      plot.margin = margin(2, 2, 20, 2)
    )
}

p_s5c <- row_s5c(grp_lab_s5c[1:4], TRUE) / row_s5c(grp_lab_s5c[5], FALSE) +
  plot_layout(guides = "collect")

ggsave(
  filename = "/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels/FigS10C_chain_enzymes_celltype_expression.pdf",
  plot = p_s5c,
  width = SUPP$full / 25.4,
  height = 95 / 25.4,
  units = "in",
  device = cairo_pdf
)


### Fig. S10 - Assemble full figure (supp_figures/FigureS10.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S10"))
