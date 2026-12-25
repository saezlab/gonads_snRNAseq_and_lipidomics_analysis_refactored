# Candidate supplementary panel (23 Dec 2026, not yet assigned a figure number): external
# validation of the inferred transcription-factor layers of Figures 3 and 5 against the young
# (3-month) Sarker et al. 2026 mouse liver multiome (Nat Cell Biol, doi:10.1038/s41556-026-02138-w;
# GEO GSE328206).
#   A     Figure 3 layer: our hepatocyte gonadal transcription-factor activity (testes versus
#         ovaries) against the same inference run on that cohort's own male-versus-female
#         contrast. Factors drawn in Figure 3B and S14A are marked.
#   B, C  Figure 5 zonal layers, zone by zone, with the transcription factors that are nodes of
#         that zone's networks marked.
#   D     The ATAC half of the same libraries, which no one had used: sex-differential
#         accessibility of consensus peaks grouped by the sex specificity of the published mouse
#         liver DHS they fall on (Rampersaud et al. 2023).
# D is included because it is the independent check on the chromatin layer. It is NOT a
# transcription-factor panel: motif-level accessibility and regulon activity inferred from
# expression are uncorrelated even within this cohort's own matched RNA and ATAC
# (README_atac_tf_activity.md), so no chromatin-versus-inferred-activity panel is drawn.
# Their mice are gonadally intact: all of this corroborates the inferred activities, not the
# gonadal attribution. Inputs are saved results only; nothing is refitted.
# Usage: Rscript scripts/reports/ncb_tf_activity_validation_panel.R --output=FRESH_DIR
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")

args <- commandArgs(TRUE)
out <- sub("^--output=", "", grep("^--output=.+", args, value = TRUE))
if (length(out) != 1L) stop("Usage: Rscript scripts/reports/ncb_tf_activity_validation_panel.R --output=FRESH_DIR")
if (file.exists(out)) stop("Choose a fresh output directory: ", out)

val_dir <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/external_validation/ncb_liver_multiome"
net_dir <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks"
per_tf <- utils::read.csv(file.path(val_dir, "tf_activity_sex_per_tf.csv"))
conc <- utils::read.csv(file.path(val_dir, "tf_activity_sex_concordance.csv"))
dhs <- utils::read.csv(file.path(val_dir, "consensus_peak_dhs_class.csv.gz"))
anchor <- utils::read.csv(file.path(val_dir, "atac_vs_waxman_sex_dhs.csv"))

STRONG <- 2
CAP <- 8
pt <- function(x) x / ggplot2::.pt
lw <- function(x) x / (ggplot2::.pt * .75)
# Exponents cannot be set in a plain text annotation without plotmath, which would have to be
# built per panel; the exact p values are in tf_activity_sex_concordance.csv and in the legend.
fmt_p <- function(p) if (p >= 1e-3) sprintf("p = %.2g", p) else "p < 0.001"
panel_theme <- function() {
  msp_theme(8) + ggplot2::theme(
    text = ggplot2::element_text(size = 7),
    axis.text = ggplot2::element_text(size = 7, colour = "black"),
    axis.title = ggplot2::element_text(size = 7),
    plot.title = ggplot2::element_text(size = 8, face = "plain", hjust = .5),
    axis.line = ggplot2::element_line(linewidth = lw(.2)),
    axis.ticks = ggplot2::element_line(linewidth = lw(.2)))
}

net_tfs <- lapply(c(ova_central = "cormat_ova_central", Ovaries_portal = "cormat_Ovaries_portal",
                    testes_central = "cormat_testes_central", testes_portal = "cormat_testes_portal"),
  function(f) {
    a <- utils::read.csv(file.path(net_dir, paste0(f, "_ATT.csv")), check.names = FALSE)
    a$gene[a$type == "TF"]
  })
row_of <- function(pat) {
  i <- grep(pat, conc$comparison, fixed = TRUE)
  stopifnot(length(i) >= 1)
  conc[i[1], ]
}

scatter <- function(x, y, row, title, highlight) {
  d <- data.frame(TF = per_tf$TF, x = x, y = y)
  d <- d[is.finite(d$x) & is.finite(d$y), ]
  stopifnot(nrow(d) == row$n_tf,
    abs(stats::cor(d$x, d$y, method = "spearman") - row$spearman_rho) < 1e-10,
    sum(abs(d$x) > STRONG) == row$n_strong)
  d$group <- ifelse(abs(d$x) <= STRONG, "other",
                    ifelse(d$x > 0, "Gonadal male", "Gonadal female"))
  d$node <- d$TF %in% highlight
  d$xc <- pmax(-CAP, pmin(CAP, d$x))
  d$yc <- pmax(-CAP, pmin(CAP, d$y))
  d <- d[order(d$group != "other", d$node), ]
  note <- sprintf("rho = %.2f\n%s\n%.0f%% same sign\nof %d strongly active",
    row$spearman_rho, fmt_p(row$spearman_p), row$pct_strong_agree, row$n_strong)
  p <- ggplot2::ggplot(d, ggplot2::aes(xc, yc)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = lw(.15), colour = "grey85") +
    ggplot2::geom_vline(xintercept = 0, linewidth = lw(.15), colour = "grey85") +
    ggplot2::geom_point(ggplot2::aes(colour = group, size = node), stroke = 0) +
    ggplot2::scale_size_manual(values = c(`FALSE` = .5, `TRUE` = 1.2), guide = "none") +
    ggplot2::scale_colour_manual(values = c(other = "#D2D2D2",
      "Gonadal male" = GONADAL_COLORS[["Testes"]],
      "Gonadal female" = GONADAL_COLORS[["Ovaries"]]), guide = "none") +
    ggplot2::annotate("text", x = -CAP + .3, y = CAP, label = note, hjust = 0, vjust = 1,
      size = pt(6), lineheight = 1, family = manuscript_panel_font) +
    ggplot2::scale_x_continuous(limits = c(-CAP, CAP), breaks = c(-8, -4, 0, 4, 8)) +
    ggplot2::scale_y_continuous(limits = c(-CAP, CAP), breaks = c(-8, -4, 0, 4, 8)) +
    ggplot2::coord_fixed(expand = TRUE) +
    ggplot2::labs(title = title, x = "FCG gonadal TF activity",
                  y = "Sarker 2026 TF activity\n(male versus female)") +
    panel_theme()
  list(plot = p, data = d[, c("TF", "x", "y", "group", "node")])
}

f3_nodes <- per_tf$TF[per_tf$in_figure3_network]
A <- scatter(per_tf$ours_hepatocyte_gonadal, per_tf$theirs_overall,
  row_of("Figure 3 layer: hepatocyte gonadal"), "Hepatocytes", f3_nodes)
B <- scatter(per_tf$ours_pericentral, per_tf$theirs_pericentral,
  row_of("Figure 5 pericentral"), "Pericentral",
  unique(c(net_tfs$ova_central, net_tfs$testes_central)))
C <- scatter(per_tf$ours_periportal, per_tf$theirs_periportal,
  row_of("Figure 5 periportal"), "Periportal",
  unique(c(net_tfs$Ovaries_portal, net_tfs$testes_portal)))

# D: the chromatin check. Published DHS classes on the x axis, our re-analysis of their ATAC on
# the y axis. Boxes without outliers; the point cloud is too dense to show and adds nothing.
a1 <- anchor[anchor$contrast == "overall", ]
dd <- dhs[!is.na(dhs$dhs_class), ]
stopifnot(sum(dd$dhs_class == "male") == a1$n_male_dhs_peaks,
          sum(dd$dhs_class == "female") == a1$n_female_dhs_peaks)
n_of <- table(dd$dhs_class)
lev <- sprintf("%s\n%s", c("Male", "Neither", "Female"),
               trimws(format(as.integer(n_of[c("male", "sex_indep", "female")]), big.mark = ",")))
dd$class <- factor(setNames(lev, c("male", "sex_indep", "female"))[dd$dhs_class], levels = lev)
D <- list(data = dd, plot =
  ggplot2::ggplot(dd, ggplot2::aes(class, pmax(-15, pmin(15, t_overall)))) +
    ggplot2::geom_hline(yintercept = 0, linewidth = lw(.15), colour = "grey85") +
    ggplot2::geom_boxplot(ggplot2::aes(fill = class), width = .6, outlier.shape = NA,
      linewidth = lw(.2), colour = "grey25") +
    ggplot2::scale_fill_manual(values = setNames(
      c(GONADAL_COLORS[["Testes"]], "#D2D2D2", GONADAL_COLORS[["Ovaries"]]), levels(dd$class)),
      guide = "none") +
    # the percentages belong in the legend: four lines of text do not fit this panel width
    ggplot2::annotate("text", x = c(1, 3), y = c(17, -17), vjust = c(1, 0), hjust = .5,
      size = pt(6), family = manuscript_panel_font,
      colour = unname(GONADAL_COLORS[c("Testes", "Ovaries")]),
      label = sprintf(c("%.0f%%", "%.0f%%"),
        c(a1$pct_male_dhs_more_open_in_males, a1$pct_female_dhs_more_open_in_females))) +
    ggplot2::scale_y_continuous(limits = c(-19, 19), breaks = c(-15, -5, 5, 15)) +
    ggplot2::labs(title = "Chromatin", x = "Published liver DHS",
      y = "Sarker 2026 accessibility\n(male versus female, t)") +
    panel_theme())

plot <- patchwork::wrap_plots(A$plot, B$plot, C$plot, D$plot, nrow = 1,
                              widths = c(1, 1, 1, 1))
dir.create(out, recursive = TRUE)
files <- manuscript_panel_graphics(plot, file.path(out, "ncb_tf_activity_validation"),
                                   width = 168, height = 52)
utils::write.csv(rbind(cbind(panel = "A", A$data), cbind(panel = "B", B$data),
                       cbind(panel = "C", C$data)),
  file.path(out, "ncb_tf_activity_validation_points.csv"), row.names = FALSE)
utils::write.csv(D$data[, c("peak_id", "dhs_class", "t_overall")],
  file.path(out, "ncb_tf_activity_validation_dhs.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
message("Wrote ", paste(files, collapse = ", "))
