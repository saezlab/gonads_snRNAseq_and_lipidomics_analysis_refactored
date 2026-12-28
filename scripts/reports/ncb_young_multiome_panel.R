# Candidate supplementary panel (task 21 Dec #19, not yet assigned a figure number): external
# validation in the young (3-month) Sarker et al. 2026 mouse liver multiome (Nat Cell Biol,
# doi:10.1038/s41556-026-02138-w; GEO GSE328206).
#   A, B  Hepatocyte sex effect per zone: our FCG gonadal male versus female t (Table S10;
#         centraltestes_vs_centralova, portaltestes_vs_portalova) against the Sarker young
#         male versus female t in the same zone (re-zoned with this repository's workflow;
#         scripts/reports/ncb_young_multiome_crossval.R). Genes with |our t| > 5.4 (the Figure S6F
#         cut) are coloured by the sex they are biased to here; the text gives the share of those
#         genes with the same sign there, and Spearman rho over all matched genes.
#   C     Figure 3 TF layer against Sarker hepatocyte eRegulons (scATAC-supported): share of our
#         51 strong TFs that carry an eRegulon against the other 316 TFs scored, Fisher test.
# Their mice are gonadally intact: this corroborates that the sex-biased pattern is real, not the
# gonadal attribution. Inputs are saved results only; nothing is refitted.
# Usage: Rscript scripts/reports/ncb_young_multiome_panel.R --output=FRESH_DIR
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")

args <- commandArgs(TRUE)
out <- sub("^--output=", "", grep("^--output=.+", args, value = TRUE))
if (length(out) != 1L) stop("Usage: Rscript scripts/reports/ncb_young_multiome_panel.R --output=FRESH_DIR")
if (file.exists(out)) stop("Choose a fresh output directory: ", out)

zone_dir <- "results/current/04_pericentral_and_periportal_hepatocyte_bias/external_validation/ncb_young_multiome"
tf_dir <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/external_validation/ncb_liver_multiome"
ours <- utils::read.csv("results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS10_zonation_all_gene_t_statistics.csv")
agreement <- utils::read.csv(file.path(zone_dir, "agreement_with_fcg.csv"))
tf_summary <- utils::read.csv(file.path(tf_dir, "summary.csv"))
tf_value <- function(metric) tf_summary$value[tf_summary$metric == metric]

STRONG <- 5.4
CAP <- 20
pt <- function(x) x / ggplot2::.pt                       # text size in pt
lw <- function(x) x / (ggplot2::.pt * .75)               # line width in pt
fmt_p <- function(p) {
  e <- floor(log10(p)); m <- p / 10^e
  if (p >= 1e-3) sprintf("p = %.2g", p) else sprintf("p = %.1f %s 10^%d", m, "\u00d7", e)
}

zone_panel <- function(file, our_col, label, title) {
  theirs <- utils::read.csv(file.path(zone_dir, file))
  d <- merge(theirs[, c("gene", "t", "logFC")], ours[, c("gene", our_col)], by = "gene")
  names(d)[names(d) == our_col] <- "ours"
  d <- d[is.finite(d$ours), ]
  a <- agreement[agreement$comparison == label, ]
  # same numbers as the saved crossval (which compares their logFC sign with our t)
  strong <- abs(d$ours) > STRONG
  stopifnot(nrow(d) == a$n_matched, sum(strong) == a$n_ours_strong,
    abs(mean(sign(d$logFC[strong]) == sign(d$ours[strong])) - a$agree_ours_strong) < 1e-12,
    abs(stats::cor(d$logFC, d$ours, method = "spearman") - a$rho_all) < 1e-12)
  d$x <- pmax(-CAP, pmin(CAP, d$ours))
  d$y <- pmax(-CAP, pmin(CAP, d$t))
  d$group <- ifelse(!strong, "other", ifelse(d$ours > 0, "Gonadal male", "Gonadal female"))
  d <- d[order(d$group != "other"), ]
  note <- sprintf("%.1f%% same sign\n(%s genes, |t| > %.1f)\nrho = %.2f (%s genes)",
    100 * a$agree_ours_strong, format(a$n_ours_strong, big.mark = ","), STRONG,
    a$rho_all, format(a$n_matched, big.mark = ","))
  p <- ggplot2::ggplot(d, ggplot2::aes(x, y)) +
    ggplot2::geom_point(ggplot2::aes(colour = group), size = .45, stroke = 0) +
    ggplot2::scale_colour_manual(values = c(other = "#D2D2D2", "Gonadal male" = GONADAL_COLORS[["Testes"]],
      "Gonadal female" = GONADAL_COLORS[["Ovaries"]]), guide = "none") +
    # statistics in the empty lower-right quadrant, colour key in the empty upper-left one
    ggplot2::annotate("text", x = CAP, y = -CAP, label = note, hjust = 1, vjust = 0, size = pt(7),
      lineheight = .95, family = manuscript_panel_font) +
    ggplot2::annotate("text", x = -CAP, y = c(CAP, CAP - 3.2), label = c("Gonadal male-biased", "Gonadal female-biased"),
      colour = unname(GONADAL_COLORS[c("Testes", "Ovaries")]), hjust = 0, vjust = 1, size = pt(7), family = manuscript_panel_font) +
    ggplot2::scale_x_continuous(limits = c(-CAP, CAP), breaks = c(-20, -10, 0, 10, 20)) +
    ggplot2::scale_y_continuous(limits = c(-CAP, CAP), breaks = c(-20, -10, 0, 10, 20)) +
    ggplot2::coord_fixed(expand = TRUE) +
    ggplot2::labs(title = title, x = "FCG gonadal sex bias (t)", y = "Sarker 2026, 3 months\nsex bias (t)") +
    panel_theme()
  list(plot = p, data = d[, c("gene", "ours", "t", "logFC", "group")])
}

panel_theme <- function() {
  msp_theme(8) + ggplot2::theme(
    text = ggplot2::element_text(size = 7),
    axis.text = ggplot2::element_text(size = 7, colour = "black"),
    axis.title = ggplot2::element_text(size = 7),
    plot.title = ggplot2::element_text(size = 8, face = "plain", hjust = .5),
    axis.line = ggplot2::element_line(linewidth = lw(.2)),
    axis.ticks = ggplot2::element_line(linewidth = lw(.2)))
}

pc <- zone_panel("ncb_young_sex_contrast_pc.csv", "centraltestes_vs_centralova", "pericentral", "Pericentral hepatocytes")
pp <- zone_panel("ncb_young_sex_contrast_pp.csv", "portaltestes_vs_portalova", "periportal", "Periportal hepatocytes")

tf <- data.frame(set = factor(c("Figure 3\nstrong", "Other\nscored"), levels = c("Figure 3\nstrong", "Other\nscored")),
  n = c(tf_value("strong_tf_layer"), tf_value("tfs_scored_ours") - tf_value("strong_tf_layer")),
  pct = c(tf_value("pct_strong_with_eregulon"), tf_value("pct_other_with_eregulon")))
tf$k <- round(tf$n * tf$pct / 100)
stopifnot(tf$k[1] == tf_value("shared"))
tf_note <- sprintf("OR %.2f (%.2f-%.2f)\n%s", tf_value("fisher_or"), tf_value("fisher_ci_low"),
  tf_value("fisher_ci_high"), fmt_p(tf_value("fisher_p")))
tf_plot <- ggplot2::ggplot(tf, ggplot2::aes(set, pct)) +
  ggplot2::geom_col(width = .6, fill = c("grey30", "grey75")) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%d/%d", k, n)), vjust = -.4, size = pt(7), family = manuscript_panel_font) +
  ggplot2::annotate("text", x = 1.5, y = 39, label = tf_note, size = pt(7), lineheight = .95, family = manuscript_panel_font) +
  ggplot2::scale_y_continuous(limits = c(0, 45), breaks = c(0, 10, 20, 30, 40), expand = c(0, 0)) +
  ggplot2::labs(title = "TF layer", x = NULL, y = "TFs with a hepatocyte\neRegulon (%)") +
  panel_theme()

# No panel letters: they are set in Illustrator at 12 pt when the panel is placed.
plot <- patchwork::wrap_plots(pc$plot, pp$plot, tf_plot, nrow = 1, widths = c(1, 1, .5))

dir.create(out, recursive = TRUE)
files <- manuscript_panel_graphics(plot, file.path(out, "ncb_young_multiome_validation"), width = 168, height = 62)
utils::write.csv(rbind(cbind(zone = "pericentral", pc$data), cbind(zone = "periportal", pp$data)),
  file.path(out, "ncb_young_multiome_validation_points.csv"), row.names = FALSE)
utils::write.csv(tf, file.path(out, "ncb_young_multiome_validation_tf_layer.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
message("Wrote ", paste(files, collapse = ", "))
