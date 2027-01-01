# Figure 2, panels D and F: the lipid-enzyme panel in the mouse liver proteome (TMT).
#
#   Rscript scripts/reports/mouse_proteome_panels.R [--output=DIR] [--source-data=DIR]
#
#   old 2D  one row per enzyme group, one point per enzyme, male minus female t-statistic
#   old 2F  RNA against protein: gonadal sex bias in FCG hepatocytes against sex bias in the proteome
#
# Both panels read the 6,490 genes measured in FCG hepatocyte RNA and in the TMT proteome
# (proteomics_rna_concordance.csv, Workflow 02) and the enzyme panel of Workflow 26. D draws every enzyme of the
# panel among them; F colors those expressed in hepatocytes by their gonadal bias in RNA. A row of D is
# tinted where its group score passes q <= 0.10, the cut-off of Figure 1J. The values behind both
# panels are written beside the other sources of the enzyme panel.
args <- commandArgs(TRUE)
opt <- function(key, default) {
  hit <- grep(paste0("^--", key, "="), args, value = TRUE)
  if (length(hit)) sub("^[^=]*=", "", hit[1L]) else default
}
setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
suppressPackageStartupMessages(library(ggplot2))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/sphingolipid_chain_length_panels.R")   # panel_geometry, place_labels, label_layers
source("scripts/workflows/26_enzyme_panel.R")                  # ep_fits, ep_table
OUT <- opt("output", "results/figure_panels/Figure2")
# Both panels of this script left Figure 2 on 1 January 2027, when the figure was rebuilt: the class
# means of the new Figure 2F carry the proteome, and the RNA-against-protein cloud is not in the figure.
# They keep the letters they had, with the enzyme-class one qualified because old_Figure2D.pdf was
# already taken by the first-generation Figure 2D.
ORPHANED <- opt("output", "results/figure_panels/orphaned_panels")
SRC <- opt("source-data", if (any(grepl("^--output=", args))) OUT else
  "results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data")
LIMIT <- 10     # an enzyme or gene beyond +/-10 t is drawn on the limit
Q <- .10
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(ORPHANED, recursive = TRUE, showWarnings = FALSE)

genes <- utils::read.csv(paste0("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/",
                                "pseudobulk/proteomics_rna_concordance.csv"))
panel <- ep_table(ep_fits(), "expanded")
stopifnot("a gene of the concordance table is listed twice" = !anyDuplicated(genes$ID),
          "an enzyme is listed twice" = !anyDuplicated(panel$gene))
clip <- function(v) pmax(pmin(v, LIMIT), -LIMIT)
sex_symbol <- function(symbol, colour)
  sprintf("<b style='color:%s;font-size:9.5pt'>%s</b>", colour, symbol)
sexes <- sprintf("%s \u2212 %s", sex_symbol("\u2642", MALE), sex_symbol("\u2640", FEMALE))
margins <- margin(2, 1, 2, 1, "mm")

## ---- D: the enzyme groups -----------------------------------------------------
d <- data.frame(gene = panel$gene, group = as.character(panel$group),
                tmt_t = genes$proteo[match(panel$gene, genes$ID)])
d <- d[!is.na(d$tmt_t), ]
d <- d[order(d$group, d$gene), ]
n <- table(d$group)
tests <- do.call(rbind, lapply(names(n), function(g) {
  r <- stats::cor(genes$proteo, genes$ID %in% d$gene[d$group == g])
  score <- r * sqrt((nrow(genes) - 2) / (1 - r^2))
  data.frame(group = g, enzymes = as.integer(n[[g]]), group_score = score,
             group_p = 2 * stats::pt(-abs(score), nrow(genes) - 2))
}))
tests$group_q <- stats::p.adjust(tests$group_p, "BH")
print(tests, digits = 3, row.names = FALSE)
rows <- names(sort(tapply(d$tmt_t, d$group, mean), decreasing = TRUE))   # most male-biased at the foot
long <- data.frame(group = factor(d$group, rows), t = clip(d$tmt_t))
long$side <- ifelse(long$t < 0, "female", "male")
cat(sprintf("old 2D: %d enzymes in %d groups, %d drawn on the +/-%g limit, %d rows tinted\n", nrow(d),
            length(rows), sum(abs(d$tmt_t) > LIMIT), LIMIT, sum(tests$group_q <= Q)))
stopifnot("too many enzymes of old Figure 2D are held at its axis limit" = mean(abs(d$tmt_t) > LIMIT) < .05,
          "an enzyme group of old Figure 2D has no label" = all(rows %in% unique(panel$group)))
hit <- tests[tests$group_q <= Q, ]
hit$y <- match(hit$group, rows)
hit$fill <- vapply(hit$group_score, function(s)
  grDevices::colorRampPalette(c("white", if (s < 0) FEMALE else MALE))(100L)[16L], "")
names_of <- c("Head group and backbone" = "Head group/\nbackbone",
              "Storage and mobilisation" = "Storage/\nmobilization",
              "Sphingoid base and N-acyl length" = "Sphingoid base/\nN-acyl",
              "Phospholipid remodelling" = "Phospholipid\nremodeling")
stopifnot("a group renamed for old Figure 2D is no longer in the panel" = all(names(names_of) %in% rows))
label <- function(x) sprintf("%s (%d)", ifelse(x %in% names(names_of), names_of[x], x), n[x])
pD <- ggplot(long, aes(t, group)) +
  geom_rect(data = hit, aes(xmin = -Inf, xmax = Inf, ymin = y - .5, ymax = y + .5), fill = hit$fill,
            inherit.aes = FALSE) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32", linewidth = .24) +
  geom_point(aes(colour = side), alpha = .85, size = 1.1, stroke = 0,
             position = position_jitter(height = .24, width = 0, seed = 1)) +
  scale_colour_manual(values = c(female = FEMALE, male = MALE), guide = "none") +
  scale_x_continuous(breaks = c(-10, 0, 10), limits = c(-LIMIT, LIMIT), labels = msp_minus) +
  scale_y_discrete(limits = rows, labels = label) +
  labs(x = sprintf("**TMT proteome**<br>(t-statistic, %s)", sexes), y = NULL) +
  msp_theme(8) + msp_markdown_titles("x") +
  theme(axis.text = element_text(size = 7), axis.text.y = element_text(lineheight = .85),
        plot.margin = margins)
manuscript_panel_graphics(pD, file.path(ORPHANED, "old_Figure2D_enzymes"), 146 * 25.4 / 72, 196 * 25.4 / 72)
utils::write.csv(cbind(d, tests[match(d$group, tests$group), -(1:2)]),
                 file.path(SRC, "old_Figure2D_mouse_proteome_by_group.csv"), row.names = FALSE)

## ---- F: RNA against protein -----------------------------------------------------
enzymes <- panel[panel$expressed_hepatocytes, ]
i <- match(genes$ID, enzymes$gene)
genes$kind <- ifelse(is.na(i), "gene",
  ifelse(enzymes$sex_biased[i], paste0(enzymes$direction[i], "-biased"), "not biased"))
drawn <- genes[genes$kind != "gene", ]
biased <- drawn[drawn$kind != "not biased", ]
r_all <- stats::cor.test(genes$RNA, genes$proteo)
r_enzymes <- stats::cor.test(drawn$RNA, drawn$proteo)
r_biased <- stats::cor.test(biased$RNA, biased$proteo)
held <- abs(genes$RNA) > LIMIT | abs(genes$proteo) > LIMIT
cat(sprintf(paste0("old 2F: %d genes r = %.3f (p = %.2g); %d enzymes r = %.3f (p = %.2g); %d sex-biased ",
                   "enzymes r = %.3f, %d with the same sign; %d genes on the +/-%g limit, %d of them enzymes\n"),
            nrow(genes), r_all$estimate, r_all$p.value, nrow(drawn), r_enzymes$estimate, r_enzymes$p.value,
            nrow(biased), r_biased$estimate, sum(biased$RNA * biased$proteo > 0), sum(held), LIMIT,
            sum(held & genes$kind != "gene")))
stopifnot("too many genes of old Figure 2F are held at its axis limits" = mean(held) < .05)
utils::write.csv(genes[c("ID", "RNA", "proteo", "kind")],
                 file.path(SRC, "old_Figure2F_rna_protein_source.csv"), row.names = FALSE)

g <- genes[order(match(genes$kind, c("gene", "not biased", "female-biased", "male-biased"))), ]
g$x <- clip(g$RNA)
g$y <- clip(g$proteo)
line <- data.frame(x = seq(-LIMIT, LIMIT, length.out = 300))
line$y <- unname(stats::predict(stats::lm(proteo ~ RNA, genes), data.frame(RNA = line$x)))
line <- line[abs(line$y) <= LIMIT, ]
colours <- c("female-biased" = FEMALE, "male-biased" = MALE, "not biased" = "grey52", gene = "grey82")
F_X_TITLE <- "**Four Core Genotypes**<br>gonadal sex bias (t-statistic)"
F_Y_TITLE <- sprintf("**TMT proteome** sex bias<br>(t-statistic, %s)", sexes)
F_W <- 140; F_H <- 196
pF_base <- ggplot(g, aes(x, y)) +
  geom_point(data = g[g$kind == "gene", ], aes(colour = kind), size = .45, stroke = 0) +
  geom_point(data = g[g$kind != "gene", ], aes(colour = kind), size = 1) +
  geom_line(data = line, colour = "grey40", linewidth = .35) +
  scale_colour_manual(values = colours, guide = "none") +
  scale_x_continuous(breaks = seq(-10, 10, 5), limits = c(-LIMIT, LIMIT),
                     expand = expansion(mult = .04), labels = msp_minus) +
  scale_y_continuous(breaks = seq(-10, 10, 5), limits = c(-LIMIT, LIMIT),
                     expand = expansion(mult = .04), labels = msp_minus) +
  labs(x = F_X_TITLE, y = F_Y_TITLE,
       subtitle = sprintf("r = %.2f (all), %.2f (enzymes)", r_all$estimate, r_enzymes$estimate)) +
  msp_theme(8) + msp_markdown_titles(c("x", "y")) +
  theme(plot.subtitle = ggtext::element_markdown(size = 7, hjust = .5), plot.margin = margins)
geo <- panel_geometry(pF_base, F_W, F_H)
stopifnot("an axis title of old Figure 2F is longer than its axis" =
            all(msp_title_line_pt(F_X_TITLE) <= geo$w) && all(msp_title_line_pt(F_Y_TITLE) <= geo$h))
named <- g[g$ID %in% c("Elovl1", "Scd1"), ]
stopifnot("old Figure 2F has lost one of its named enzymes" = nrow(named) == 2L)
named$label <- named$ID
named$face <- "bold.italic"
named$own_r <- dot_r(1)
named$direction <- named$kind
points <- g[g$kind != "gene", ]
named <- place_labels(geo, named, hard = data.frame(x = points$x, y = points$y, r = dot_r(1)),
                      soft = data.frame(x = line$x, y = line$y, r = .8), min_leader = 3)
pF <- Reduce(`+`, label_layers(geo, named), pF_base)
check_geometry(pF, geo, F_W, F_H, "placing old Figure 2F's names moved its panel")
manuscript_panel_graphics(pF, file.path(ORPHANED, "old_Figure2F"), F_W * 25.4 / 72, F_H * 25.4 / 72)
