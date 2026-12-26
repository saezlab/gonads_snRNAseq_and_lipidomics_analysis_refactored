#!/usr/bin/env Rscript
### Pnpla3 heterozygous knockout (hetKO) liver lipidome: the negative result behind Figure S10C ###
#
# Added 20 December 2026. Why this script exists: Figure S10 opens with Pnpla3,
# the candidate the field would reach for first, and the honest second panel is
# the one that takes it off the table. (The panel was 3B of a main lipid figure that
# existed for part of 20 December 2026; a knockout-mouse schematic became its A that
# afternoon, and the whole figure became Supplementary Figure S10 that evening.) The
# heterozygous knockout's liver lipidome is
# indistinguishable from its controls, while gonadal sex, measured in the same
# run on the same control animals, moves hundreds of lipids. The panel is a
# negative result with its own positive control.
#
#   S10C  two contrasts from one fit of the same 21 livers: Pnpla3 hetKO
#         against control (females), and male against female (controls).
#
# Design, and its limits. 9 female hetKO, 7 female controls, 5 male controls,
# one batch, 8 pooled QC injections. There is no male hetKO, so the genotype
# contrast exists only in females. The two contrasts share the female controls;
# they are therefore taken as two coefficients of one model rather than plotted
# against each other, which would correlate their errors through the shared group.
# The delivery's label is "KO"; the mice are heterozygous knockouts of the allele
# B6N.129S6-Pnpla3tm1Eek/J, JAX 020621 (James, 24 December 2026). Age and diet are not
# recorded in the delivery (data/metabolomics/pnpla3ko/README.md).
#
# Cleaning follows the other hepatocyte lipidomics exactly: scripts/core/
# validation_enzyme_kd.R::ekd_merge reads the deduplicated Workflow 49 table (modes merged,
# one row per compound, highest-QC ion; standards, labelled features and non-lipids removed),
# names lipids through the Workflow 50 crosswalk and drops the repository's excluded classes
# and acyl-sphingolipid ontologies (22 Dec 2026, task 28/30).
# The fit is limma on log2 TIC, one coefficient per group, BH within each contrast.
#
# Run from the repository root:
#   Rscript scripts/reports/pnpla3_ko_lipidomics.R [--output=FRESH_DIR]
#
# Writes results/figure_panels/FigureS10/FigureS10C.pdf and, to
# results/current/03_gonadal_sex_biased_regulatory_circuitry/pnpla3/tables/,
# pnpla3ko_lipid_effects.csv (every lipid, both contrasts), pnpla3ko_feature_ledger.csv
# and pnpla3ko_input_provenance.csv. With --output=FRESH_DIR the same files go to
# FRESH_DIR/tables and FRESH_DIR/panels instead, for a run that is to be compared with
# the published tables rather than replace them.

if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
suppressPackageStartupMessages(library(ggplot2))

stopifnot(file.exists("scripts/core/validation_enzyme_kd.R"))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/core/cyp2c38_reference.R")
source("scripts/core/validation_enzyme_kd.R")   # ekd_read_mode, ekd_merge

msp_fs <- 7 / ggplot2::.pt                       # 7 pt in-panel labels

ROOT <- "data/metabolomics/pnpla3ko"
DELIVERY <- file.path(ROOT, "20250424_TissueLipidomics")
# With no argument the script writes the promoted copies where they live. --output=DIR sends the
# same files to a fresh directory instead, so the run can be repeated and compared against the
# published tables without writing into results/current.
OUT_RUN <- local({
  hit <- grep("^--output=", commandArgs(TRUE), value = TRUE)
  if (!length(hit)) return(NULL)
  if (length(hit) > 1L) stop("Duplicate --output", call. = FALSE)
  out <- analysis_assert_not_approved_output(sub("^--output=", "", hit))
  if (file.exists(out)) stop("Choose a fresh output directory: ", out, call. = FALSE)
  out
})
OUT_TAB <- if (is.null(OUT_RUN)) "results/current/03_gonadal_sex_biased_regulatory_circuitry/pnpla3/tables" else file.path(OUT_RUN, "tables")
PANEL <- if (is.null(OUT_RUN)) "results/figure_panels/FigureS10" else file.path(OUT_RUN, "panels")
GROUPS <- c("Female-Ctrl", "Female-KO", "Male-Ctrl")
# Fixed by the 24 April 2025 delivery; a different input fails loudly.
EXPECTED <- list(rows = c(neg = 394L, pos = 812L), kept = 811L, qc = 8L,
  experiment = "pnpla3ko_liver_20250424")

for (d in c(OUT_TAB, PANEL)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

samples <- utils::read.csv(file.path(ROOT, "samples.csv"), stringsAsFactors = FALSE)
samples$group <- factor(samples$group, levels = GROUPS)
stopifnot(nrow(samples) == 21L, !anyNA(samples$group),
          identical(as.integer(table(samples$group)), c(7L, 9L, 5L)))

paths <- c(pos = file.path(DELIVERY, "pos/Normalized_TIC/Normalized-TIC_curated.txt"),
           neg = file.path(DELIVERY, "neg/Normalized_TIC/Normalized-TIC_curated.txt"))
stopifnot(all(file.exists(paths)))

merged <- ekd_merge(paths, samples, EXPECTED)
y <- merged$y

## ---- one fit, two coefficients ---------------------------------------------
##
## The hetKO contrast is within females and the sex contrast is within controls,
## so neither borrows the other's group difference; they share only the variance
## estimate, which is what makes them comparable on one pair of axes.

design <- stats::model.matrix(~ 0 + group, data = samples)
## limma needs syntactic names in the contrast formulae; GROUPS keeps the delivered ones.
colnames(design) <- c("FemaleCtrl", "FemaleKO", "MaleCtrl")
stopifnot(identical(colnames(y), samples$sample_id))
fit <- limma::lmFit(y, design)
contrasts <- limma::makeContrasts(knockout = FemaleKO - FemaleCtrl,
                                  sex = MaleCtrl - FemaleCtrl, levels = design)
fit <- limma::eBayes(limma::contrasts.fit(fit, contrasts))

CONTRASTS <- c(knockout = "Pnpla3 hetKO vs control, females",
               sex = "Male vs female, controls")
effects <- do.call(rbind, lapply(names(CONTRASTS), function(key) {
  t <- limma::topTable(fit, coef = key, number = Inf, sort.by = "none", adjust.method = "BH")
  data.frame(lipid = rownames(t), contrast = key, contrast_label = CONTRASTS[[key]],
             logFC = t$logFC, AveExpr = t$AveExpr, t = t$t, P.Value = t$P.Value,
             adj.P.Val = t$adj.P.Val, stringsAsFactors = FALSE)
}))
chains <- merged$ledger[merged$ledger$fate == "kept", c("canonical_lipid", "lipid_class", "ontology", "ion_mode")]
effects <- cbind(effects, chains[match(effects$lipid, chains$canonical_lipid), -1L])

n_lipid <- nrow(y)
hits <- vapply(split(effects$adj.P.Val <= 0.05, effects$contrast), sum, integer(1L))
utils::write.csv(effects, file.path(OUT_TAB, "pnpla3ko_lipid_effects.csv"), row.names = FALSE, na = "")
utils::write.csv(merged$ledger, file.path(OUT_TAB, "pnpla3ko_feature_ledger.csv"), row.names = FALSE, na = "")
utils::write.csv(data.frame(path = c(unname(paths), file.path(ROOT, "samples.csv")),
  sha256 = vapply(c(unname(paths), file.path(ROOT, "samples.csv")), digest::digest,
                  character(1L), file = TRUE, algo = "sha256")),
  file.path(OUT_TAB, "pnpla3ko_input_provenance.csv"), row.names = FALSE)

## ---- S10C: nothing on the genotype axis, everything on the sex axis ---------
##
## Two volcanoes on shared axes. No colour encodes sex here - the sexes are a
## contrast, not a grouping - so the significant lipids are black and the rest grey.

plot_data <- effects
plot_data$facet <- factor(plot_data$contrast, levels = c("knockout", "sex"),
                          labels = c("Pnpla3 hetKO\nvs control, females",
                                     "Male vs female,\ncontrols"))
plot_data$called <- plot_data$adj.P.Val <= 0.05
plot_data$y <- -log10(plot_data$adj.P.Val)
x_max <- ceiling(max(abs(plot_data$logFC)))

counts <- data.frame(facet = levels(plot_data$facet),
                     label = sprintf("%s of %s", format(hits[c("knockout", "sex")], big.mark = ","),
                                     format(n_lipid, big.mark = ",")))
counts$facet <- factor(counts$facet, levels = levels(plot_data$facet))

p_3c <- ggplot(plot_data[order(plot_data$called), ], aes(logFC, y)) +
  geom_hline(yintercept = -log10(0.05), linewidth = 0.25, colour = "grey55", linetype = "22") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey55") +
  geom_point(aes(colour = called), shape = 16, size = 0.75, stroke = 0) +
  geom_text(data = counts, aes(x = -x_max, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.05, vjust = 1.5, size = msp_fs, family = manuscript_panel_font,
            colour = "grey25") +
  scale_colour_manual(values = c("FALSE" = "grey78", "TRUE" = "black"), guide = "none") +
  scale_x_continuous(limits = c(-x_max, x_max), breaks = seq(-6, 6, 3),
                     labels = msp_sparse_labels(c(-6, 0, 6))) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.16))) +
  ## Portrait, the two contrasts stacked (James, 20 December 2026: "pls do the same for C",
  ## after asking for B and F to be "longer than they are wide"). The contrasts keep their
  ## shared axes; only the direction they are laid out in changed.
  facet_wrap(~ facet, ncol = 1) +
  labs(x = "Lipid log2 fold change", y = "\u2212log10 BH q") +
  msp_theme() +
  theme(panel.spacing.y = unit(2.4, "mm"), strip.text = element_text(size = 7, lineheight = 1.05))

manuscript_panel_graphics(p_3c, file.path(PANEL, "FigureS10C"), 52, 78)

cat(sprintf("Pnpla3 hetKO lipidomics: %d lipids from %d samples (%s).\n", n_lipid, ncol(y),
            paste(sprintf("%s %d", GROUPS, as.integer(table(samples$group))), collapse = ", ")))
cat(sprintf("BH 5%%: hetKO %d of %d; sex %d of %d. Largest |log2FC|: hetKO %.2f, sex %.2f.\n",
            hits[["knockout"]], n_lipid, hits[["sex"]], n_lipid,
            max(abs(effects$logFC[effects$contrast == "knockout"])),
            max(abs(effects$logFC[effects$contrast == "sex"]))))
cat(sprintf("Smallest hetKO q: %.3g (%s).\n",
            min(effects$adj.P.Val[effects$contrast == "knockout"]),
            effects$lipid[effects$contrast == "knockout"][which.min(effects$adj.P.Val[effects$contrast == "knockout"])]))
