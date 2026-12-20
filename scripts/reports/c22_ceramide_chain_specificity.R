### C22:0 ceramide chain specificity (Figure 3H, 3J-3L and Figure S11C) ###
#
# Added 17 December 2026. Why this script exists: the CSB335 lipid-treatment
# experiment (Figure S16A, Tables S21 and S31) shows that of six applied lipids
# only Cer(d18:1/22:0) remodels the hepatocyte transcriptome and lipidome. On its
# own that is an isolated in vitro observation. The analyses here supply the
# missing premise and the controls that make it a claim about sex-biased lipid
# signalling:
#
#   S11C C22 is the only N-acyl chain length that is male-biased in the FCG liver
#        lipidome, and the same male bias appears in an independent wild-type
#        cohort on standard diet.
#   3H   Each enzyme removes its own end of the chain axis: Cers6 knockdown
#        depletes C16 sphingolipids, Elovl1 knockdown depletes C24+, and neither
#        touches the other's range.
#   3J   Delivery is specific: each applied species rises in its own arm and
#        essentially nowhere else.
#   3K   C22 is also the only applied chain that changed transcription.
#   3L   What the C22:0 response is: MYC/E2F/mTORC1/UPR up against xenobiotic,
#        bile-acid, coagulation and fatty-acid metabolism down, i.e. loss of the
#        mature hepatocyte programme.
#
# 20 December 2026, first pass: the chain axis, the delivery panel and the enrichment
# were Figures S16C, S16D and S16E until the
# figure split gave the chain-length result its own main figure. They are drawn in the
# main-figure style (msp_theme, manuscript_panel_graphics) rather than the supplementary
# one; nothing they plot changed. Figure S16 keeps A and B.
#
# 20 December 2026, second pass (James: "we need to clean this figure up. i want related
# data grouped"): Figure 3 is four blocks - the obvious candidate (Pnpla3, 3A, see
# pnpla3_candidate_panels.R), the chain axis (3B-3C), the enzymes that set it (3D), and
# the perturbation (3E-3I). Two consequences here. The old 3A was a stacked pair whose
# top half was the FCG chain curve and whose bottom half was a perturbation result; the
# top half is now the grey reference curve of 3C, so plotting it twice would be
# duplication, and only the bottom half survives, as 3G. And 3C gained that grey FCG
# curve beside the independent cohort, which is shown on its standard-diet arm alone
# because the Western diet is not introduced until Figure 7 (James: "3C comes way too
# early because we dont introduce Western Diet until Fig 7").
#
# Later the same day the Pnpla3 block lost its zonation panel to Figure 5, because it
# would have introduced zonation two figures early, and every letter from C onwards moved
# up by one.
#
# 20 December 2026, third pass. Three changes, all the author's. The Pnpla3 knockout
# lipidome became 3B. The chain-axis replication left the main figure for Figure S11C
# ("move current panel C (the one with independent wild type validation) to supp, because
# very similar conceptually to current B"), joining the acyl-chain decomposition panels;
# it is still drawn here, in the main-figure style, because nothing about the panel
# changed but its destination. And an siRNA schematic and a knockdown-efficiency panel
# went in ahead of the enzyme panel, which is why the letters here end at 3J.
#
# 20 December 2026, fourth pass. A knockout-mouse schematic, drawn by hand like the one
# in Figure 4, became 3A, so every panel of Figure 3 moved up one letter and the figure
# then ended at 3K. A fifth pass the same evening added an in vivo panel of the two enzymes'
# own sex bias as 3E, which moved everything here up one letter again: the figure ends at 3L.
#
# Not included, deliberately: decoupleR ULM TF activities on the MSigDB GTRD
# collection. 194 of 409 TFs pass BH in the C22 arm and the top scores are
# chromatin factors (HSD17B8, DIDO1, KAT5, SETD1A), which is the promoter-
# proximity bias of GTRD rather than a result. The hallmark and GO enrichments
# below are the interpretable layer.
#
# Inputs are saved result tables only; nothing is refitted.
#   results/current/01_.../lipidomic/ttop_full_list.RData       FCG gonadal lipid effect
#   results/current/03_.../supplementary_tables/TableS21_...csv CSB335 RNA, limma vs VO
#   results/current/03_.../in_vitro_validation/lipid_treatment/ CSB335 lipids (Table S31,
#                                                               applied_species_uptake)
#   results/current/06_.../cf453_direct_diet/tables/lipid_results.csv  CF453 lipids
#
# Run:
#   Rscript scripts/reports/c22_ceramide_chain_specificity.R
#
# Writes panels to results/figure_panels/Figure3/ (H, J, K, L) and
# results/figure_panels/FigureS11/ (C), and tables to
# results/current/03_sphingolipid_chain_length_and_sex_bias/chain_specificity/tables/.

## ---- locate this script's own directory ------------------------------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
SCRIPT_DIR <- if (length(.f)) dirname(normalizePath(.f[1])) else getwd()
FCGL_FIGDIR <- Sys.getenv("FCGL_FIGDIR", file.path(SCRIPT_DIR, "..", "figures"))
FCGL_FIGDIR <- normalizePath(FCGL_FIGDIR, mustWork = TRUE)
## fcgl_theme.R re-derives FCGL_FIGDIR from the --file argument unless the
## environment variable is set, and that would point at scripts/reports/.
Sys.setenv(FCGL_FIGDIR = FCGL_FIGDIR)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))   # sources fcgl_paths.R, defines FCGL_REPO
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

repo <- function(...) file.path(FCGL_REPO, ...)
## These tables are Figure 3's own, so they moved to the new section 03 on 20 December 2026
## along with the panels; the experiment they summarise still lives in section 04.
out_tab <- repo("results/current/03_sphingolipid_chain_length_and_sex_bias",
                "chain_specificity/tables")
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
panel_main <- repo("results/figure_panels/Figure3")
panel_supp <- repo("results/figure_panels/FigureS11")
for (d in c(panel_main, panel_supp)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
source(repo("scripts/reports/manuscript_panel_io.R"))   # msp_theme, manuscript_panel_graphics

## Palette: red and blue are reserved for female and male (James, 20 December 2026).
## One panel here earns them. In 3F the two named arms are the two enzymes that set the
## ends of the chain axis, and each carries the sex bias of the end it makes: in FCG
## hepatocytes Cers6 is female-biased (gonadal t -9.61) and Elovl1 male-biased (+5.48),
## both null on chromosomal sex (+0.71, -0.15; Table S3). So the colour is the enzyme's
## own sex bias, not a label for two genes, and James asked for it on that condition:
## "are cers6 and elovl1 sex biased in their expression? if so, you can make them red
## and blue". Everything else in the script stays greyscale.
FEMALE    <- "#e54141"
MALE      <- "#4173d8"
HIGHLIGHT <- "black"
GREY      <- "grey75"

## N-acyl chain length, by the same rule as the published chain panels
## (scripts/reports/saved_panels_lipids.R::msp_lipid_chains, Figure S13): a
## sphingolipid is chain-resolved when its inner name splits into exactly two
## chains across "_" or "/" and contains "/"; the N-acyl chain is the second,
## stripped of ";O"/"(2OH)" suffixes and of an O-/P- prefix. Species given only
## as a sum composition (SM(34:1;O2), GM3, Hex2/3Cer without "/") carry no
## N-acyl information and are excluded.
SPHINGOLIPIDS <- c("Cer", "HexCer", "Hex2Cer", "Hex3Cer", "SM", "GM3", "SHexCer", "PE-Cer")

n_acyl_carbons <- function(id) {
  cls <- sub("[(].*", "", id)
  inner <- ifelse(grepl("[(]", id), sub("^[^(]*\\((.*)\\)$", "\\1", id), "")
  chains <- lapply(strsplit(inner, "[_/]"), function(x) x[x != "0:0"])
  resolved <- cls %in% SPHINGOLIPIDS & lengths(chains) == 2 & grepl("/", inner, fixed = TRUE)
  acyl <- vapply(seq_along(id), function(i) {
    if (!resolved[i]) return(NA_character_)
    sub("^[OP]-", "", sub("[;(].*$", "", chains[[i]][2]))
  }, character(1))
  ifelse(grepl("^[0-9]+:[0-9]+$", acyl) & !is.na(acyl),
         suppressWarnings(as.integer(sub(":.*", "", acyl))), NA_integer_)
}

## ---- inputs ----------------------------------------------------------------

fcg_env <- new.env()
load(repo("results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData"),
     envir = fcg_env)
fcg_lip <- fcg_env$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]

rna <- read.csv(repo("results/current/04_gonadal_sex_biased_regulatory_circuitry",
                     "supplementary_tables",
                     "TableS21_csb335_ceramide_SM_LPS_treatments_limma_vs_VO.csv"))
ltx_dir <- repo("results/current/04_gonadal_sex_biased_regulatory_circuitry",
                "in_vitro_validation/lipid_treatment/tables")
ltx_lip <- read.csv(file.path(ltx_dir, "TableS31_lipid_treatment_lipid_effects.csv"))
uptake  <- read.csv(file.path(ltx_dir, "applied_species_uptake.csv"))

cf453 <- read.csv(repo("results/current/07_western_diet_and_gene_lipid_circuitry",
                       "cf453_direct_diet/tables/lipid_results.csv"))

## ---- 5G: the sex-biased chain is the bioactive chain -----------------------

sp <- fcg_lip[!is.na(n_acyl_carbons(fcg_lip$ID)), ]
sp$C <- n_acyl_carbons(sp$ID)
sp$class <- sub("\\(.*", "", sp$ID)

chain <- aggregate(t ~ C, sp, function(z) c(median = median(z), n = length(z)))
chain <- do.call(data.frame, chain)
names(chain) <- c("C", "median_t", "n")
chain <- chain[chain$n >= 3, ]          # drop singleton chain lengths (C15, C30)
chain$bias <- ifelse(chain$median_t > 0, "Male", "Female")
write.csv(chain, file.path(out_tab, "fcg_sex_effect_by_nacyl_chain.csv"), row.names = FALSE)

## applied chains and what each did (DE genes at BH < 0.05)
de <- aggregate(cbind(up = rna$adj.P.Val < 0.05 & rna$logFC > 0,
                      down = rna$adj.P.Val < 0.05 & rna$logFC < 0) ~ contrast, rna, sum)
de$total <- de$up + de$down
de$C <- c("C16-Cer" = 16, "C18-Cer" = 18, "C22-Cer" = 22, "C24-Cer" = 24)[de$contrast]
## James, 20 December 2026: "i want C18:0 Cer, SM out of the figure and saved for later."
## Both are the Cyp2c38-associated species -- Cer(18:1;O2/18:0) and SM(18:0;O2/16:0) -- and
## belong to Figure 4's material, so no panel of Figure 3 shows them. They are kept in every
## source table this script writes, flagged `in_figure`, so the arms are saved, not dropped.
## This was done knowing what it costs 3I and 3J: those two arms were the delivery controls
## that carried the "delivery does not explain the response" claim. See the reply of
## 20 December 2026 and the Task 47 block of TASKS.md.
FIG3_ARMS <- c("C16-Cer", "C22-Cer", "C24-Cer")

applied <- de[!is.na(de$C), ]           # the ceramide arms; SM and LPS are not N-acyl arms
applied$in_figure <- applied$contrast %in% FIG3_ARMS
write.csv(applied[, c("contrast", "C", "up", "down", "total", "in_figure")],
          file.path(out_tab, "applied_chain_transcriptional_response.csv"), row.names = FALSE)
applied <- applied[applied$in_figure, ]

## Panel style: first submission (msp_theme, Arial, plain axis titles at James's
## request, sparse tick labels, colour key as coloured words).
x_lim <- c(15, 27)
x_brk <- seq(16, 26, 2)
msp_fs <- 7 / ggplot2::.pt                       # 7 pt in-panel labels
sparse <- function(keep) function(v) ifelse(v %in% keep, sub("-", "\u2212", v), "")

## ---- S11C: the chain axis in vivo, and the same axis in an independent cohort
##
## Grey is the FCG lipidome (gonadal males versus gonadal females); black is CF453,
## an independent wild-type cohort of ordinary males and females, standard diet only.
## The t statistics come from different cohorts and different designs, so their
## magnitudes are not comparable; the shape of the curve is the claim, and the
## Spearman correlation over the chain lengths both cohorts resolve quantifies it.

cf <- cf453[!is.na(n_acyl_carbons(cf453$lipid_label)) & cf453$contrast == "sex_SD", ]
cf$C <- n_acyl_carbons(cf$lipid_label)
cf_chain <- aggregate(t ~ C, cf, function(z) c(median = median(z), n = length(z)))
cf_chain <- do.call(data.frame, cf_chain)
names(cf_chain) <- c("C", "median_t", "n")
cf_chain <- cf_chain[cf_chain$n >= 3 & cf_chain$C >= x_lim[1] & cf_chain$C <= x_lim[2], ]

fcg_chain <- chain[chain$C >= x_lim[1] & chain$C <= x_lim[2], c("C", "median_t", "n")]
both <- merge(fcg_chain, cf_chain, by = "C", suffixes = c("_fcg", "_cf453"))
rep_rho <- suppressWarnings(cor.test(both$median_t_fcg, both$median_t_cf453, method = "spearman"))
write.csv(both, file.path(out_tab, "chain_axis_replication_fcg_vs_cf453.csv"), row.names = FALSE)

curves <- rbind(
  data.frame(cohort = "FCG", fcg_chain),
  data.frame(cohort = "CF453", cf_chain))
curves$cohort <- factor(curves$cohort, levels = c("FCG", "CF453"))
write.csv(curves, file.path(out_tab, "cf453_sex_effect_by_nacyl_chain.csv"), row.names = FALSE)

rho_label <- sprintf("\u03c1 = %.2f", unname(rep_rho$estimate))

p_s11c <- ggplot(curves, aes(C, median_t, colour = cohort)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey50") +
  geom_line(linewidth = 0.4) +
  geom_point(shape = 16, size = 1.5) +
  scale_colour_manual(values = c(FCG = "grey65", CF453 = "black"), guide = "none") +
  ## Past C22 both curves stay above -9, so the bottom-right corner is the only
  ## space wide enough for the two cohort labels; the C22 peak occupies the middle
  ## of the top edge, which leaves the top-left corner for the correlation.
  annotate("text", x = 26.8, y = c(-14.0, -16.2), hjust = 1, size = msp_fs,
           family = manuscript_panel_font, colour = c("grey55", "black"),
           ## No figure says testes/ovaries (James, 20 December 2026).
           label = c("FCG, gonadal male vs female", "wild type, male vs female")) +
  annotate("text", x = 15.2, y = 8.2, hjust = 0, size = msp_fs,
           family = manuscript_panel_font, colour = "grey25", label = rho_label) +
  annotate("text", x = 22, y = max(curves$median_t[curves$C == 22]), label = "C22", colour = HIGHLIGHT,
           vjust = -0.9, size = msp_fs, family = manuscript_panel_font, fontface = "bold") +
  scale_x_continuous(limits = x_lim, breaks = x_brk, labels = sparse(c(16, 22, 26))) +
  scale_y_continuous(limits = c(-18, 9), breaks = c(-15, -10, -5, 0, 5),
                     labels = sparse(c(-15, 0, 5))) +
  labs(x = "N-acyl chain length (carbons)", y = "Sex effect in vivo (median t)") +
  msp_theme()

manuscript_panel_graphics(p_s11c, file.path(panel_supp, "FigureS11C"), 62, 54)

## ---- 3H: each enzyme removes its own end of the chain axis ------------------
##
## The double dissociation of Task 24. Cers6 makes C16 ceramide and is female-biased
## in vivo; Elovl1 supplies very-long-chain acyl-CoA and is male-biased. Each knockdown
## depletes its own product range and leaves the other's alone. The three remaining
## arms of the same experiment are drawn in light grey without labels so that the two
## highlighted curves are not read as the only ones measured; Elovl6, a C16 elongase
## with no sex bias, also lowers the short end, which is the expected control result
## (the axis responds to an enzyme's chain preference, not to its sex bias).
## The arm ordered against Elovl3 depletes Elovl1 to 25% of control and is reported
## as an Elovl1 knockdown; see csb334_elovl_arm_depletion.R.

kd <- read.csv(repo("results/current/04_gonadal_sex_biased_regulatory_circuitry",
                    "in_vitro_validation/enzyme_knockdown/tables",
                    "TableS15_enzyme_knockdown_lipid_effects.csv"))
kd <- kd[!is.na(kd$n_acyl_chain), ]
kd$C <- suppressWarnings(as.integer(sub(":.*", "", kd$n_acyl_chain)))
kd_chain <- aggregate(t ~ C + sirna, kd, function(z) c(median = median(z), n = length(z)))
kd_chain <- do.call(data.frame, kd_chain)
names(kd_chain) <- c("C", "sirna", "median_t", "n")
kd_chain <- kd_chain[kd_chain$n >= 3, ]
kd_chain$arm <- c(Cers6 = "Cers6", Elovl3 = "Elovl1")[kd_chain$sirna]
kd_chain$arm[is.na(kd_chain$arm)] <- "other"
write.csv(kd_chain, file.path(out_tab, "knockdown_sex_effect_by_nacyl_chain.csv"), row.names = FALSE)

kd_other <- kd_chain[kd_chain$arm == "other", ]
kd_named <- kd_chain[kd_chain$arm != "other", ]
kd_x <- range(kd_chain$C)

## Every arm is fitted against the negative-control siRNA (all five contrasts in
## Table S15 are "X vs Neg2"), so the control is the zero line rather than a sixth
## curve. It was named in the key on 20 December 2026 and James asked the same day
## for that line to go; the legend in the manuscript still says what zero is.
p_3h <- ggplot(kd_chain, aes(C, median_t)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey35") +
  geom_line(data = kd_other, aes(group = sirna), linewidth = 0.3, colour = "grey82") +
  geom_line(data = kd_named, aes(colour = arm, linetype = arm), linewidth = 0.45) +
  geom_point(data = kd_named, aes(colour = arm), shape = 16, size = 1.5) +
  ## Red is the female-biased enzyme and blue the male-biased one, which is what red and
  ## blue mean everywhere else in this paper; see the palette note at the top. The line
  ## types are kept from the black version: they cost nothing and they keep the two arms
  ## apart in greyscale print. The other three arms stay light grey.
  scale_colour_manual(values = c(Cers6 = FEMALE, Elovl1 = MALE), guide = "none") +
  scale_linetype_manual(values = c(Cers6 = "solid", Elovl1 = "solid"), guide = "none") +
  ## The key shows the line itself, so that the reader can match either the colour or the
  ## dash to a curve.
  annotate("segment", x = kd_x[1] + 0.2, xend = kd_x[1] + 1.7, y = c(-11.4, -13.6),
           yend = c(-11.4, -13.6), colour = c(FEMALE, MALE), linewidth = 0.45,
           linetype = c("solid", "solid")) +
  annotate("text", x = kd_x[1] + 2.1, y = c(-11.4, -13.6), hjust = 0, size = msp_fs,
           family = manuscript_panel_font, colour = c(FEMALE, MALE),
           fontface = "italic",
           label = c("Cers6 knockdown", "Elovl1 knockdown")) +
  scale_x_continuous(breaks = seq(14, 26, 2), labels = sparse(c(14, 20, 26))) +
  ## The lower limit holds the two-line key and nothing else; it came down from -17 when
  ## the third key line was dropped on 20 December 2026, so the panel keeps no dead space.
  scale_y_continuous(limits = c(-15, 15.5), breaks = seq(-10, 10, 5),
                     labels = sparse(c(-10, 0, 10))) +
  labs(x = "N-acyl chain length (carbons)", y = "Knockdown effect (median t)") +
  msp_theme()

## James, 20 December 2026: "make D 20% narrower" -- 62 mm -> 49.6 mm, height unchanged.
manuscript_panel_graphics(p_3h, file.path(panel_main, "Figure3H"), 49.6, 54)

## ---- 3J: the loading is specific -------------------------------------------
##
## Each applied species against every arm of the ceramide chain series. The diagonal
## is the lipid that was applied; everything off it is what that treatment did to the
## other applied species.

## James, 20 December 2026: "drop the Cyp2c38-associated lipids and LPS from 3F".
## The two Cyp2c38-associated species, SM(18:0;O2/16:0) and Cer(18:1;O2/18:0), are
## Figure 4's material (the lipid-perturbation split of 20 December), and LPS was
## never detected. What is left is the ceramide chain series itself, which is what
## this figure is about. C18:0 ceramide still appears in 3H, where it is the
## delivery control.
ARMS   <- c("C16-Cer", "C22-Cer", "C24-Cer")
LABELS <- c("C16:0 Cer", "C22:0 Cer", "C24:1 Cer")

applied_sp <- uptake[uptake$detected %in% TRUE, c("treatment", "applied_species")]
load_m <- ltx_lip[ltx_lip$lipid %in% applied_sp$applied_species[applied_sp$treatment %in% ARMS] &
                    ltx_lip$treatment %in% ARMS,
                  c("lipid", "treatment", "logFC", "adj.P.Val")]
## James, 20 December 2026: "flip I axes for consistency with J". The treatments are
## now the rows, in the same order and on the same side as the arms of 3K, and the
## measured species run along the x axis; nothing else about the panel changed.
load_m$arm <- factor(load_m$treatment, levels = rev(ARMS), labels = rev(LABELS))
sp_order <- applied_sp$applied_species[match(ARMS, applied_sp$treatment)]
sp_label <- sub("^C", "Cer ", sub(" Cer$", "", LABELS))
load_m$species <- factor(load_m$lipid, levels = sp_order, labels = sp_label)
load_m$own <- as.character(load_m$arm) ==
  as.character(factor(load_m$lipid, levels = sp_order, labels = LABELS))
load_m <- load_m[!is.na(load_m$arm) & !is.na(load_m$species), ]
## The table keeps the row order it had before the axes were flipped, so that the flip
## shows up in the panel and nowhere else.
write.csv(load_m[order(match(load_m$arm, LABELS), match(load_m$species, rev(sp_label))),
                 c("arm", "species", "logFC", "adj.P.Val", "own")],
          file.path(out_tab, "applied_species_loading_matrix.csv"), row.names = FALSE)

p_3j <- ggplot(load_m, aes(species, arm)) +
  geom_point(aes(size = abs(logFC), fill = logFC), shape = 21, stroke = 0.25, colour = "grey30") +
  geom_text(data = load_m[load_m$own, ], aes(label = sprintf("%.1f", logFC)),
            size = msp_fs, family = manuscript_panel_font, colour = "white", fontface = "bold") +
  ## James, 20 December 2026: "move F key to above plot, horizontal". The colour bar
  ## sits on top of the panel with its title to the left of the bar, which keeps the
  ## key one line deep and gives the dot matrix the full panel width.
  ## James, 20 December 2026: "use blue and red only for male and female... for other
  ## things, e.g. log FC, find different colour scheme, preferably greyscale." This bar is
  ## a log2 change, so it is a white-to-black ramp. Sequential rather than diverging is
  ## honest here: the loading matrix runs -0.25 to +4.57, every negative value is within
  ## noise of zero (|log2| <= 0.25, q >= 0.19) and all the signal is the positive diagonal.
  scale_fill_gradient(low = "white", high = "grey10", limits = c(-0.4, 4.8),
                      breaks = c(0, 2, 4), labels = sparse(c(0, 2, 4)), name = "log2 change",
                       ## The bar's long dimension is set inside the guide's own theme. Setting
                       ## it through the plot theme instead gives a bar five times this wide
                       ## (ggplot2 scales legend.key.width by 5 for a horizontal colour bar),
                       ## which runs off the right edge of the panel.
                       guide = guide_colourbar(direction = "horizontal", title.position = "left",
                                               title.vjust = 1, ticks.colour = "grey30",
                                               theme = theme(legend.key.width = unit(16, "mm"),
                                                             legend.key.height = unit(2.2, "mm")))) +
  scale_size_area(max_size = 6.2, guide = "none") +
  ## As in 3K, the treatments are the unlabelled rows and the x axis carries the title.
  labs(x = "Measured species", y = NULL) +
  msp_theme() +
  ## The species labels are set at 45 degrees because the panel is now narrower than it is
  ## tall (James, 20 December 2026: "also for I and J pls, tall and narrow"); horizontal,
  ## three of them do not fit across the matrix.
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6.5),
        axis.text.y = element_text(size = 6.5),
        legend.position = "top", legend.direction = "horizontal",
        legend.justification = "left", legend.title = element_text(size = 6.5),
        legend.text = element_text(size = 6.5),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1.2, "mm"))

manuscript_panel_graphics(p_3j, file.path(panel_main, "Figure3J"), 46, 62)

## ---- 3K: C22 is the only applied chain that changed transcription ----------
##
## The lower half of the old stacked 3A. Its upper half was the FCG chain curve,
## which is now FigureS11C.
##
## Drawn along a continuous chain-length axis until 20 December 2026, when James asked
## for a layout with less empty space: three arms on an axis running 15 to 27 carbons
## left most of the panel blank, and one of the three values is 1,726 against 2 and 0,
## so the y axis was blank too. Three horizontal bars on the arms themselves use the
## space, keep the chain order top to bottom, and put each count where it is read. The
## chain-length axis survives where it is doing work, in 3F and S11C.

applied <- applied[order(applied$C), ]
applied$arm <- factor(c("C16-Cer" = "C16:0 Cer", "C22-Cer" = "C22:0 Cer",
                        "C24-Cer" = "C24:1 Cer")[applied$contrast],
                      levels = rev(c("C16:0 Cer", "C22:0 Cer", "C24:1 Cer")))

p_3k <- ggplot(applied, aes(total, arm)) +
  geom_col(aes(fill = C == 22), width = 0.62, colour = "black", linewidth = 0.2) +
  geom_text(aes(label = format(total, big.mark = ",")), hjust = -0.2, size = msp_fs,
            family = manuscript_panel_font) +
  scale_fill_manual(values = c("TRUE" = "grey25", "FALSE" = "grey80"), guide = "none") +
  ## The axis runs past the largest bar so that its label, the widest of the three, stays
  ## inside the panel; only 0 and 2,000 are ticked.
  scale_x_continuous(limits = c(0, 2500), breaks = c(0, 1000, 2000), labels = sparse(c(0, 2000)),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Genes changed in vitro", y = NULL) +
  msp_theme() +
  theme(axis.text.y = element_text(size = 6.5))

## Tall and narrow, with the applied chains still down the left (James, 20 December 2026).
manuscript_panel_graphics(p_3k, file.path(panel_main, "Figure3K"), 46, 52)

## ---- the delivery control, kept as a table only -----------------------------

lip_n <- aggregate(cbind(changed = ltx_lip$adj.P.Val <= 0.05) ~ treatment, ltx_lip, sum)
resp <- merge(de[, c("contrast", "total")], lip_n, by.x = "contrast", by.y = "treatment")
resp <- merge(resp, uptake[, c("treatment", "fold_change")], by.x = "contrast", by.y = "treatment")
## The C24 arm received Cer(d18:1/24:1), not C24:0: see applied_species_uptake.csv
## and data/metabolomics/lipid_treatment/README.md. Figure S16A and its Table S21
## labels call it "C24:0 Cer"; that is wrong and is recorded in docs/corrections/.
resp$label <- c("C16-Cer" = "C16:0 Cer", "C18-Cer" = "C18:0 Cer", "C22-Cer" = "C22:0 Cer",
                "C24-Cer" = "C24:1 Cer", "SM" = "SM")[resp$contrast]
resp <- resp[!is.na(resp$fold_change), ]
## C18:0 Cer and SM leave the figure with the rest of the Cyp2c38-associated material
## (see FIG3_ARMS above). Both rows stay in the table, flagged, because they are the two
## points that made this panel an argument: C18:0 Cer was delivered 39.8-fold against
## C22:0's 23.8-fold and changed no genes, and SM was delivered 23.6-fold and changed
## none either. Without them the panel holds C16 (5.2-fold, 2 genes), C22 (23.8-fold,
## 1,726) and C24 (6.2-fold, 0), in which response simply tracks delivery.
resp$in_figure <- resp$contrast %in% FIG3_ARMS
write.csv(resp, file.path(out_tab, "delivery_versus_response.csv"), row.names = FALSE)

## The delivery-against-response panel is no longer drawn (James, 20 December 2026:
## "drop current 3H"). Its argument was carried by the two arms that left Figure 3 the
## same day -- C18:0 Cer delivered 39.8-fold for 0 genes, SM 23.6-fold for 0 -- and
## without them the three remaining arms show response tracking delivery, which is the
## opposite of what the panel was for. The delivery numbers are unchanged, stay in
## delivery_versus_response.csv and Table S31, and the Results still make the point from
## the table. Nothing is lost but the panel.

## ---- 3L: what the C22:0 response is ----------------------------------------

if (!requireNamespace("msigdbr", quietly = TRUE) || !requireNamespace("fgsea", quietly = TRUE)) {
  message("msigdbr/fgsea unavailable: skipping Figure 3L")
} else {
  set.seed(1)
  c22 <- subset(rna, contrast == "C22-Cer")
  c22 <- c22[!is.na(c22$gene_name) & c22$gene_name != "" & !duplicated(c22$gene_name), ]
  stat <- setNames(c22$t, c22$gene_name)
  H <- msigdbr::msigdbr(species = "Mus musculus", collection = "H")
  gsea <- fgsea::fgsea(split(H$gene_symbol, H$gs_name), stat, minSize = 10, maxSize = 500, nproc = 1)
  gsea <- as.data.frame(gsea[, c("pathway", "size", "NES", "pval", "padj")])
  write.csv(gsea[order(gsea$padj), ], file.path(out_tab, "c22_hallmark_gsea.csv"), row.names = FALSE)

  sig <- gsea[gsea$padj < 0.05, ]
  sig <- sig[order(-abs(sig$NES)), ][seq_len(min(14, nrow(sig))), ]
  sig$pathway <- gsub("_", " ", sub("HALLMARK_", "", sig$pathway))
  sig$pathway <- paste0(substring(sig$pathway, 1, 1), tolower(substring(sig$pathway, 2)))
  sig$pathway <- sub("Myc", "MYC", sub("E2f", "E2F", sub("G2m", "G2M", sig$pathway)))
  sig$pathway <- sub("Mtorc1", "mTORC1", sub("Uv ", "UV ", sub("Kras", "KRAS", sig$pathway)))
  sig$pathway <- factor(sig$pathway, levels = sig$pathway[order(sig$NES)])
  sig$dir <- ifelse(sig$NES > 0, "Up", "Down")

  ## James, 20 December 2026: "current 3I uses blue and red, if they are not male and
  ## female, then change the way the data are shown." They were up and down, which the
  ## sign of the enrichment score already says: the bars run left and right of zero. One
  ## neutral fill, and the key goes with the colours it explained.
  p_3l <- ggplot(sig, aes(NES, pathway)) +
    geom_col(width = 0.72, fill = "grey75", colour = "black", linewidth = 0.2) +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    scale_x_continuous(labels = function(x) sub("-", "−", x)) +
    labs(x = "Normalised enrichment score", y = NULL) +
    msp_theme() +
    theme(axis.text.y = element_text(size = 6.5))

  manuscript_panel_graphics(p_3l, file.path(panel_main, "Figure3L"), 78, 62)
}

## ---- numbers quoted in the manuscript text ---------------------------------

c22r <- subset(rna, contrast == "C22-Cer")
c22l <- subset(ltx_lip, treatment == "C22-Cer")
cer22 <- cf453[cf453$lipid_label == "Cer(18:1;O2/22:0)", c("contrast", "effect", "t", "q")]
summary_lines <- c(
  sprintf("FCG lipidome: %d N-acyl-resolved sphingolipids; C22 median t = %+.2f (n = %d); every other chain length with n >= 3 is female-biased (median t %+.2f to %+.2f).",
          nrow(sp), chain$median_t[chain$C == 22], chain$n[chain$C == 22],
          max(chain$median_t[chain$C != 22]), min(chain$median_t[chain$C != 22])),
  sprintf("CSB335 transcriptome: C22:0 ceramide changed %d genes (%d up, %d down); C16 %d, C18 %d, C24 %d, SM %d, LPS %d.",
          de$total[de$contrast == "C22-Cer"], de$up[de$contrast == "C22-Cer"], de$down[de$contrast == "C22-Cer"],
          de$total[de$contrast == "C16-Cer"], de$total[de$contrast == "C18-Cer"],
          de$total[de$contrast == "C24-Cer"], de$total[de$contrast == "SM"], de$total[de$contrast == "LPS"]),
  sprintf("CSB335 lipidome: C22:0 ceramide changed %d lipids (%d up, %d down).",
          sum(c22l$adj.P.Val <= 0.05), sum(c22l$adj.P.Val <= 0.05 & c22l$logFC > 0),
          sum(c22l$adj.P.Val <= 0.05 & c22l$logFC < 0)),
  sprintf("Delivery: C18:0 ceramide rose %.1f-fold and C22:0 ceramide %.1f-fold over vehicle.",
          uptake$fold_change[uptake$treatment == "C18-Cer"],
          uptake$fold_change[uptake$treatment == "C22-Cer"]),
  sprintf("CF453 replication, Cer(18:1;O2/22:0): %s.",
          paste(sprintf("%s effect %+.2f, t = %.2f, q = %.2g", cer22$contrast, cer22$effect, cer22$t, cer22$q),
                collapse = "; "))
)
writeLines(summary_lines, file.path(out_tab, "manuscript_numbers.txt"))
cat(summary_lines, sep = "\n")

writeLines(capture.output(sessionInfo()),
           file.path(dirname(out_tab), "sessionInfo.txt"))
