### C22:0 ceramide chain specificity (Figures 4H, S10G, S10H and S12C) ###
#
# Added 17 December 2026. Why this script exists: the CSB335 lipid-treatment
# experiment (Figure S14A, Tables S21 and S31) shows that of six applied lipids
# only Cer(d18:1/22:0) remodels the hepatocyte transcriptome and lipidome. On its
# own that is an isolated in vitro observation. The analyses here supply the
# missing premise and the controls that make it a claim about sex-biased lipid
# signalling:
#
#   S12C C22 is the only N-acyl chain length that is male-biased in the FCG liver
#        lipidome, and the same male bias appears in an independent wild-type
#        cohort on standard diet.
#   3F   Each enzyme removes its own end of the chain axis: Cers6 knockdown
#        depletes C16 sphingolipids, Elovl1 knockdown depletes C24+, and neither
#        touches the other's range. The page is drawn by
#        scripts/reports/sphingolipid_chain_length_panels.R from the tables below.
#   S10G What the C22:0 response is: MYC/E2F/mTORC1/UPR up against xenobiotic,
#        bile-acid, coagulation and fatty-acid metabolism down, i.e. loss of the
#        mature hepatocyte programme.
#   S10H What it did to the lipidome: 238 of 700 species changed, 224 of them
#        downwards, and 225 of the 238 outside the ceramide class that was applied.
#
# Delivery specificity -- each applied ceramide rises in its own arm and nowhere else --
# was the loading matrix drawn as Figure S10G until 25 December 2026. James dropped that
# panel ("drop") once Figure 4F took on the delivery of all four applied ceramides in a
# main figure. The matrix is still computed and written to
# chain_specificity/tables/applied_species_loading_matrix.csv, and asserted on every run,
# because the claim it carries now lives in Figure 4F's legend. Panels after it moved up
# one letter, and up one again when the chain-length panels left Figure S10 for the new
# Figure 3: the hallmark GSEA now holds S10G and the lipidome panel S10H.
#
# 24 December 2026: the chain-length result returns to the main figures (James: "pls move
# G to F, and add the Cer22 data as new G"), as Figure 4G that afternoon and as Figure 4H
# from the evening, when he split the knockdown and the loading into Figures 4E and 4F
# ("please split E into E+F and renumber everything accordingly"), and he named the design
# he wanted: "there should be an older version of Fig3 from a few days ago with the
# panels I am talking about - you can use that". That is commit d4553ec, 18 December,
# "Reorganise Figure 3 around the C22 ceramide result", whose Figure 4G is the stacked
# panel restored below: the FCG sex effect by N-acyl chain length over the chain axis,
# and under it, on the same axis, the number of genes each applied chain changed. The
# geometry is recovered from that commit; every value is recomputed from the current
# saved tables, so the panel carries the post-deduplication numbers and not 18 December's.
# The panel that held the lower block alone from 20 December, Figure S10H under that day's
# lettering, is gone: it is that block.
#
# 20 December 2026, and the day is the whole story. These four panels were Figures
# S17C-E on the morning of the 20th. During the day the chain-length result was given a
# main figure of its own, the figure was rebuilt four times, and in the evening James
# reversed the whole thing: "i have decided to not have this new Figure 3 on lipids after
# all. All the new content can go to the Supp." The main figures went back to six and this
# material went to a new supplementary figure, S10, which collects the Pnpla3 arm and the
# chain-length arm in one place. It is numbered S10 because, with the text folded back into
# the start of the gene-lipid section, that is where it is first cited.
#
# What survives from the day, because it is about the panels and not their number:
#   - They are drawn in the main-figure style (msp_theme, manuscript_panel_graphics)
#     rather than the supplementary one. Nothing they plot changed, so they were left
#     that way rather than redrawn twice in a day.
#   - The chain-axis panel shows only the bottom half of the old stacked S17C: its top
#     half was the FCG chain curve, which is now the grey reference curve of S10's
#     replication panel, and plotting it twice would be duplication.
#   - The replication panel is drawn on the independent cohort's standard-diet arm alone,
#     because the Western diet is not introduced until Figure 6 (James: "3C comes way too
#     early because we dont introduce Western Diet until Fig 6"). It sits in Figure S12C,
#     beside the acyl-chain decomposition panels.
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
# Writes panels to results/figure_panels/FigureS10/ (G, I, J, K) and
# results/figure_panels/FigureS12/ (C), and tables to
# results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/chain_specificity/tables/.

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
out_tab <- repo("results/current/03_gonadal_sex_biased_regulatory_circuitry",
                "in_vitro_validation/chain_specificity/tables")
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
panel_main <- repo("results/figure_panels/FigureS10")
panel_supp <- repo("results/figure_panels/FigureS12")
panel_fig4 <- repo("results/figure_panels/Figure4")
for (d in c(panel_main, panel_supp, panel_fig4)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
source(repo("scripts/reports/manuscript_panel_io.R"))   # msp_theme, manuscript_panel_graphics
source(repo("scripts/core/lipid_classes.R"))            # harmonised_lipid_class, lipid_class_min_species

## Palette: red and blue are reserved for female and male (James, 20 December 2026).
## One panel here earns them. In S10G the two named arms are the two enzymes that set the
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
## S10H draws 238 dots under 1 mm across; grey75 disappears at that size, so its unhighlighted
## classes take a darker grey that still reads as the quiet half of a black-and-grey key.
GREY_DOT  <- "grey58"

## N-acyl chain length, by the same rule as the published chain panels
## (scripts/reports/saved_panels_lipids.R::msp_lipid_chains, Figure S15): a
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

rna <- read.csv(repo("results/current/03_gonadal_sex_biased_regulatory_circuitry",
                     "supplementary_tables",
                     "TableS21_csb335_ceramide_SM_LPS_treatments_limma_vs_VO.csv"))
ltx_dir <- repo("results/current/03_gonadal_sex_biased_regulatory_circuitry",
                "in_vitro_validation/lipid_treatment/tables")
ltx_lip <- read.csv(file.path(ltx_dir, "TableS31_lipid_treatment_lipid_effects.csv"))
uptake  <- read.csv(file.path(ltx_dir, "applied_species_uptake.csv"))

cf453 <- read.csv(repo("results/current/06_western_diet_and_gene_lipid_circuitry",
                       "cf453_direct_diet/tables/lipid_results.csv"))

## ---- S12C: the sex-biased chain is the bioactive chain --------------------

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
## belong to the Cyp material of Figure 3, so no panel here shows them. They are kept in every
## source table this script writes, flagged `in_figure`, so the arms are saved, not dropped.
## This was done knowing what it cost: those two arms were the delivery controls that
## carried the "delivery does not explain the response" claim. See the reply of 20 December
## 2026 and the Task 47 block of TASKS.md. The C18:0 arm is back in Figure 4H from
## 24 December, with the 18 December design.
## 24 December 2026: the chain-length panel is a main figure again (Figure 4H), drawn to
## the 18 December design, and that design plots the whole ceramide chain series. All four
## ceramide arms are back in the figure, which is what makes the delivery control visible
## inside the panel rather than only in the table: the C18:0 arm reached 39.8-fold over
## vehicle, more than C22:0's 23.8-fold, and changed no genes. The three-arm restriction
## held on after that only in the loading matrix of Figure S10G, and it went with that
## panel on 25 December 2026; no panel or table written here now leaves an arm out.
FIG3_ARMS <- c("C16-Cer", "C18-Cer", "C22-Cer", "C24-Cer")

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

## ---- S12C: the chain axis in vivo, and the same axis in an independent cohort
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

manuscript_panel_graphics(p_s11c, file.path(panel_supp, "FigureS12C"), 62, 54)

## ---- S10G: each enzyme removes its own end of the chain axis ---------------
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

kd <- read.csv(repo("results/current/03_gonadal_sex_biased_regulatory_circuitry",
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

## The chain curve is now drawn into main Figure 3E by scripts/reports/enzyme_knockdown_arm_grid.R,
## from the same saved tables; it is kept here as the source of those tables and of the guards above.

## ---- The loading matrix: the evidence, no longer a panel --------------------
##
## Each applied species against every treatment arm. The diagonal is the lipid that was
## applied; everything off it is what that treatment did to the other applied species.
##
## This was Figure S10G until 25 December 2026, when James dropped the panel ("drop"),
## because Figure 4F now draws the delivery of all four applied ceramides in a main
## figure and supersedes it. The drawing is gone; the evidence is not. The specificity
## claim the panel carried moves into Figure 4F's legend, and this table is what backs
## it, so it is written over every applied species and every arm rather than over the
## three arms the panel was restricted to. That restriction was James's, 20 December
## 2026 ("drop the Cyp2c38-associated lipids and LPS from 3F"), and it was about what
## the panel showed; with no panel there is nothing for it to restrict, and the claim
## the legend now makes is about all four ceramide arms.
##
## The widened table is what makes the legend sentence checkable, and the assertions
## below are that sentence: the four applied ceramides each rise only in their own arm,
## every off-diagonal ceramide comparison being within noise of zero, while the applied
## sphingomyelin rises in its own arm and also FALLS in the C22:0 ceramide arm. That
## fall is the one off-diagonal effect in the matrix that clears significance, which is
## why the legend names the ceramides rather than the applied lipids as a whole.
applied_sp <- uptake[uptake$detected %in% TRUE, c("treatment", "applied_species")]
load_m <- ltx_lip[ltx_lip$lipid %in% applied_sp$applied_species &
                    ltx_lip$treatment %in% applied_sp$treatment,
                  c("treatment", "lipid", "logFC", "adj.P.Val")]
load_m$own <- load_m$lipid ==
  applied_sp$applied_species[match(load_m$treatment, applied_sp$treatment)]
## Rows run arm by arm in the order the uptake table gives the arms, and within an arm
## the measured species run in that same order, so the diagonal reads down the file.
load_m <- load_m[order(match(load_m$treatment, applied_sp$treatment),
                       match(load_m$lipid, applied_sp$applied_species)), ]
write.csv(load_m, file.path(out_tab, "applied_species_loading_matrix.csv"),
          row.names = FALSE)

CER_ARMS <- c("C16-Cer", "C18-Cer", "C22-Cer", "C24-Cer")
cer_own <- load_m[load_m$own & load_m$treatment %in% CER_ARMS, ]
cer_off <- load_m[!load_m$own & load_m$treatment %in% CER_ARMS &
                    load_m$lipid %in% cer_own$lipid, ]
sm_in_c22 <- load_m[load_m$treatment == "C22-Cer" &
                      load_m$lipid == applied_sp$applied_species[
                        applied_sp$treatment == "SM"], ]
stopifnot(
  "An applied ceramide no longer rises in its own arm" =
    nrow(cer_own) == 4L && all(cer_own$logFC > 2) && all(cer_own$adj.P.Val < 1e-3),
  "An applied ceramide now changes in an arm that is not its own" =
    nrow(cer_off) == 12L && all(abs(cer_off$logFC) < 0.3) & all(cer_off$adj.P.Val > 0.05),
  "The applied sphingomyelin no longer falls in the C22:0 ceramide arm" =
    nrow(sm_in_c22) == 1L && sm_in_c22$logFC < 0 && sm_in_c22$adj.P.Val < 0.05)

## ---- Figure 4H: the sex-biased chain is the bioactive chain ----------------
##
## Recovered from commit d4553ec (18 December 2026, "Reorganise Figure 3 around the C22
## ceramide result"), whose Figure 4G this is: the FCG sex effect by N-acyl chain length
## over a 15-27 carbon axis, and under it, on the same axis, the number of genes each
## applied chain changed in primary hepatocytes. James asked for that panel back by name
## on 24 December 2026 ("there should be an older version of Fig3 from a few days ago with
## the panels I am talking about - you can use that"), so the geometry below is his, not a
## redesign: the stacked blocks, the shared chain axis, the coloured words instead of a
## legend box, the C22 flag, the counts printed above their points.
##
## What is recovered and what is not. The design is recovered; every number is recomputed
## from the current saved tables. On 18 December this panel read the pre-deduplication
## lipid table; it now reads the table repaired on 24 December, which restored 61 BMP
## species. The gene counts it prints are unaffected by that repair (1,726 against 2, 0
## and 0), and so are the chain curve and C22's median t.
##
## The panel is 18 December's and nothing is added to it. A single computed line naming the
## range of delivery was added on 24 December and cut on 25 December at James's request
## ("3g drop the delivery 5-40x in every arm"); it was called the obvious thing to cut if he
## wanted the panel leaner, and he did. The control it carried now belongs to the text: the
## C18:0 arm reached 39.8-fold over vehicle against C22:0's 23.8-fold and changed no genes,
## so the arms that changed nothing were nevertheless loaded. Between 18 and 20 December that
## control had a panel of its own (S14D, then dropped). The values stay in
## delivery_versus_response.csv, in Table S31 and in the run summary below.

applied <- applied[order(applied$C), ]
stopifnot("Figure 4H expects the four ceramide arms" = nrow(applied) == 4L,
          "A Figure 4H gene count is off the axis" = max(applied$total) < 2200,
          "A Figure 4H chain curve point is off the axis" =
            all(chain$median_t[chain$C >= x_lim[1] & chain$C <= x_lim[2]] > -18 &
                chain$median_t[chain$C >= x_lim[1] & chain$C <= x_lim[2]] < 8),
          ## Each gene count is centred on its own chain length. Two carbons of the lower
          ## block's axis print 20.3 pt wide and the widest count, "1,726", 17.5 pt, so arms
          ## one carbon apart would overprint each other's labels.
          "Two Figure 4H arms are too close for their gene counts" =
            min(diff(applied$C)) >= 2)

p_top <- ggplot(chain, aes(C, median_t)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey50") +
  geom_line(linewidth = 0.35, colour = "grey45") +
  geom_point(aes(colour = bias), shape = 16, size = 1.4) +
  scale_colour_manual(values = c(Male = MALE, Female = FEMALE), guide = "none") +
  annotate("text", x = 22, y = chain$median_t[chain$C == 22], label = "C22", colour = MALE,
           vjust = -0.9, size = msp_fs, family = manuscript_panel_font, fontface = "bold") +
  annotate("text", x = 27, y = c(-14.2, -17.4), hjust = 1, size = msp_fs,
           family = manuscript_panel_font,
           label = c("male-biased", "female-biased"), colour = c(MALE, FEMALE)) +
  scale_x_continuous(limits = x_lim, breaks = x_brk) +
  scale_y_continuous(limits = c(-18, 8), breaks = c(-15, -10, -5, 0, 5),
                     labels = sparse(c(-15, 0, 5))) +
  ## First-submission axis titles set the defining word in bold; Figure 3E, which draws this
  ## same reference curve behind each arm's own chain response, words its titles the same way.
  labs(x = NULL, y = "**Sex** effect in vivo<br>(median t)") +
  msp_theme() + msp_markdown_titles("y") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line.x = element_blank(), plot.margin = margin(2, 2, 0.5, 2, "mm"))

## The delivery control, kept as a computation and dropped from the drawing. James, 25 December
## 2026: "3g drop the delivery 5-40x in every arm" -- less in-panel text, and this line was the most
## expendable thing on the panel. What it carried is not expendable and moves into the text: the
## C18:0 ceramide arm was delivered 39.8-fold over vehicle, MORE than C22:0's 23.8-fold, and changed
## no genes, which is what rules out the reading that C22 "worked" because more of it got into the
## cells. The range is still computed here and still asserted, and every arm's fold change is still
## written to delivery_versus_response.csv and Table S31, so a future data change fails loudly and
## the numbers stay reproducible; only the drawn text is gone.
delivery_range <- range(uptake$fold_change[uptake$treatment %in% FIG3_ARMS])
stopifnot("The delivery control would misreport an arm" = all(is.finite(delivery_range)),
          "An arm of Figure 4H has no delivery measurement" =
            sum(uptake$treatment %in% FIG3_ARMS) == length(FIG3_ARMS))

## format() pads a numeric vector to a common width, so the three small counts carried four
## leading spaces each and geom_text centred the padded string: "2", "0" and "0" printed
## 3.89 pt (two Arial spaces at 7 pt) to the right of their own points, while the widest
## label, "1,726", sat correctly. trim = TRUE drops the padding and centres every count on
## its chain length. The zero line of the lower block is the x axis itself, which the panel
## clips to, so the three zero-count points were drawn as half discs; clip = "off" lets them
## print whole, centred on the rule, without moving anything.
p_bot <- ggplot(applied, aes(C, total)) +
  geom_segment(aes(xend = C, y = 0, yend = total), linewidth = 0.35, colour = "grey45") +
  geom_point(aes(colour = C == 22), shape = 16, size = 1.4) +
  geom_text(aes(label = format(total, big.mark = ",", trim = TRUE)), vjust = -0.8,
            size = msp_fs, family = manuscript_panel_font) +
  scale_colour_manual(values = c("TRUE" = MALE, "FALSE" = "grey55"), guide = "none") +
  scale_x_continuous(limits = x_lim, breaks = x_brk, labels = sparse(c(16, 22, 26))) +
  scale_y_continuous(limits = c(0, 2200), breaks = c(0, 1000, 2000), labels = sparse(c(0, 2000)),
                     expand = expansion(mult = c(0, 0))) +
  coord_cartesian(clip = "off") +
  labs(x = "N-acyl chain length (carbons)", y = "**Genes** changed<br>in vitro") +
  msp_theme() + msp_markdown_titles("y") +
  theme(plot.margin = margin(0.5, 2, 2, 2, "mm"))

p_3h <- p_top / p_bot + plot_layout(heights = c(1.3, 1))

## 18 December drew this 59 x 67 mm and FCGL_Fig3.ai placed it at 116.2%, so its clamped
## 7 and 8 pt type reached the page at 8.1 and 9.3 pt, over the MSP_TEXT_PT ceiling and
## larger than 3E beside it. Figures 4F, 4J and 4K were redrawn 1.162 x larger on
## 24 December for exactly this reason (saved_panels_networks.R), and this panel takes the
## same frame, so a 100% link prints what the clamp promises and the printed area is
## unchanged.
manuscript_panel_graphics(p_3h, file.path(panel_fig4, "Figure4H"), 59 * 1.162, 67 * 1.162)

## ---- the delivery control, kept as a table only -----------------------------

lip_n <- aggregate(cbind(changed = ltx_lip$adj.P.Val <= 0.05) ~ treatment, ltx_lip, sum)
resp <- merge(de[, c("contrast", "total")], lip_n, by.x = "contrast", by.y = "treatment")
resp <- merge(resp, uptake[, c("treatment", "fold_change")], by.x = "contrast", by.y = "treatment")
## The C24 arm received Cer(d18:1/24:1), not C24:0: see applied_species_uptake.csv
## and data/metabolomics/lipid_treatment_csb335_exp3_20261113/README.md. Figure S14A and its Table S21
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
## "drop current 3H"). Its argument was carried by the two arms that left the figure the
## same day -- C18:0 Cer delivered 39.8-fold for 0 genes, SM 23.6-fold for 0 -- and
## without them the three remaining arms show response tracking delivery, which is the
## opposite of what the panel was for. The delivery numbers are unchanged, stay in
## delivery_versus_response.csv and Table S31, and the Results still make the point from
## the table. Nothing is lost but the panel.

## ---- S10G: what the C22:0 response is --------------------------------------

if (!requireNamespace("msigdbr", quietly = TRUE) || !requireNamespace("fgsea", quietly = TRUE)) {
  message("msigdbr/fgsea unavailable: skipping Figure S10G")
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

  manuscript_panel_graphics(p_3l, file.path(panel_main, "FigureS10G"), 78, 62)
}

## ---- S10H: what the C22:0 arm did to the lipidome --------------------------
##
## Added 25 December 2026. The Results have carried this result as three numbers and no
## picture: "238 species, of which 224 decreased, most outside the ceramide class". The
## sentence used to cite Figure S10G, which is the hallmark GSEA of the transcriptional
## response and draws no lipids at all. This is the panel it wants, and it sits beside
## S10G because the two are the same arm seen on the two sides: RNA in G, lipids in H.
##
## The form follows the claim. All three parts of it are counts, so the panel counts: one
## dot per changed species, stacked outward from zero, decreased to the left and increased
## to the right, with the lipid classes as rows. The bar a reader would otherwise be given
## is drawn as the species that compose it, so there is no mean and no spreadless summary
## anywhere, and the length of a row can be read off as the number of species it stands for.
##
## A volcano was the alternative and is not used. Every changed species but the three applied
## C22:0 ceramides lies within |log2| <= 1.04, while the applied species itself is at +4.57,
## so an effect-size axis would spend four fifths of its width on one point and compress the
## result into the rest; and the part a reviewer will press -- that the response is not
## confined to the class that was applied -- is read off a class breakdown directly and off a
## volcano only by counting coloured dots. Table S31 keeps every logFC, t and q.
##
## Greyscale. Red and blue are female and male throughout this paper and this panel is not a
## sex contrast, so the dots are grey, the applied class is black, and the single word naming
## it is set in that same black -- a coloured word rather than a key box, as elsewhere here.
##
## Rows: every class with at least one changed species, and every other class with at least
## lipid_class_min_species species measured. That last rule adds exactly one row, FA, which
## has 45 species and changed none; it is the panel's own control that the response is broad
## without being universal. The five classes it leaves out (CoQ, LPI, LPS, MLCL, ST) hold
## seven species between them and changed none of them, so no changed species is dropped and
## the dots still sum to the 238 of lipids_changed_per_treatment.csv.

changed_ref <- read.csv(file.path(ltx_dir, "lipids_changed_per_treatment.csv"))
changed_ref <- changed_ref[changed_ref$treatment == "C22-Cer", ]

c22_lip <- ltx_lip[ltx_lip$treatment == "C22-Cer", ]
## The paper's own class vocabulary (scripts/core/lipid_classes.R), the one the Figure 4C
## network uses, so a class is named here as it is named everywhere else. It differs from
## Table S31's own lipid_class column only in folding CoQ8 and CoQ9 into CoQ, neither of
## which is a ceramide; the applied-class split is asserted against that column below.
c22_lip$class <- harmonised_lipid_class(c22_lip$lipid)
c22_lip$changed <- c22_lip$adj.P.Val <= 0.05       # the threshold of ltx_summary()

by_class <- do.call(rbind, lapply(split(c22_lip, c22_lip$class), function(z) data.frame(
  class = z$class[1L], n_tested = nrow(z), n_changed = sum(z$changed),
  n_down = sum(z$changed & z$logFC < 0), n_up = sum(z$changed & z$logFC > 0),
  applied_class = z$class[1L] == changed_ref$applied_class)))
by_class <- by_class[order(-by_class$n_changed, -by_class$n_tested, by_class$class), ]
write.csv(by_class, file.path(out_tab, "c22_lipidome_response_by_class.csv"), row.names = FALSE)

drawn <- by_class[by_class$n_changed > 0 | by_class$n_tested >= lipid_class_min_species, ]

stopifnot(
  "Figure S10H draws a different number of changed lipids than lipids_changed_per_treatment.csv" =
    sum(drawn$n_changed) == changed_ref$n_sig,
  "Figure S10H draws a different number of decreased lipids than lipids_changed_per_treatment.csv" =
    sum(drawn$n_down) == changed_ref$n_sig_down,
  "Figure S10H draws a different number of increased lipids than lipids_changed_per_treatment.csv" =
    sum(drawn$n_up) == changed_ref$n_sig_up,
  "Figure S10H puts a different number of changed lipids inside the applied class than lipids_changed_per_treatment.csv" =
    sum(drawn$n_changed[drawn$applied_class]) == changed_ref$n_sig_applied_class,
  "Figure S10H puts a different number of changed lipids outside the applied class than lipids_changed_per_treatment.csv" =
    sum(drawn$n_changed[!drawn$applied_class]) == changed_ref$n_sig_other_classes,
  "The harmonised lipid classes disagree with Table S31 about which species are the applied class" =
    identical(c22_lip$applied_class, c22_lip$class == changed_ref$applied_class),
  "Figure S10H leaves a changed lipid off the panel" = sum(by_class$n_changed) == sum(drawn$n_changed))

## One dot per changed species, at unit spacing outward from zero.
dots <- do.call(rbind, lapply(seq_len(nrow(drawn)), function(i) {
  row <- drawn[i, ]
  rbind(if (row$n_down) data.frame(class = row$class, x = -seq_len(row$n_down), applied = row$applied_class),
        if (row$n_up)   data.frame(class = row$class, x =  seq_len(row$n_up),   applied = row$applied_class))
}))
dots$class <- factor(dots$class, levels = rev(drawn$class))

## The axis is fixed rather than fitted, so that the panel keeps its page size and its link in
## Illustrator updates in place; these assertions are what makes a future data change fail here
## instead of drawing dots outside the axis or under the word that names the applied class.
K_X <- c(-48, 12)
stopifnot(
  "A dot column of Figure S10H is longer than its axis" = max(drawn$n_down) <= 46,
  "An increased dot column of Figure S10H reaches the word naming the applied class" = max(drawn$n_up) <= 4)

p_s10j <- ggplot(dots, aes(x, class)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey35") +
  geom_point(aes(colour = applied), shape = 16, size = 0.95) +
  scale_colour_manual(values = c(`FALSE` = GREY_DOT, `TRUE` = HIGHLIGHT), guide = "none") +
  ## Which side is which, said once, above the zero line.
  annotate("text", x = c(-1.5, 1.5), y = nrow(drawn) + 1.05, hjust = c(1, 0), size = msp_fs,
           family = manuscript_panel_font, colour = "grey25",
           label = c("decreased", "increased")) +
  ## The key: the word is the colour it explains, beside the row it belongs to.
  annotate("text", x = drawn$n_up[drawn$applied_class] + 1.8, y = match(changed_ref$applied_class, levels(dots$class)),
           hjust = 0, size = msp_fs, family = manuscript_panel_font, colour = HIGHLIGHT, label = "applied") +
  ## A count axis is read by length, so the decades are all labelled; the sign is carried by
  ## the two words above and not repeated on every break.
  scale_x_continuous(limits = K_X, breaks = seq(-40, 10, 10), labels = function(v) abs(v)) +
  scale_y_discrete(drop = FALSE, expand = expansion(add = c(0.6, 1.9))) +
  labs(x = "Lipid species changed", y = NULL) +
  msp_theme()

manuscript_panel_graphics(p_s10j, file.path(panel_main, "FigureS10H"), 90, 70)

## ---- numbers quoted in the manuscript text ---------------------------------

c22r <- subset(rna, contrast == "C22-Cer")
c22l <- subset(ltx_lip, treatment == "C22-Cer")
cer22 <- cf453[cf453$lipid_label == "Cer(18:1;O2/22:0)", c("contrast", "effect", "t", "q")]
summary_lines <- c(
  sprintf("FCG lipidome: %d N-acyl-resolved sphingolipids; C22 median t = %+.2f (n = %d). Other chain lengths with n >= 3: %s.",
          nrow(sp), chain$median_t[chain$C == 22], chain$n[chain$C == 22],
          paste(sprintf("C%d %+.2f (n = %d)", as.integer(chain$C), chain$median_t, as.integer(chain$n))[chain$C != 22],
                collapse = ", ")),
  sprintf("CSB335 transcriptome: C22:0 ceramide changed %d genes (%d up, %d down); C16 %d, C18 %d, C24 %d, SM %d, LPS %d.",
          de$total[de$contrast == "C22-Cer"], de$up[de$contrast == "C22-Cer"], de$down[de$contrast == "C22-Cer"],
          de$total[de$contrast == "C16-Cer"], de$total[de$contrast == "C18-Cer"],
          de$total[de$contrast == "C24-Cer"], de$total[de$contrast == "SM"], de$total[de$contrast == "LPS"]),
  sprintf("CSB335 lipidome: C22:0 ceramide changed %d lipids (%d up, %d down).",
          sum(c22l$adj.P.Val <= 0.05), sum(c22l$adj.P.Val <= 0.05 & c22l$logFC > 0),
          sum(c22l$adj.P.Val <= 0.05 & c22l$logFC < 0)),
  ## The three numbers Figure S10H draws, in the order the Results give them.
  sprintf("CSB335 lipidome by class (Figure S10H): %d of %d species changed in %d of %d classes; %d inside the applied %s class and %d outside it. Classes drawn: %s.",
          sum(by_class$n_changed), sum(by_class$n_tested), sum(by_class$n_changed > 0), nrow(by_class),
          sum(by_class$n_changed[by_class$applied_class]), changed_ref$applied_class,
          sum(by_class$n_changed[!by_class$applied_class]),
          paste(sprintf("%s %d/%d", drawn$class, drawn$n_changed, drawn$n_tested), collapse = ", ")),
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
