### C22:0 ceramide chain specificity (Figure 3A, 3C-3E) ###
#
# Added 17 December 2026. Why this script exists: the CSB335 lipid-treatment
# experiment (Figure S16A, Tables S21 and S31) shows that of six applied lipids
# only Cer(d18:1/22:0) remodels the hepatocyte transcriptome and lipidome. On its
# own that is an isolated in vitro observation. The analyses here supply the
# missing premise and the controls that make it a claim about sex-biased lipid
# signalling:
#
#   3A   C22 is the ONLY N-acyl chain length that is male-biased in the FCG liver
#        lipidome, and it is the only applied chain that changed transcription.
#   3C   The same male bias at C22 replicates in CF453, an independent cohort, on
#        both diets.
#   3D   Delivery does not explain the specificity: C18:0 ceramide was delivered
#        harder than C22:0 and changed nothing.
#   3E   What the C22:0 response is: MYC/E2F/mTORC1/UPR up against xenobiotic,
#        bile-acid, coagulation and fatty-acid metabolism down, i.e. loss of the
#        mature hepatocyte programme.
#
# 20 December 2026: C, D and E were Figures S16C, S16D and S16E until the figure split
# gave the chain-length result its own main figure. They are drawn in the main-figure
# style (msp_theme, manuscript_panel_graphics) rather than the supplementary one; nothing
# they plot changed. Figure S16 keeps A and B.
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
# Writes panels to results/figure_panels/Figure3/ (A, C-E) and tables to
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
source(repo("scripts/reports/manuscript_panel_io.R"))   # msp_theme, manuscript_panel_graphics

## Palette: the repository convention is ovaries red, testes blue
## (scripts/figures/figure_s3.R, figure_s11.R). Up/down of a treatment effect
## keeps the Figure S16A red/blue.
MALE   <- "#4173d8"
FEMALE <- "#e54141"
UP     <- "#B2182B"
DOWN   <- "#2166AC"
GREY   <- "grey75"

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
applied <- de[!is.na(de$C), ]           # the four ceramide arms; SM and LPS are not N-acyl arms
write.csv(applied[, c("contrast", "C", "up", "down", "total")],
          file.path(out_tab, "applied_chain_transcriptional_response.csv"), row.names = FALSE)

## Figure 3G (was S14F until 18 Dec 2026, when it replaced the Cyp2d9 knockdown
## scatter in Figure 3): first-submission panel style (msp_theme, Arial, plain
## axis titles at James's request, sparse tick labels, colour key as coloured words),
## 59 x 67 mm like Figure 3F.
x_lim <- c(15, 27)
x_brk <- seq(16, 26, 2)
msp_fs <- 7 / ggplot2::.pt                       # 7 pt in-panel labels
sparse <- function(keep) function(v) ifelse(v %in% keep, sub("-", "\u2212", v), "")

p_top <- ggplot(chain, aes(C, median_t)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey50") +
  geom_line(linewidth = 0.35, colour = "grey45") +
  geom_point(aes(colour = bias), shape = 16, size = 1.4) +
  scale_colour_manual(values = c(Male = MALE, Female = FEMALE), guide = "none") +
  annotate("text", x = 22, y = chain$median_t[chain$C == 22], label = "C22", colour = MALE,
           vjust = -0.9, size = msp_fs, family = manuscript_panel_font, fontface = "bold") +
  annotate("text", x = 27, y = c(-14.2, -17.4), hjust = 1, size = msp_fs, family = manuscript_panel_font,
           label = c("male-biased", "female-biased"), colour = c(MALE, FEMALE)) +
  scale_x_continuous(limits = x_lim, breaks = x_brk) +
  scale_y_continuous(limits = c(-18, 8), breaks = c(-15, -10, -5, 0, 5), labels = sparse(c(-15, 0, 5))) +
  labs(x = NULL, y = "Sex effect in vivo\n(median t)") +
  msp_theme() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
        plot.margin = margin(2, 2, 0.5, 2, "mm"))

p_bot <- ggplot(applied, aes(C, total)) +
  geom_segment(aes(xend = C, y = 0, yend = total), linewidth = 0.35, colour = "grey45") +
  geom_point(aes(colour = C == 22), shape = 16, size = 1.4) +
  geom_text(aes(label = format(total, big.mark = ",")), vjust = -0.8, size = msp_fs,
            family = manuscript_panel_font) +
  scale_colour_manual(values = c("TRUE" = MALE, "FALSE" = "grey55"), guide = "none") +
  scale_x_continuous(limits = x_lim, breaks = x_brk, labels = sparse(c(16, 22, 26))) +
  scale_y_continuous(limits = c(0, 2200), breaks = c(0, 1000, 2000), labels = sparse(c(0, 2000)),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "N-acyl chain length (carbons)", y = "Genes changed\nin vitro") +
  msp_theme() +
  theme(plot.margin = margin(0.5, 2, 2, 2, "mm"))

p_3g <- p_top / p_bot + plot_layout(heights = c(1.3, 1))
manuscript_panel_graphics(p_3g, file.path(panel_main, "Figure3A"), 59, 67)

## ---- 3C: the male bias at C22 replicates in CF453 --------------------------

cf <- cf453[!is.na(n_acyl_carbons(cf453$lipid_label)) & cf453$contrast %in% c("sex_SD", "sex_WD"), ]
cf$C <- n_acyl_carbons(cf$lipid_label)
cf_chain <- aggregate(t ~ C + contrast, cf, function(z) c(median = median(z), n = length(z)))
cf_chain <- do.call(data.frame, cf_chain)
names(cf_chain) <- c("C", "contrast", "median_t", "n")
cf_chain <- cf_chain[cf_chain$n >= 3, ]
cf_chain$diet <- c(sex_SD = "Standard diet", sex_WD = "Western diet")[cf_chain$contrast]
write.csv(cf_chain, file.path(out_tab, "cf453_sex_effect_by_nacyl_chain.csv"), row.names = FALSE)

p_s14c <- ggplot(cf_chain, aes(C, median_t, shape = diet, fill = diet)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_line(aes(linetype = diet), linewidth = 0.4, colour = "grey35") +
  geom_point(size = 1.5, stroke = 0.35, colour = "black") +
  scale_fill_manual(values = c("Standard diet" = "white", "Western diet" = "black"), name = NULL) +
  scale_shape_manual(values = c("Standard diet" = 21, "Western diet" = 21), name = NULL) +
  scale_linetype_manual(values = c("Standard diet" = "solid", "Western diet" = "22"), name = NULL) +
  scale_x_continuous(breaks = x_brk) +
  scale_y_continuous(labels = function(y) sub("-", "−", y)) +
  labs(x = "N-acyl chain length (carbons)", y = "Sex effect (median t)") +
  msp_theme() +
  ## top-left is the only empty corner: the two diet curves run from -8 at C18 up to +6 at C22
  theme(legend.position = "inside", legend.position.inside = c(0.30, 0.90),
        legend.key.size = unit(3, "mm"), legend.text = element_text(size = 6.5),
        legend.background = element_blank())

manuscript_panel_graphics(p_s14c, file.path(panel_main, "Figure3C"), 64, 54)

## ---- 3D: delivery does not explain the response ----------------------------

lip_n <- aggregate(cbind(changed = ltx_lip$adj.P.Val <= 0.05) ~ treatment, ltx_lip, sum)
resp <- merge(de[, c("contrast", "total")], lip_n, by.x = "contrast", by.y = "treatment")
resp <- merge(resp, uptake[, c("treatment", "fold_change")], by.x = "contrast", by.y = "treatment")
## The C24 arm received Cer(d18:1/24:1), not C24:0: see applied_species_uptake.csv
## and data/metabolomics/lipid_treatment/README.md. Figure S16A and its Table S21
## labels call it "C24:0 Cer"; that is wrong and is recorded in docs/corrections/.
resp$label <- c("C16-Cer" = "C16:0 Cer", "C18-Cer" = "C18:0 Cer", "C22-Cer" = "C22:0 Cer",
                "C24-Cer" = "C24:1 Cer", "SM" = "SM")[resp$contrast]
resp <- resp[!is.na(resp$fold_change), ]
write.csv(resp, file.path(out_tab, "delivery_versus_response.csv"), row.names = FALSE)

p_s14d <- ggplot(resp, aes(fold_change, total + 1)) +
  geom_point(aes(fill = contrast == "C22-Cer"), shape = 21, size = 2, stroke = 0.3, colour = "black") +
  ggrepel::geom_text_repel(aes(label = label), size = msp_fs, family = manuscript_panel_font,
                           segment.size = 0.2, min.segment.length = 0, seed = 1) +
  scale_fill_manual(values = c("TRUE" = MALE, "FALSE" = GREY), guide = "none") +
  scale_x_continuous(limits = c(0, 45)) +
  scale_y_log10(breaks = c(1, 11, 101, 1001), labels = c("0", "10", "100", "1,000")) +
  labs(x = "Delivery (fold change vs vehicle)", y = "Genes changed (FDR < 0.05)") +
  msp_theme()

manuscript_panel_graphics(p_s14d, file.path(panel_main, "Figure3D"), 60, 54)

## ---- 3E: what the C22:0 response is ----------------------------------------

if (!requireNamespace("msigdbr", quietly = TRUE) || !requireNamespace("fgsea", quietly = TRUE)) {
  message("msigdbr/fgsea unavailable: skipping Figure 3E")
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

  p_s14e <- ggplot(sig, aes(NES, pathway, fill = dir)) +
    geom_col(width = 0.72, colour = "black", linewidth = 0.2) +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    scale_fill_manual(values = c(Up = UP, Down = DOWN), name = NULL) +
    scale_x_continuous(labels = function(x) sub("-", "−", x)) +
    labs(x = "Normalised enrichment score", y = NULL) +
    msp_theme() +
    theme(axis.text.y = element_text(size = 6.5),
          legend.position = "bottom", legend.margin = margin(t = -4),
          legend.key.size = unit(3, "mm"), legend.text = element_text(size = 6.5))

  manuscript_panel_graphics(p_s14e, file.path(panel_main, "Figure3E"), 78, 62)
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
