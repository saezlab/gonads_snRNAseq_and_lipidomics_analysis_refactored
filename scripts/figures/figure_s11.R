### Figure S11 panels ###
#
# Lipid sex bias by acyl chain and sphingolipid N-acyl length.
#
# Sections in this file:
#   S11A
#   S11B
#
# Drawn as dashed placeholders by the assembler (no data yet or not rendered in R): S11C, S11D.
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS11*.pdf, assembled into
# supp_figures/FigureS11.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S11 - Lipid sex bias by acyl chain (S11A) ###
#
# Decomposition of lipid gonadal sex bias (lipidomics limma, "Testes vs
# Ovaries" t, positive = male-biased; results/current/01_.../lipidomic/
# ttop_full_list.RData, 1,254 species) by the acyl chains each species carries.
# CHAIN PARSING: chains are read from molecular-species names only, i.e. names
# that resolve >= 2 chains, separated by "_" (glycero(phospho)lipids, BMP, TG,
# 4-chain CL) or "/" (sphingolipids: sphingoid base / N-acyl). For sphingolipid
# classes (Cer, HexCer, Hex2Cer, Hex3Cer, SM, GM3, SHexCer, PE-Cer) the part
# before "/" is the sphingoid base and the part after is the N-acyl chain.
# Modifiers are stripped to the carbon:double-bond core (";O2", ";O", "(2OH)";
# ether prefixes "O-"/"P-" -> e.g. O-22:1 counts as 22:1). Excluded (no chain-
# level information): sum-composition names (e.g. PC(42:6), SM(34:1;O2)),
# 2-token CL names that give acyl-pair sums (CL(36:4_38:5)), non-lipids, and
# single-chain species (lyso, FA, CE, incl. LPC(x/0:0)). A species counts once
# per distinct chain it carries.
# TESTS: per chain, two-sided Wilcoxon rank-sum of the t of species carrying the
# chain vs all other chain-resolved species in the same reference set; BH FDR
# within each set; and one-sample Wilcoxon signed-rank of t vs 0. Sets: "any position" (all chain-resolved species; the
# Results numbers), "glycerolipid chain" (non-sphingolipid species; plotted,
# upper), "N-acyl" (sphingolipids; plotted, lower). Chains with n >= 5 plotted.
# Grey points: species t; diamond: median t, red / blue = female / male-biased
# (signed-rank vs 0, BH FDR < 0.05), grey = not significant; right: n species /
# n classes.
# Writes figure_source_data/FigS11AB_acyl_chain_sex_bias.csv (all chains/sets).
# NOTE (numbers, "any position", computed; 22 Dec 2026 deduplicated: 798 of 1,069 chain-resolved,
# 152 single-chain, 119 without; 22:1 n = 26, 9 classes, median t = +8.55). Before: 863 of 1,254 species chain-resolved
# (170 single-chain and 221 without chain information excluded).
# 22:1: n = 27, 9 classes, median t = +8.42 (as in the Results); rank-sum vs
# other chain-resolved species p = 3.7e-7 (Results 2.7e-7; signed-rank vs 0
# p = 3.8e-6). 18:0: n = 133, 12 classes, median t = -2.80, 60.9% female,
# p = 4.0e-10 (Results n = 140, median -2.92, p = 3.8e-11; not reproduced by
# any parsing variant tried: counting single-chain species too gives n = 140
# but median -2.57, p = 9.7e-11 vs all other species, and then 22:1 n = 32).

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

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

e_s5d <- new.env()
load(file.path(FCGL_REPO, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData"), envir = e_s5d)
lip_s5d <- e_s5d$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
rm(e_s5d)
stopifnot(nrow(lip_s5d) == 1069, !anyDuplicated(lip_s5d$ID))  # 1,254 before the 22 Dec 2026 deduplication

## ---- chain parsing ----
sl_s5d <- c("Cer", "HexCer", "Hex2Cer", "Hex3Cer", "SM", "GM3", "SHexCer", "PE-Cer")
lip_s5d$cls <- sub("\\(.*$", "", lip_s5d$ID)
lip_s5d$inner <- ifelse(grepl("\\(", lip_s5d$ID), sub("^[^(]*\\((.*)\\)$", "\\1", lip_s5d$ID), "")
tok_s5d <- lapply(strsplit(lip_s5d$inner, "[_/]"), function(x) x[x != "0:0"])
core_s5d <- function(x) sub("^[OP]-", "", sub("\\(.*$", "", sub(";.*$", "", x)))
lip_s5d$n_tok <- lengths(tok_s5d)
single_cls_s5d <- c("LPA", "LPC", "LPE", "LPG", "LPI", "LPS", "FA", "CE")
lip_s5d$status <- ifelse(lip_s5d$n_tok >= 2 & !(lip_s5d$cls == "CL" & lip_s5d$n_tok < 4), "chain-resolved",
                         ifelse(lip_s5d$n_tok == 1 & lip_s5d$cls %in% single_cls_s5d, "single chain", "no chain info"))
print(table(lip_s5d$status))
print(table(lip_s5d$cls[lip_s5d$status == "single chain"]))
res_s5d <- lip_s5d[lip_s5d$status == "chain-resolved", ]
tr_s5d <- tok_s5d[lip_s5d$status == "chain-resolved"]
long_s5d <- do.call(rbind, lapply(seq_len(nrow(res_s5d)), function(i) {
  is_sl <- res_s5d$cls[i] %in% sl_s5d
  data.frame(ID = res_s5d$ID[i], cls = res_s5d$cls[i], t = res_s5d$t[i], fdr = res_s5d$adj.P.Val[i],
             raw = tr_s5d[[i]], chain = core_s5d(tr_s5d[[i]]),
             position = if (is_sl) c("sphingoid base", "N-acyl") else rep("glycerolipid chain", length(tr_s5d[[i]])))
}))
stopifnot(all(grepl("^[0-9]+:[0-9]+$", long_s5d$chain)))
cat(sprintf("Chain-resolved species: %d of %d (%d classes); single-chain excluded: %d; no chain info: %d\n",
            nrow(res_s5d), nrow(lip_s5d), length(unique(res_s5d$cls)),
            sum(lip_s5d$status == "single chain"), sum(lip_s5d$status == "no chain info")))

## ---- per-chain statistics ----
chain_stats_s5d <- function(L, set_name) {
  ref <- unique(L[, c("ID", "cls", "t")])
  out <- do.call(rbind, lapply(sort(unique(L$chain)), function(cc) {
    ids <- unique(L$ID[L$chain == cc])
    s <- ref[ref$ID %in% ids, ]
    o <- ref$t[!ref$ID %in% ids]
    data.frame(set = set_name, chain = cc, n_species = nrow(s), n_classes = length(unique(s$cls)),
               classes = paste(sort(unique(s$cls)), collapse = ";"), median_t = median(s$t),
               pct_female_biased = 100 * mean(s$t < 0), n_reference = nrow(ref),
               p_ranksum_vs_other = if (nrow(s) >= 2 && length(o) >= 2) wilcox.test(s$t, o)$p.value else NA,
               p_signedrank_vs_0 = if (nrow(s) >= 2) wilcox.test(s$t, mu = 0)$p.value else NA)
  }))
  out$fdr_ranksum <- p.adjust(out$p_ranksum_vs_other, "BH")
  out$fdr_signedrank <- p.adjust(out$p_signedrank_vs_0, "BH")
  out
}
st_s5d <- rbind(
  chain_stats_s5d(long_s5d, "any position"),
  chain_stats_s5d(long_s5d[long_s5d$position == "glycerolipid chain", ], "glycerolipid chain"),
  chain_stats_s5d(long_s5d[long_s5d$position == "N-acyl", ], "N-acyl"),
  chain_stats_s5d(long_s5d[long_s5d$position == "sphingoid base", ], "sphingoid base")
)
st_s5d$carbons <- as.integer(sub(":.*", "", st_s5d$chain))
st_s5d$double_bonds <- as.integer(sub(".*:", "", st_s5d$chain))
st_s5d <- st_s5d[order(st_s5d$set, st_s5d$carbons, st_s5d$double_bonds), ]
write.csv(transform(st_s5d, median_t = round(median_t, 3), pct_female_biased = round(pct_female_biased, 1),
                    p_ranksum_vs_other = signif(p_ranksum_vs_other, 3), p_signedrank_vs_0 = signif(p_signedrank_vs_0, 3),
                    fdr_ranksum = signif(fdr_ranksum, 3), fdr_signedrank = signif(fdr_signedrank, 3)),
          fcgl_path("fcgl_paper/figure_source_data/FigS11AB_acyl_chain_sex_bias.csv"),
          row.names = FALSE)
print(st_s5d[st_s5d$chain %in% c("22:1", "18:0", "16:0") & st_s5d$set != "sphingoid base",
             c("set", "chain", "n_species", "n_classes", "median_t", "pct_female_biased", "p_ranksum_vs_other", "p_signedrank_vs_0")],
      digits = 3, row.names = FALSE)

## ---- plot ----
pl_s5d <- st_s5d[st_s5d$set %in% c("glycerolipid chain", "N-acyl") & st_s5d$n_species >= 5, ]
pl_s5d$panel <- factor(ifelse(pl_s5d$set == "N-acyl", "Sphingolipid N-acyl chains", "Glycerolipid chains (sn)"),
                       levels = c("Glycerolipid chains (sn)", "Sphingolipid N-acyl chains"))
pl_s5d$key <- paste(pl_s5d$set, pl_s5d$chain)
pl_s5d$ylab <- factor(pl_s5d$key, levels = rev(pl_s5d$key))
pl_s5d$dir <- ifelse(pl_s5d$fdr_signedrank >= 0.05, "ns", ifelse(pl_s5d$median_t < 0, "female", "male"))
pt_s5d <- long_s5d[long_s5d$position %in% c("glycerolipid chain", "N-acyl"), ]
pt_s5d <- unique(pt_s5d[, c("ID", "t", "chain", "position")])
pt_s5d$key <- paste(pt_s5d$position, pt_s5d$chain)
pt_s5d <- pt_s5d[pt_s5d$key %in% pl_s5d$key, ]
pt_s5d$ylab <- factor(pt_s5d$key, levels = levels(pl_s5d$ylab))
pt_s5d$panel <- pl_s5d$panel[match(pt_s5d$key, pl_s5d$key)]
set.seed(1)
pt_s5d$jy <- as.numeric(pt_s5d$ylab) + runif(nrow(pt_s5d), -0.22, 0.22)
pl_s5d$yn <- as.numeric(pl_s5d$ylab)
minus_s5d <- function(v) gsub("-", "−", format(v, trim = TRUE))
lab_y_s5d <- setNames(sub("^.* ", "", levels(pl_s5d$ylab)), seq_along(levels(pl_s5d$ylab)))

p_s5d <- ggplot() +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_point(data = pt_s5d, aes(t, jy), colour = "grey72", size = 0.35, stroke = 0) +
  geom_point(data = pl_s5d, aes(median_t, yn, fill = dir), shape = 23, size = 1.7, stroke = 0.25, colour = "black") +
  geom_text(data = pl_s5d, aes(x = 27.5, y = yn, label = sprintf("%d / %d", n_species, n_classes)),
            hjust = 1, family = "Arial", size = pt(FCG$annot_small)) +
  geom_text(data = data.frame(panel = factor(levels(pl_s5d$panel)[1], levels = levels(pl_s5d$panel)),
                              y = max(pl_s5d$yn) + 1.1),
            aes(x = 27.5, y = y, label = "n / classes"), hjust = 1, family = "Arial", size = pt(FCG$annot_small),
            fontface = "bold") +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c(female = "#e54141", male = "#4173d8", ns = "grey70"),
                    labels = c(female = "Female-biased", male = "Male-biased", ns = "n.s."), name = NULL) +
  scale_y_continuous(breaks = seq_along(lab_y_s5d), labels = lab_y_s5d, expand = expansion(add = 0.6)) +
  scale_x_continuous(breaks = seq(-20, 20, 10), labels = minus_s5d) +
  coord_cartesian(xlim = c(-24, 28), clip = "off") +
  labs(x = "Lipid gonadal sex bias (t, male vs female)", y = "Acyl chain") +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(colour = "black", size = FCG$axis_text),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    strip.background = element_blank(),
    strip.text.y = element_text(angle = -90, size = FCG$strip_text),
    legend.position = "top",
    legend.text = element_text(size = FCG$legend_text),
    legend.key.size = unit(0.3, "cm"),
    legend.margin = margin(0, 0, -4, 0),
    panel.spacing.y = unit(0.25, "cm")
  )

ggsave(
  filename = fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS11A_acyl_chain_sex_bias.pdf"),
  plot = p_s5d,
  width = 2.7413,
  height = 5.1580,
  units = "in",
  device = cairo_pdf
)


### Fig. S11 - Sphingolipid N-acyl chain length and sex bias (S11B) ###
#
# Chain-resolved sphingolipid species (Cer, HexCer, SM, PE-Cer; sphingoid base /
# N-acyl names, parsed as in S5D) by N-acyl carbon number (all double-bond /
# hydroxyl variants pooled). y = lipid gonadal sex bias t (Testes vs Ovaries).
# Points: species, red / blue = female- / male-biased (lipid FDR < 0.05), grey
# otherwise; black bar = median t per chain length; top: n species and %
# female-biased (t < 0). C16 (the CERS6-preferred N-acyl length) is shaded.
# Sum-composition-only sphingolipids (e.g. SM(34:1;O2), GM3, Hex2/3Cer, SHexCer)
# carry no N-acyl information and are excluded.
# NOTE (numbers, computed): 148 of 182 sphingolipids chain-resolved. C16 N-acyl:
# n = 16 (15 x 16:0 + one 16:1(2OH)), 87.5% female-biased by sign, median t =
# -8.01 (16:0 only: n = 15, 93.3%, -8.02). The Results' "n = 26, 92%, median
# -5.55" is not reproduced (adding the 34-carbon sum compositions gives n = 20).
# Female bias is not specific to C16: 14-19, 23-26 carbons are also >= 75%
# female; C22 is the male-biased length.

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

e_s5e <- new.env()
load(file.path(FCGL_REPO, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData"), envir = e_s5e)
lip_s5e <- e_s5e$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
rm(e_s5e)
# 23 December 2026: 1,254 was the FCG lipidome before the 22 December deduplication
# (Workflow 49). ttop_full_list "Testes vs Ovaries" now holds 1,069, so this guard was
# failing the run rather than catching a change.
stopifnot(nrow(lip_s5e) == 1069)

sl_s5e <- c("Cer", "HexCer", "Hex2Cer", "Hex3Cer", "SM", "GM3", "SHexCer", "PE-Cer")
lip_s5e$cls <- sub("\\(.*$", "", lip_s5e$ID)
lip_s5e$inner <- ifelse(grepl("\\(", lip_s5e$ID), sub("^[^(]*\\((.*)\\)$", "\\1", lip_s5e$ID), "")
sl_all_s5e <- lip_s5e[lip_s5e$cls %in% sl_s5e, ]
s_s5e <- sl_all_s5e[grepl("/", sl_all_s5e$inner), ]
cat(sprintf("Sphingolipids: %d; chain-resolved (base/N-acyl): %d; sum-composition only (excluded): %d\n",
            nrow(sl_all_s5e), nrow(s_s5e), nrow(sl_all_s5e) - nrow(s_s5e)))
s_s5e$nacyl <- sub("^[OP]-", "", sub("\\(.*$", "", sub(";.*$", "", sub("^.*/", "", s_s5e$inner))))
stopifnot(all(grepl("^[0-9]+:[0-9]+$", s_s5e$nacyl)))
s_s5e$len <- as.integer(sub(":.*", "", s_s5e$nacyl))

sm_s5e <- do.call(rbind, lapply(split(s_s5e, s_s5e$len), function(d) {
  data.frame(len = d$len[1], n = nrow(d), median_t = median(d$t), pct_female = 100 * mean(d$t < 0),
             n_fdr_female = sum(d$adj.P.Val < 0.05 & d$t < 0), n_fdr_male = sum(d$adj.P.Val < 0.05 & d$t > 0))
}))
print(sm_s5e, digits = 3, row.names = FALSE)
c16_s5e <- s_s5e[s_s5e$len == 16, ]
cat(sprintf("C16 N-acyl sphingolipids: n = %d, %d female-biased by sign (%.1f%%), median t = %.2f; species: %s\n",
            nrow(c16_s5e), sum(c16_s5e$t < 0), 100 * mean(c16_s5e$t < 0), median(c16_s5e$t),
            paste(c16_s5e$ID, collapse = ", ")))
cat(sprintf("C16:0 only: n = %d, %.1f%% female, median t = %.2f\n", sum(s_s5e$nacyl == "16:0"),
            100 * mean(s_s5e$t[s_s5e$nacyl == "16:0"] < 0), median(s_s5e$t[s_s5e$nacyl == "16:0"])))
print(cor.test(s_s5e$len, s_s5e$t, method = "spearman", exact = FALSE))

## ---- plot ----
s_s5e$dir <- ifelse(s_s5e$adj.P.Val >= 0.05, "ns", ifelse(s_s5e$t < 0, "female", "male"))
s_s5e$dir <- factor(s_s5e$dir, levels = c("female", "male", "ns"))
s_s5e$x <- s_s5e$len + vipor::offsetX(s_s5e$t, s_s5e$len, width = 0.38, method = "quasirandom", varwidth = FALSE)
minus_s5e <- function(v) gsub("-", "−", format(v, trim = TRUE))
yt_s5e <- 32
p_s5e <- ggplot() +
  annotate("rect", xmin = 15.5, xmax = 16.5, ymin = -Inf, ymax = Inf, fill = "#e54141", alpha = 0.1) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_point(data = s_s5e, aes(x, t, colour = dir), size = 0.9, stroke = 0) +
  geom_segment(data = sm_s5e, aes(x = len - 0.38, xend = len + 0.38, y = median_t, yend = median_t), linewidth = 0.5) +
  geom_text(data = sm_s5e, aes(x = len, y = yt_s5e, label = n), family = "Arial", size = pt(FCG$annot_small)) +
  geom_text(data = sm_s5e, aes(x = len, y = yt_s5e - 2.6, label = sprintf("%.0f", pct_female)),
            family = "Arial", size = pt(FCG$annot_small), colour = "#e54141") +
  annotate("text", x = 12.45, y = c(yt_s5e, yt_s5e - 2.6), label = c("n", "% F"), hjust = 1,
           family = "Arial", size = pt(FCG$annot_small), colour = c("black", "#e54141")) +
  scale_colour_manual(values = c(female = "#e54141", male = "#4173d8", ns = "grey65"),
                      labels = c(female = "Female-biased", male = "Male-biased", ns = "n.s."), name = NULL) +
  scale_x_continuous(breaks = seq(14, 30, 2)) +
  scale_y_continuous(breaks = seq(-20, 20, 10), labels = minus_s5e) +
  coord_cartesian(xlim = c(13.5, 30.5), ylim = c(-21, 33.5), clip = "off") +
  labs(x = "Sphingolipid N-acyl chain length (carbons)", y = "Lipid gonadal sex bias\n(t, male vs female)") +
  fcgl_theme_supp() +
  theme(
    axis.text = element_text(colour = "black", size = FCG$axis_text),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    legend.position = "top",
    legend.text = element_text(size = FCG$legend_text),
    legend.key.size = unit(0.3, "cm"),
    legend.margin = margin(0, 0, -4, 0),
    plot.margin = margin(4, 4, 4, 14)
  ) +
  guides(colour = guide_legend(override.aes = list(size = 1.6)))

ggsave(
  filename = fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS11B_sphingolipid_nacyl_length_sex_bias.pdf"),
  plot = p_s5e,
  # full width (was 69.5 mm): the chain-length axis and the legend were crowded
  width = SUPP$full / 25.4,
  height = 50 / 25.4,
  units = "in",
  device = cairo_pdf
)


### Fig. S11 - Assemble full figure (supp_figures/FigureS11.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S11"))
