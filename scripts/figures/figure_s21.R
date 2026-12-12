### Figure S21 panels ###
#
# Human liver zonation (supplement to Figure 4).
#
# Sections in this file:
#   S21A
#   S21B
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS21*.pdf, assembled into
# supp_figures/FigureS21.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S21 - Human hepatocyte zonation assignment (S21A) ###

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
library(data.table)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

hdir13 <- "fcgl_paper/human/rahman"  # old-path key; files resolved by fcgl_path()

cells13 <- fread(fcgl_path(hdir13, "human_rahman_cells.csv.gz"),
                 select = c("donor_id", "sex", "age", "is_hep", "zonation_type"))
don13 <- cells13[is_hep == TRUE, .(
  n_hep = .N,
  pc_frac = sum(zonation_type == "Pericentral", na.rm = TRUE) /
            sum(zonation_type %in% c("Pericentral", "Periportal"))),
  by = .(donor_id, sex, age)]
don13$lo <- as.integer(sub("^(\\d+).*$", "\\1", don13$age))
don13$hi <- as.integer(sub("^\\d+\\s*[-‒–—]\\s*(\\d+).*$", "\\1", don13$age))
don13$cohort <- ifelse(!is.na(don13$hi) & don13$hi <= 50, "≤50 y",
                ifelse(!is.na(don13$lo) & don13$lo > 50, ">50 y", NA))
don13$sex <- factor(tools::toTitleCase(tolower(as.character(don13$sex))),
                    levels = c("Female", "Male"))
don13$cohort <- factor(don13$cohort, levels = c("≤50 y", ">50 y"))
stopifnot(nrow(don13) == 35)
cat("S14A: donors per cohort and sex\n"); print(table(don13$cohort, don13$sex, useNA = "ifany"))

p13a <- ggplot(subset(don13, !is.na(cohort)), aes(cohort, 100 * pc_frac)) +
  geom_hline(yintercept = 50, linetype = "dashed", linewidth = 0.25, colour = "grey60") +
  geom_point(aes(colour = sex), position = position_jitter(width = 0.14, height = 0, seed = 1),
             size = 1.1, shape = 16) +
  scale_colour_manual(values = c(Female = "#e54141", Male = "#4173d8"), name = NULL) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  labs(x = "Donor age", y = "Pericentral hepatocytes (%)") +
  fcgl_theme_supp() +
  theme(legend.position = "top", legend.key.size = unit(2.8, "mm"),
        legend.margin = margin(0, 0, 0, 0))

fcgl_supp_save(p13a, "FigS21A_human_zonation_assignment.pdf", SUPP$half, 55)


### Fig. S21 - Zonation-resolved sex-bias agreement before and after menopause (S21B) ###

library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

hdir13 <- "fcgl_paper/human/rahman"  # old-path key; files resolved by fcgl_path()
runs13  <- c("≤50 y" = "age_le50_min20", ">50 y" = "age_gt50_min20")
comps13 <- c(Pericentral = "sex_in_pc", Periportal = "sex_in_pp")
MOUSE_SIG_T13 <- 5.4

res13 <- do.call(rbind, lapply(names(runs13), function(r) do.call(rbind, lapply(names(comps13), function(cm) {
  d <- read.csv(fcgl_path(hdir13, sprintf("human_rahman_mousehuman_%s_%s.csv", comps13[[cm]], runs13[[r]])))
  k <- abs(d$mouse_t) > MOUSE_SIG_T13 & !is.na(d$human_t)
  a <- sum(sign(d$mouse_t[k]) == sign(d$human_t[k])); bt <- binom.test(a, sum(k), 0.5)
  data.frame(cohort = r, zone = cm, n = sum(k), agree = a / sum(k),
             lo = bt$conf.int[1], hi = bt$conf.int[2], p = bt$p.value)
}))))
print(res13, digits = 4)

fmt_p13 <- function(p) {
  if (p >= 0.001) return(sprintf("italic(P) == '%s'", formatC(p, digits = 2, format = "fg")))
  e <- floor(log10(p)); m <- p / 10^e
  sprintf("italic(P) == '%.1f' %%*%% 10^'%s'", m, sub("-", "−", as.character(e)))
}
res13$plab <- vapply(res13$p, fmt_p13, "")
res13$cohort <- factor(res13$cohort, levels = names(runs13))
res13$zone <- factor(res13$zone, levels = names(comps13))

pd13 <- position_dodge(width = 0.6)
p13b <- ggplot(res13, aes(zone, 100 * agree, group = cohort)) +
  geom_hline(yintercept = 50, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
  geom_errorbar(aes(ymin = 100 * lo, ymax = 100 * hi, colour = cohort),
                position = pd13, width = 0.16, linewidth = 0.4) +
  geom_point(aes(colour = cohort), position = pd13, size = 1.4) +
  geom_text(aes(y = 100 * hi + 1, label = plab), position = pd13, parse = TRUE,
            vjust = 0, family = "Arial", size = pt(FCG$annot_dense)) +
  scale_colour_manual(values = c(`≤50 y` = "#e54141", `>50 y` = "#7a7a7a"),
                      name = "Donor age") +
  scale_y_continuous(limits = c(47, 72), breaks = seq(50, 70, 5)) +
  labs(x = NULL, y = "Mouse sex-biased genes with<br>same direction in human (%)") +
  fcgl_theme_supp() +
  theme(axis.title.y = ggtext::element_markdown(size = FCG$annot_small, lineheight = 1.1, halign = 0.5),
        legend.position = "top", legend.key.size = unit(2.8, "mm"),
        legend.margin = margin(0, 0, 0, 0))

fcgl_supp_save(p13b, "FigS21B_human_zonation_agreement.pdf", SUPP$half, 55)


### Fig. S21 - Assemble full figure (supp_figures/FigureS21.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S21"))
