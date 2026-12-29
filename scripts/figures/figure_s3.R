### Figure S3 panels ###
#
# Human plasma lipidome comparison; gonadal lipid sex bias in sorted hepatocytes.
#
# Sections in this file:
#   S3A
#   S3B (added 2026-12-01; writes Table S3c)
#
# One script per published supplementary figure. Each section loads its own
# libraries and data, so any section can be run on its own; there is no shared
# preamble. Outputs: supp_figures/.build/panels/FigS3*.pdf, assembled into
# supp_figures/FigureS3.pdf by the call at the end.
#
# NOTE: object names inside each section keep the suffix they had before the
# scripts were split one-per-figure on 2026-11-28 (e.g. _s7e in what is now
# S15C). Only the published panel ids were rewritten; the suffixes are local
# to their section and renaming them would have touched far more code.


### Fig. S3 - Comparison with human plasma lipidome (S3A) ###

# Mouse hepatic gonadal sex effect (FCG, Testes vs Ovaries, 43 mice) compared
# with published per-species plasma lipid effects of Beyene et al. 2020 PLoS
# Biol 18:e3000870 (doi:10.1371/journal.pbio.3000870; AusDiab, targeted
# LC-MS/MS). Files, URLs and sha256: figure_source_data/published/beyene_2020/
# PROVENANCE.md. Two published human contrasts, both % difference of log10
# concentration converted here to log2 ratios, log2(1 + %/100):
#  1. Sex: men relative to women, AusDiab n = 10,339, adjusted for age, BMI,
#     total cholesterol, HDL-C and triglycerides (S1 Data, sheets "Fig 1B",
#     "Fig 1C" and "Fig 1D", the 746 AusDiab species, plus PC(28:0) from the S5
#     Table's AusDiab columns: 747 in all). Positive = higher in men. Busselton
#     was dropped entirely on 2026-12-27, filter included. The supplement gives no lipoprotein-unadjusted per-species sex
#     estimates (the age + BMI model of the Methods is not tabulated).
#  2. Menopause: post- relative to pre-menopausal women aged 40-60 y
#     (n = 1,920; HRT users and women unsure of status excluded), adjusted for
#     age, BMI, smoking and diabetes, not for clinical lipids (S1 Data, sheet
#     "Fig 6", columns "Women 40-60 years old"). Positive = higher after
#     menopause; compared with the same mouse Testes - Ovaries effect, i.e. the
#     ovarian-hormone-deprived (male) gonadal state taken as the analogue of
#     post-menopause. The same 747 species.
# Matching (as Fig. S2C): class + sum composition (LIPID MAPS shorthand). Beyene
# names -> sum composition: d18:1 etc. sphingoid bases -> ;O2 (+1 for "(OH)"
# fatty acid), dhCer -> Cer, Sulfatide -> SHexCer, 15-MHDA (methyl-branched
# 17:0) -> 17:0, P-x:y -> O-x:(y+1), PC(O-/P-) -> "PC O-" etc.; isomer tags
# (a)/(b)/(c), (n3)/(n6), [sn1]/[sn2], [NL-x] are dropped; a composite entry
# "A/B" is kept only when all parts give the same sum composition. Several
# Beyene measures of one sum composition (isomers, sn1/sn2, TG neutral losses)
# are averaged on the log2 scale (unweighted; concentrations are not
# published). Acylcarnitines, COH, DE, ubiquinone, GM1 have no FCG counterpart.
# FCG effect: limma Testes - Ovaries on log2 of abundances summed per sum
# composition within each mouse (identical to Fig. S2C). Positive = male.
# Statistics: Spearman rho, % sign agreement (exact binomial vs 50%), per class
# mean effect (mean log2 ratio over matched species, shown as %). SM strip: SM
# sum compositions with one double bond (d18:1 + saturated N-acyl), N-acyl
# length = total C - 18. Colours: blue = positive (male / Testes, or higher
# after menopause), red = negative; grey in scatters = signs disagree.

## ---- locate this script's own directory ------------------------------------
## Replaces a dead absolute path outside the repository (2026-12-08).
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

library(dplyr)
library(readr)
library(readxl)
library(limma)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))
library(patchwork)
library(tidyr)

# 2026-12-23: the lipid-matrix read below was repointed from the superseded
# ../misc/data/metabolomics/Lipid_data_file_JPC_cleaned.csv (1,254 features) to the
# canonical ../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv
# (1,069 features) that the 22 December deduplication (Workflow 49) made
# canonical. Same layout, so only the path changed; the counts in this file
# were re-measured on the new matrix.
repo_s1l <- FCGL_REPO
bey_dir_s1l <- "fcgl_paper/figure_source_data/published/beyene_2020"  # old-path key; files resolved by fcgl_path()

## ---- FCG data (as Fig. S2C) ----
lip_s1l <- as.data.frame(read_csv(file.path(repo_s1l, "../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv"), show_col_types = FALSE))
rownames(lip_s1l) <- lip_s1l[["Unnamed: 0"]]
lip_s1l <- as.data.frame(t(lip_s1l[, -1]))
names(lip_s1l) <- gsub("-", "_", gsub("-0", "-", names(lip_s1l)))
meta_s1l <- as.data.frame(read_excel(file.path(repo_s1l, "data/Suppl_Table_1_OverviewData.xlsx")))[, 2:5]
names(meta_s1l)[1] <- "sample"
rna_s1l <- unique(gsub("-", "_", read.csv(file.path(repo_s1l, "data/RNA/meta_data_df.csv"))$sample_name))
meta_s1l <- meta_s1l %>% filter(sample %in% colnames(lip_s1l), sample %in% rna_s1l)
raw_s1l <- as.matrix(lip_s1l[, meta_s1l$sample])
stopifnot(all(dim(raw_s1l) == c(1069, 43)), all(raw_s1l > 0))
gon_s1l <- factor(meta_s1l$gonadal_type, levels = c("Ovaries", "Testes"))
stopifnot(sum(gon_s1l == "Testes") == 22, sum(gon_s1l == "Ovaries") == 21)

fcg_limma_s1l <- function(m) {
  des <- model.matrix(~ 0 + gon_s1l)
  colnames(des) <- levels(gon_s1l)
  fit <- eBayes(contrasts.fit(lmFit(log2(m), des), makeContrasts(Testes - Ovaries, levels = des)))
  data.frame(key = rownames(m), logFC = fit$coefficients[, 1], t = fit$t[, 1], P = fit$p.value[, 1])
}
env_s1l <- new.env()
load(file.path(repo_s1l, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData"), envir = env_s1l)
tto_s1l <- env_s1l$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
rm(env_s1l)
chk_s1l <- fcg_limma_s1l(raw_s1l)
stopifnot(max(abs(chk_s1l$logFC - tto_s1l$logFC[match(chk_s1l$key, tto_s1l$ID)])) < 1e-8)

sum_comp_s1l <- function(cls, body) { # identical to sum_comp_s1j (Fig. S2C)
  ether <- grepl("^[OP]-", body)
  plasm <- grepl("^P-", body)
  ch <- regmatches(body, gregexpr("[0-9]+:[0-9]+", body))[[1]]
  if (length(ch) == 0) return(NA_character_)
  cc <- sum(as.integer(sub(":.*", "", ch)))
  db <- sum(as.integer(sub(".*:", "", ch))) + plasm
  sphingo <- grepl(";O[0-9]", body)
  if (sphingo) {
    ox <- as.integer(sub(".*;O([0-9]).*", "\\1", regmatches(body, regexpr(";O[0-9]", body))))
    ox <- ox + grepl("/[0-9]+:[0-9]+;O($|[^0-9])", body) + grepl("\\(2OH\\)", body)
    return(sprintf("%s %d:%d;O%d", cls, cc, db, ox))
  }
  sprintf("%s %s%d:%d%s", cls, ifelse(ether, "O-", ""), cc, db, ifelse(grepl(";O", body), ";O", ""))
}
fcg_names_s1l <- data.frame(ID = rownames(raw_s1l)) %>%
  mutate(cls = sub("\\(.*", "", ID),
         body = sub("^[^(]*\\((.*)\\)$", "\\1", ID),
         cls = ifelse(grepl("^[OP]-", body), paste(cls, "O-"), cls),
         sum_comp = mapply(sum_comp_s1l, sub(" O-", "", cls), body))
ok_s1l <- !is.na(fcg_names_s1l$sum_comp)
fcg_sp_mat_s1l <- rowsum(raw_s1l[ok_s1l, ], factor(fcg_names_s1l$sum_comp[ok_s1l]), reorder = TRUE)
fcg_sp_s1l <- fcg_limma_s1l(fcg_sp_mat_s1l) %>%
  mutate(n_fcg_features = as.integer(table(fcg_names_s1l$sum_comp[ok_s1l])[key]))

## ---- Beyene et al. 2020 (AusDiab only since 2026-12-27) ----
# The human side used to be the 563 species of the S5 Table, i.e. the ones measured in BOTH published
# cohorts, with Busselton and the meta-analysis carried along as sensitivity columns. AusDiab is now the
# only cohort, so the species set is every one AusDiab measured: the 746 of the S1 Data sheets behind
# Beyene's Fig. 1B-D, plus PC(28:0), which those sheets omit and the S5 Table's AusDiab columns carry.
f1_s1l <- bind_rows(lapply(c("Fig 1B", "Fig 1C", "Fig 1D"), function(s) {
  x <- suppressMessages(fcgl_read_sheet(fcgl_path(bey_dir_s1l, "journal.pbio.3000870.s037.xlsx"),
                                        sheet = s, col_names = FALSE))
  stopifnot(x[[2]][2] == "Lipid species", grepl("men relative to women", x[[3]][2]), x[[6]][2] == "p-value")
  x[-(1:2), ] %>% transmute(beyene_name = ...2, sex_pct = as.numeric(...3), sex_p = as.numeric(...6),
                            sex_q = as.numeric(...7))
}))
stopifnot(nrow(f1_s1l) == 746, !anyNA(f1_s1l$sex_pct), !anyDuplicated(f1_s1l$beyene_name))
s5_s1l <- suppressMessages(fcgl_read_sheet(fcgl_path(bey_dir_s1l, "journal.pbio.3000870.s024.xlsx"), skip = 2, col_names = FALSE))
stopifnot(s5_s1l[[2]][1] == "Lipid species", grepl("men relative to women", s5_s1l[[3]][1]))
s5_s1l <- s5_s1l[-1, ] %>%
  transmute(beyene_name = ...2, sex_pct = as.numeric(...3), sex_p = as.numeric(...6), sex_q = as.numeric(...7))
stopifnot(nrow(s5_s1l) == 563, !anyNA(s5_s1l$sex_pct))
# The S5 Table's AusDiab columns are the Fig. 1 (S1 Data) estimates for the 562 species both carry.
m_s1l <- match(s5_s1l$beyene_name, f1_s1l$beyene_name)
stopifnot(sum(!is.na(m_s1l)) == 562,
          max(abs(s5_s1l$sex_pct[!is.na(m_s1l)] - f1_s1l$sex_pct[m_s1l[!is.na(m_s1l)]])) < 1e-8,
          identical(s5_s1l$beyene_name[is.na(m_s1l)], "PC(28:0)"))
s5_s1l <- bind_rows(f1_s1l, s5_s1l[is.na(m_s1l), ])
stopifnot(nrow(s5_s1l) == 747, !anyDuplicated(s5_s1l$beyene_name))
f6_s1l <- suppressMessages(fcgl_read_sheet(fcgl_path(bey_dir_s1l, "journal.pbio.3000870.s037.xlsx"), sheet = "Fig 6", col_names = FALSE))
stopifnot(f6_s1l[[8]][2] == "(Women 40-60 years old)", grepl("post relative to pre", f6_s1l[[8]][3]),
          f6_s1l[[2]][3] == "Lipid species")
f6_s1l <- f6_s1l[-(1:3), ] %>%
  transmute(beyene_name = ...2, meno_pct = as.numeric(...8), meno_p = as.numeric(...11), meno_q = as.numeric(...12))
stopifnot(nrow(f6_s1l) == 747, all(s5_s1l$beyene_name %in% f6_s1l$beyene_name))

bey_part_s1l <- function(comp) { # one Beyene name (no "/" composite) -> FCG-style sum composition
  x <- trimws(comp)
  repeat { y <- trimws(sub("\\s*(\\[[^]]*\\]|\\((a|b|c|n3|n6)\\))\\s*$", "", x)); if (y == x) break; x <- y }
  cls <- trimws(sub("\\(.*$", "", x))
  body <- gsub(" ", "", sub("^[^(]*\\((.*)\\)$", "\\1", x))
  if (!grepl("\\(", x)) return(NA_character_)
  body <- gsub("15-MHDA", "17:0", body)
  if (cls %in% c("dhCer", "Sulfatide")) cls <- c(dhCer = "Cer", Sulfatide = "SHexCer")[[cls]]
  if (!cls %in% c("Cer", "HexCer", "Hex2Cer", "Hex3Cer", "GM3", "SHexCer", "SM", "PC", "PE", "PI", "PS", "PG",
                  "LPC", "LPE", "LPI", "CE", "DG", "TG")) return(NA_character_)
  if (cls %in% c("Cer", "HexCer", "Hex2Cer", "Hex3Cer", "GM3", "SHexCer", "SM")) {
    body <- sub("^d([0-9]+:[0-9]+):?/", "\\1;O2/", body)                    # d18:1/16:0 -> 18:1;O2/16:0
    body <- sub("\\(OH\\)$", "(2OH)", body)
    if (!grepl(";O2", body)) body <- paste0(body, ";O2")                   # sum only, e.g. SM(34:3)
  } else {
    body <- gsub("/", "_", body)
  }
  cls2 <- ifelse(grepl("^[OP]-", body), paste(cls, "O-"), cls)
  sum_comp_s1l(sub(" O-", "", cls2), body)
}
bey_sum_s1l <- function(nm) {
  parts <- strsplit(nm, "\\s*/\\s*(?=[A-Za-z]+\\s*\\()", perl = TRUE)[[1]]
  sc <- unique(vapply(parts, bey_part_s1l, ""))
  if (length(sc) == 1) sc else NA_character_
}
bey_s1l <- s5_s1l %>%
  left_join(f6_s1l, by = "beyene_name") %>%
  mutate(sum_comp = vapply(beyene_name, bey_sum_s1l, ""),
         sex_l2 = log2(1 + sex_pct / 100), meno_l2 = log2(1 + meno_pct / 100))
stopifnot(bey_s1l$sum_comp[bey_s1l$beyene_name == "SM(d18:1/22:0)/SM(d16:1/24:0)"] == "SM 40:1;O2",
          bey_s1l$sum_comp[bey_s1l$beyene_name == "PE(P-16:0/20:4)"] == "PE O-36:5",
          bey_s1l$sum_comp[bey_s1l$beyene_name == "Sulfatide (d18:1:/24:0(OH))"] == "SHexCer 42:1;O3",
          bey_s1l$sum_comp[bey_s1l$beyene_name == "LPC(15-MHDA) [sn1] / LPC(17:0) [sn2]"] == "LPC 17:0",
          bey_s1l$sum_comp[bey_s1l$beyene_name == "TG(52:3) [NL-18:2]"] == "TG 52:3",
          !anyNA(bey_s1l$meno_l2))
cat("Beyene measures:", nrow(bey_s1l), "| with a sum composition:", sum(!is.na(bey_s1l$sum_comp)),
    "| unique sum compositions:", n_distinct(na.omit(bey_s1l$sum_comp)), "\n")

bey_sc_s1l <- bey_s1l %>% filter(!is.na(sum_comp)) %>%
  group_by(key = sum_comp) %>%
  summarise(beyene_names = paste(beyene_name, collapse = "; "), n_beyene = n(),
            sex_log2 = mean(sex_l2), meno_log2 = mean(meno_l2),
            sex_p = ifelse(n() == 1, sex_p, NA_real_), meno_p = ifelse(n() == 1, meno_p, NA_real_),
            .groups = "drop")

## ---- matched table (Table S3, file TableS3b) ----
tab_s1l <- inner_join(fcg_sp_s1l, bey_sc_s1l, by = "key") %>%
  mutate(class = sub("^(\\S+)( O-)?.*$", "\\1\\2", key)) %>%
  transmute(lipid = key, class, n_fcg_features, fcg_log2FC = logFC, fcg_t = t, fcg_p = P,
            beyene_names, n_beyene,
            human_sex_log2 = sex_log2, human_sex_pct = 100 * (2^sex_log2 - 1), human_sex_p = sex_p,
            human_meno_log2 = meno_log2, human_meno_pct = 100 * (2^meno_log2 - 1), human_meno_p = meno_p,
            agree_sex = sign(fcg_log2FC) == sign(human_sex_log2),
            agree_meno = sign(fcg_log2FC) == sign(human_meno_log2)) %>%
  arrange(class, lipid)
write.csv(tab_s1l, fcgl_path("fcgl_paper/figure_source_data/TableS3b_human_plasma_lipidome_comparison.csv"),
          row.names = FALSE)
cat("matched sum compositions:", nrow(tab_s1l), "| FCG features in them:", sum(tab_s1l$n_fcg_features),
    "| Beyene measures in them:", sum(tab_s1l$n_beyene), "\n")

cmp_s1l <- c(sex = "Men vs women", meno = "Post- vs pre-menopause (40–60 y)")
stat_s1l <- bind_rows(lapply(names(cmp_s1l), function(k) {
  y <- tab_s1l[[paste0("human_", k, "_log2")]]; a <- tab_s1l[[paste0("agree_", k)]]
  ct <- suppressWarnings(cor.test(tab_s1l$fcg_log2FC, y, method = "spearman"))
  bt <- binom.test(sum(a), length(a))
  data.frame(comparison = k, n = length(y), rho = unname(ct$estimate), p_rho = ct$p.value,
             r = cor(tab_s1l$fcg_log2FC, y), agree_pct = 100 * mean(a), p_binom = bt$p.value)
}))
print(stat_s1l, digits = 3)
# sensitivity: one-to-one matches only
one_s1l <- filter(tab_s1l, n_fcg_features == 1, n_beyene == 1)
cat("one-to-one only: n =", nrow(one_s1l),
    "| rho sex =", round(cor(one_s1l$fcg_log2FC, one_s1l$human_sex_log2, method = "spearman"), 3),
    "| rho meno =", round(cor(one_s1l$fcg_log2FC, one_s1l$human_meno_log2, method = "spearman"), 3), "\n")

cls_s1l <- tab_s1l %>% group_by(class) %>%
  summarise(n = n(), fcg_pct = 100 * (2^mean(fcg_log2FC) - 1),
            sex_pct = 100 * (2^mean(human_sex_log2) - 1), meno_pct = 100 * (2^mean(human_meno_log2) - 1),
            fcg_male_pct = 100 * mean(fcg_log2FC > 0),
            sex_male_pct = 100 * mean(human_sex_log2 > 0), meno_up_pct = 100 * mean(human_meno_log2 > 0),
            agree_sex_pct = 100 * mean(agree_sex), agree_meno_pct = 100 * mean(agree_meno), .groups = "drop")
print(as.data.frame(cls_s1l), digits = 3)

sm_s1l <- tab_s1l %>% filter(class == "SM", grepl("^SM [0-9]+:1;O2$", lipid)) %>%
  mutate(acyl = as.integer(sub("^SM ([0-9]+):.*", "\\1", lipid)) - 18)
print(sm_s1l %>% select(lipid, acyl, fcg_log2FC, fcg_p, human_sex_pct, human_meno_pct, beyene_names), digits = 3)
print(tab_s1l %>% filter(class == "LPC") %>% select(lipid, fcg_log2FC, fcg_p, human_sex_pct, human_meno_pct), digits = 3)

## ---- panel ----
umin_s1l <- function(v) gsub("-", "−", format(v, trim = TRUE))
col_s1l <- c(male = "#4173d8", female = "#e54141", disagree = "grey65")
th_s1l <- fcgl_theme_supp() +
  theme(axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        axis.text = element_text(size = FCG$axis_text, colour = "black"), axis.title = element_text(size = FCG$axis_title),
        plot.title = element_text(size = FCG$plot_title, hjust = 0.5, margin = margin(b = 2)),
        strip.background = element_blank(), strip.text = element_text(size = FCG$strip_text))
fmt_p_s1l <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.2g", p))

scat_s1l <- function(k, ylab) {
  st <- stat_s1l[stat_s1l$comparison == k, ]
  d <- tab_s1l %>% mutate(y = .data[[paste0("human_", k, "_log2")]], a = .data[[paste0("agree_", k)]],
                          col = ifelse(!a, "disagree", ifelse(fcg_log2FC > 0, "male", "female")))
  ggplot(d, aes(fcg_log2FC, y)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey50") +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey50") +
    geom_point(aes(colour = col), size = 0.8, stroke = 0, alpha = 0.85) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.04, vjust = 1.1, family = "Arial", size = pt(FCG$annot_small), lineheight = 0.9,
             label = sprintf("n = %d, ρ = %s (%s)\nsign agreement %.0f%%", st$n, umin_s1l(sprintf("%.2f", st$rho)),
                             fmt_p_s1l(st$p_rho), st$agree_pct)) +
    scale_colour_manual(values = col_s1l, guide = "none") +
    scale_x_continuous(labels = umin_s1l) +
    scale_y_continuous(labels = umin_s1l, expand = expansion(mult = c(0.05, 0.25))) +
    # Wrapped: at ~37 mm of usable width the single-line title overran into
    # the neighbouring sub-panel's title.
    labs(x = "Mouse liver log2FC\n(gonadal male / female)", y = ylab, title = cmp_s1l[[k]]) + th_s1l
}
pH1 <- scat_s1l("sex", "Human plasma log2 (men / women)")
pH2 <- scat_s1l("meno", "Human plasma log2 (post / pre)")

cl_order_s1l <- cls_s1l %>% arrange(fcg_pct) %>% pull(class)
cl_long_s1l <- cls_s1l %>%
  select(class, n, `Mouse liver\ngonadal male / female` = fcg_pct, `Human plasma\nmen / women` = sex_pct,
         `Human plasma\npost / pre` = meno_pct) %>%
  pivot_longer(-c(class, n), names_to = "contrast", values_to = "pct") %>%
  mutate(class = factor(class, levels = cl_order_s1l),
         contrast = factor(contrast, levels = c("Mouse liver\ngonadal male / female", "Human plasma\nmen / women", "Human plasma\npost / pre")),
         dir = ifelse(pct > 0, "male", "female"))
agr_s1l <- cls_s1l %>% transmute(class = factor(class, levels = cl_order_s1l), n,
                                 lab = sprintf("%d  %.0f%% | %.0f%%", n, agree_sex_pct, agree_meno_pct))
pH3 <- ggplot(cl_long_s1l, aes(pct, class, fill = dir)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, linewidth = 0.25) +
  scale_fill_manual(values = col_s1l[c("male", "female")], guide = "none") +
  scale_x_continuous(labels = umin_s1l, n.breaks = 3) +
  facet_grid(~ contrast, scales = "free_x") +
  labs(x = "Mean difference over matched species (%)", y = NULL, title = "Class level") + th_s1l +
  theme(panel.spacing = unit(5, "pt"))
pH3b <- ggplot(agr_s1l, aes(0, class, label = lab)) +
  geom_text(family = "Arial", size = pt(FCG$annot_small), hjust = 0) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  # Wrapped: truncated to "n  agree sex | mer" in its 25 mm column.
  labs(x = NULL, y = NULL, title = "n   agree\nsex | meno") + th_s1l +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text = element_blank(),
        plot.title = element_text(size = FCG$plot_title, hjust = 0))

sm_long_s1l <- sm_s1l %>%
  # name must match the level set built from cl_long_s1l below, or factor()
  # turns every mouse row into NA and they land in a fourth, "NA" facet
  select(acyl, `Mouse liver\ngonadal male / female` = fcg_log2FC, `Human plasma\nmen / women` = human_sex_log2,
         `Human plasma\npost / pre` = human_meno_log2) %>%
  pivot_longer(-acyl, names_to = "contrast", values_to = "l2") %>%
  mutate(contrast = factor(contrast, levels = levels(cl_long_s1l$contrast)), dir = ifelse(l2 > 0, "male", "female"))
# shaded: very-long-chain male band, C22 in mouse, C24 in human
acyl_lv_s1l <- sort(unique(sm_long_s1l$acyl))
band_s1l <- data.frame(contrast = factor(levels(sm_long_s1l$contrast), levels = levels(sm_long_s1l$contrast)),
                       acyl = c(22, 24, 24)) %>%
  mutate(x = match(acyl, acyl_lv_s1l))
pH4 <- ggplot(sm_long_s1l, aes(factor(acyl, levels = acyl_lv_s1l), l2, fill = dir)) +
  geom_rect(data = band_s1l, aes(xmin = x - 0.5, xmax = x + 0.5, ymin = -Inf, ymax = Inf), inherit.aes = FALSE,
            fill = "grey90") +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.25) +
  scale_fill_manual(values = col_s1l[c("male", "female")], guide = "none") +
  # 3 breaks, not the default 5: each facet is ~15 mm tall, so five tick labels
  # had about 1.6 mm each and printed straight on top of one another
  scale_y_continuous(labels = umin_s1l, n.breaks = 3) +
  facet_wrap(~ contrast, ncol = 1, scales = "free_y") +
  # Shortened: ran off the panel. The d18:1 assumption is in the figure legend.
  labs(x = "SM N-acyl carbons", y = "log2 ratio", title = "SM chain length") + th_s1l

pH <- (pH1 + pH2 + pH4 + plot_layout(widths = c(1, 1, 1))) / (pH3 + pH3b + plot_layout(widths = c(3, 0.6))) +
  plot_layout(heights = c(1, 1.1))
ggsave(fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS3A_human_plasma_lipidome_comparison.pdf"),
       pH, width = SUPP$full, height = 140, units = "mm", device = cairo_pdf)


### Fig. S3 - Gonadal lipid sex bias in sorted hepatocytes (S3B) ###
#
# Added 2026-12-01. Tests directly what the bulk lipid layer can only reflect
# indirectly: whether the FCG whole-liver gonadal sex bias (Figure 1) is
# carried by hepatocytes themselves.
# Sorted cohort: wild-type mice, 5 male + 5 female; hepatocytes were
# magnetically sorted into two fractions per liver (the pericentral/periportal
# fractions of Figure S22C). Here the fractions are POOLED per mouse, so this
# panel makes no zonal statement (zonation is introduced later in the paper):
# raw areas, internal standards removed, duplicates by name -> feature with the
# highest mean QC intensity, log2, centred on each sample's median (the two
# fractions differ in loading), then the mean of the two fractions per mouse
# = one hepatocyte profile per mouse. limma ~ sex, 5 vs 5, male - female.
# Bulk lipidomics, NEGATIVE ion mode so far (run 20261106; positive mode
# pending - extend this section when it arrives).
# FCG: whole-liver limma Testes vs Ovaries (workflow 03 ttop_full_list.RData,
# as Figure 1 / S1), 1,069 lipids. Matched by molecular species (MS-DIAL
# "PC 34:1|PC 16:0_18:1" -> FCG "PC(16:0_18:1)").
# Panel: sorted-hepatocyte male - female t against the FCG gonadal t (FCG t
# beyond +/-20 drawn at +/-20); colour = FCG FDR < 0.05 (blue male-, red
# female-biased), grey otherwise. Text: Spearman rho and % same direction among
# FCG-significant lipids.
# Writes no table: Table S3c is Workflow 19's, see the note below.
# NOTE (numbers, computed): 491 sorted lipids, 243 sex-biased at FDR < 0.05;
# 375 matched to FCG; rho 0.74; of the 252 FCG-significant lipids 87% in the
# same direction; of the 151 significant in both, 96%; log2FC slope (sorted on
# FCG, through the origin) 1.00. (Per fraction, for reference: rho 0.75 / 0.71.)
# On the superseded 1,254-feature FCG matrix these were 388 matched, 258
# FCG-significant, 156 significant in both, slope 1.01, per fraction 0.76 / 0.71;
# the sorted-hepatocyte side (491, 243) is unchanged.
#
# NOT THE PUBLISHED PANEL (note added 25 December 2026). The manuscript's Figure
# S3A is drawn by assay_sorted_lipid_panel() in
# scripts/reports/cohort_panels_assay_reference.R, registered as "S3A" in
# cohort_panels_assays.R - the canonical renderer, as scripts/figures/README.md
# says. It prints "Spearman rho = 0.76 - 368 matched lipids / 87% agree in
# direction among 252 FCG BH-significant lipids", and re-running it on 25
# December reproduced that string exactly, so the committed
# results/figure_panels/FigureS3/FigureS3A.pdf is current.
#
# The 375 / rho 0.74 above are this section's own numbers and are NOT the
# published ones. Both sections now read the same 1,069-feature matrix; they
# differ in how a sorted feature is matched to an FCG one. The canonical
# renderer matches through the Workflow 49 feature ledger and the Workflow 50
# crosswalk - "which feature is which compound is Workflow 49's decision, not a
# name match". This section still does the name rewrite that the crosswalk
# replaced, which is why it matches seven more lipids and lands on a slightly
# different rho. The matrix is current here; the matching method is not.
#
# Two traps this has already sprung, both on 25 December: the superseded
# per-fraction figure on line 369 is also 0.76, which makes the published
# overall rho look like a stale per-fraction value when it is not; and the
# tracked TableS3c was still this section's pre-deduplication output, 491 rows
# of which 388 carried an FCG counterpart. That table is now Workflow 19's, cut
# from the same fit as the published panel: 460 sorted features (the ones
# Workflow 49 keeps in negative mode), 368 of them matched. Neither the panel
# nor any manuscript number ever depended on the stale copy.
# Classes as Figure 1 (ceramides, hexosylceramides, sphingomyelins, sulfatides
# and ether PCs female; PI, PE, PC male); exceptions PG (male in sorted cells,
# flat in FCG) and cardiolipins (weak).

library(limma)
library(ggplot2)
source(file.path(FCGL_FIGDIR, "fcgl_theme.R"))

dir_s3b <- "fcgl_paper/spatial_sorting_metabolomics/20261106_Lipidomics_Hepatocytes_Exp1_neg"  # old-path key; files resolved by fcgl_path()
l_s3b <- sub("\r$", "", readLines(fcgl_path(dir_s3b, "RawData/RawData_curated_raw.txt")))
x_s3b <- read.delim(text = l_s3b[-(1:4)], check.names = FALSE, quote = "")
smp_s3b <- grep("^\\d+_M\\d+_P[CP]$", names(x_s3b), value = TRUE)
qc_s3b <- grep("^QC", names(x_s3b), value = TRUE)
stopifnot(length(smp_s3b) == 20, length(qc_s3b) == 8)
x_s3b <- x_s3b[!grepl("^IS", x_s3b$`Metabolite name`), ]
x_s3b$avg_qc <- rowMeans(x_s3b[, qc_s3b])
x_s3b <- x_s3b[order(-x_s3b$avg_qc), ]
x_s3b <- x_s3b[!duplicated(x_s3b$`Metabolite name`), ]
m_s3b <- log2(as.matrix(x_s3b[, smp_s3b])); rownames(m_s3b) <- x_s3b$`Metabolite name`
stopifnot(all(is.finite(m_s3b)), nrow(m_s3b) == 491)
m_s3b <- sweep(m_s3b, 2, apply(m_s3b, 2, median))
mouse_s3b <- as.integer(sub("^\\d+_M(\\d+)_.*$", "\\1", smp_s3b))
stopifnot(all(table(mouse_s3b) == 2))
h_s3b <- sapply(1:10, function(k) rowMeans(m_s3b[, mouse_s3b == k])) # one hepatocyte profile per mouse
colnames(h_s3b) <- paste0("M", 1:10)
sex_s3b <- factor(ifelse(1:10 <= 5, "male", "female"), levels = c("female", "male")) # M1-M5 male
tt_s3b <- topTable(eBayes(lmFit(h_s3b, model.matrix(~ sex_s3b))), coef = 2, number = Inf, sort.by = "none")
cat(sprintf("sorted hepatocytes: %d lipids; sex FDR < 0.05: %d (male %d, female %d)\n", nrow(tt_s3b),
            sum(tt_s3b$adj.P.Val < 0.05), sum(tt_s3b$adj.P.Val < 0.05 & tt_s3b$logFC > 0), sum(tt_s3b$adj.P.Val < 0.05 & tt_s3b$logFC < 0)))
to_fcg_s3b <- function(v) sub("^(\\S+) (.*)$", "\\1(\\2)", ifelse(grepl("\\|", v), sub("^.*\\|", "", v), v))
res_s3b <- data.frame(lipid = rownames(h_s3b), lipid_fcg = to_fcg_s3b(rownames(h_s3b)), class = x_s3b$Ontology,
                      logFC_male_vs_female = tt_s3b$logFC, t = tt_s3b$t, P.Value = tt_s3b$P.Value, adj.P.Val = tt_s3b$adj.P.Val)
env_s3b <- new.env()
load(file.path(FCGL_REPO, "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData"),
     envir = env_s3b)
f_s3b <- env_s3b$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
rm(env_s3b)
f_s3b$lipid_fcg <- if ("ID" %in% names(f_s3b)) f_s3b$ID else rownames(f_s3b)
stopifnot(nrow(f_s3b) == 1069)
mi_s3b <- match(res_s3b$lipid_fcg, f_s3b$lipid_fcg)
res_s3b$fcg_logFC <- f_s3b$logFC[mi_s3b]; res_s3b$fcg_t <- f_s3b$t[mi_s3b]; res_s3b$fcg_adj.P.Val <- f_s3b$adj.P.Val[mi_s3b]
# This section no longer writes Table S3c (25 December 2026). It used to write the tracked
# TableS3c_sorted_hepatocyte_lipid_sex_bias.csv, so the one supplementary table belonging to the
# published Figure S3A came from the superseded name-rewrite matching above while the panel came
# from the crosswalk - and the tracked copy was still the pre-deduplication 491-row / 388-matched
# output. Workflow 19 (--cohort=assays --panels=S3A) now exports the table from the same fit it
# draws the panel from; see sorted_lipid_sex_bias_table() in
# scripts/reports/cohort_panels_assay_reference.R. Leaving the write here would silently overwrite
# the published table with the legacy matching the next time this script is run.
j_s3b <- res_s3b[!is.na(res_s3b$fcg_t) & !duplicated(res_s3b$lipid_fcg), ]
sig_s3b <- j_s3b$fcg_adj.P.Val < 0.05; both_s3b <- sig_s3b & j_s3b$adj.P.Val < 0.05
rho_s3b <- cor(j_s3b$t, j_s3b$fcg_t, method = "spearman")
agree_s3b <- 100 * mean(sign(j_s3b$t[sig_s3b]) == sign(j_s3b$fcg_t[sig_s3b]))
cat(sprintf("matched %d; rho %.2f; FCG-significant %d same direction %.0f%%; both significant %d, %.0f%%; slope %.2f\n",
            nrow(j_s3b), rho_s3b, sum(sig_s3b), agree_s3b, sum(both_s3b),
            100 * mean(sign(j_s3b$t[both_s3b]) == sign(j_s3b$fcg_t[both_s3b])),
            unname(coef(lm(j_s3b$logFC_male_vs_female ~ 0 + j_s3b$fcg_logFC)))))

## ---- plot ----
j_s3b$col <- ifelse(!sig_s3b, "ns", ifelse(j_s3b$fcg_t > 0, "male", "female"))
j_s3b <- j_s3b[order(j_s3b$col != "ns"), ]
minus_s3b <- function(v) gsub("-", "−", format(v, trim = TRUE))
p_s3b <- ggplot(j_s3b, aes(pmax(pmin(fcg_t, 20), -20), t, colour = col)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_point(size = 0.6, stroke = 0) +
  annotate("text", x = -20, y = Inf, hjust = 0, vjust = 1.2, family = "Arial", size = pt(FCG$annot_small), lineheight = 0.9,
           label = sprintf("ρ = %.2f (%d lipids)\n%.0f%% same direction\n(FCG FDR < 0.05, n = %d)", rho_s3b, nrow(j_s3b), agree_s3b, sum(sig_s3b))) +
  scale_colour_manual(values = c(ns = "grey75", male = "#4173d8", female = "#e54141"),
                      breaks = c("female", "male"), labels = c("Female-biased (FCG)", "Male-biased (FCG)"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 1.8))) +
  scale_x_continuous(labels = minus_s3b) + scale_y_continuous(labels = minus_s3b) +
  labs(x = "FCG whole liver t (gonadal male − female)", y = "Sorted hepatocytes t (male − female)") +
  fcgl_theme_supp() +
  theme(axis.text = element_text(size = FCG$axis_text, colour = "black"), axis.title = element_text(size = FCG$axis_title),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        legend.position = "bottom", legend.text = element_text(size = FCG$axis_text), legend.key.size = unit(2.5, "mm"),
        legend.margin = margin(-4, 0, 0, 0), plot.margin = margin(2, 6, 2, 2))
ggsave(fcgl_path("fcgl_paper/supp_figures/.build/panels/FigS3B_sorted_hepatocyte_lipid_sex_bias.pdf"),
       p_s3b, width = SUPP$half, height = 68, units = "mm", device = cairo_pdf)


### Fig. S3 - Assemble full figure (supp_figures/FigureS3.pdf) ###

# Places the panels saved above onto one A4 page with panel letters, for
# polishing in Illustrator. Re-run after changing any panel in this file.
system(paste("python3", shQuote(file.path(FCGL_FIGDIR, "assemble", "assemble_supp_figures.py")), "S3"))
