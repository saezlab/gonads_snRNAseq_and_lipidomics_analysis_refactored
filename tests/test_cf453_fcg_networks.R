# Figures S19H to S19P: the committed tables follow the written rules, and the panel script draws them.
source("scripts/reports/cf453_fcg_networks.R")
read <- function(name) utils::read.csv(file.path(CFN_ROOT, "tables", paste0(name, ".csv")), na.strings = "NA")

# S19H to S19J: the 111 genes of Figure 6F on each diet, in the zone they were selected for.
zonation <- read("zonation_t_by_diet"); selected <- utils::read.csv(CFN_SELECTED)
for (diet in c("SD", "WD")) {
  z <- zonation[zonation$diet == diet, ]; z <- z[match(selected$gene, z$gene), ]
  own <- ifelse(startsWith(z$context, "O"), z$t_zonation_female, z$t_zonation_male)
  other <- ifelse(startsWith(z$context, "O"), z$t_zonation_male, z$t_zonation_female)
  stopifnot(sum(zonation$diet == diet) == 20123L, nrow(z) == 111L, identical(z$context, selected$context),
    all((own > 0) == endsWith(z$context, "PP")), sum(abs(other) >= 1) == c(SD = 18L, WD = 19L)[[diet]])
}

# S19K to S19P: links, states and counts, recomputed from r.
pairs <- read("network_pairs"); summary <- read("network_summary"); change <- read("network_change_between_diets")
stopifnot(identical(c(table(pairs$network[pairs$link])), c(`Figure 3C` = 25L, `Figure 5D` = 24L)))
for (i in seq_len(nrow(summary))) {
  s <- summary[i, ]; p <- pairs[pairs$network == s$network, ]; r <- p[[paste0("r_", s$diet)]]; state <- p[[paste0("state_", s$diet)]]
  fcg <- if (s$network == "Figure 3C") CFN_R_3C[["FCG"]] else CFN_R_5D
  stopifnot(identical(state, cfn_state(p$link, r, p$r_FCG, s$cutoff, fcg)), sum(p$link & !is.na(r)) == s$measured,
    sum(state == "kept") == s$kept, sum(state == "sign reversed") == s$sign_reversed, sum(state == "lost") == s$lost, sum(state == "gained") == s$gained)
}
z <- (atanh(change$r_WD) - atanh(change$r_SD)) / sqrt(2 / (change$mice - 3))
stopifnot(all(abs(2 * stats::pnorm(-abs(z)) - change$p) < 1e-8), min(change$q) > .05,
  all(abs(change$q - stats::ave(change$p, change$network, FUN = function(p) stats::p.adjust(p, "BH"))) < 1e-12))

out <- file.path(tempfile("figure_s19_"), "panels")
system2("Rscript", c("scripts/reports/cf453_fcg_networks_panels.R", paste0("--output=", out)), stdout = FALSE, stderr = FALSE)
stopifnot(all(file.exists(file.path(out, sprintf("FigureS19%s.pdf", LETTERS[8:16])))))
cat("Figures S19H to S19P: zonation, links, states and drawing passed.\n")
