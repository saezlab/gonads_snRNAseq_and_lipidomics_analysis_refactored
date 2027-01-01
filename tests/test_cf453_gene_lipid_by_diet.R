# Figures 6F to 6I: the committed tables follow the written rules, and the panel script draws them.
source("scripts/reports/cf453_gene_lipid_by_diet.R")
read <- function(name) utils::read.csv(file.path(GLD_ROOT, "tables", paste0(name, ".csv")), na.strings = "NA")

# 6F: |t of the interaction| > 4.4 and |t| < 1 in the other sex.
all_genes <- read("zonation_t_all_genes"); selected <- read("selected_genes")
stopifnot(nrow(all_genes) == 20123L, nrow(selected) == 111L,
  identical(c(table(factor(selected$context, c("OPC", "OPP", "TPC", "TPP")))), c(OPC = 13L, OPP = 13L, TPC = 51L, TPP = 34L)),
  all(abs(selected$t_interaction) > 4.4),
  all(abs(ifelse(startsWith(selected$context, "O"), selected$t_zonation_male, selected$t_zonation_female)) < 1),
  setequal(selected$gene, all_genes$gene[nzchar(all_genes$context)]))

# 6G: the axis is cropped at 0.65 and no class differs between the diets.
classes <- read("lipid_class_associations"); order <- read("lipid_class_order")
shown <- classes[classes$class %in% order$class[order$shown], ]
stopifnot(sum(order$shown) == 16L, max(shown$associated) < .65, min(shown$lipids) >= 5L, min(classes$q, na.rm = TRUE) > .9)

# 6H and 6I: stable links meet the rule on both diets, and Fisher's z is recomputed.
links <- read("network_links"); change <- read("network_link_change_between_diets")
stable <- links[links$stable, ]
stopifnot(nrow(links) == 48L, nrow(stable) == 40L, all(pmin(abs(stable$r), abs(stable$r_other_diet)) >= GLD_R_LINK),
  all(sign(stable$r) == sign(stable$r_other_diet)), all(abs(links$r) >= GLD_R_LINK), nrow(change) == 20L)
z <- (atanh(change$r_WD) - atanh(change$r_SD)) / sqrt(2 / (7 - 3))
stopifnot(all(abs(2 * stats::pnorm(-abs(z)) - change$p) < 1e-8), min(change$p) > .2)

out <- file.path(tempfile("figure6_"), "panels")
system2("Rscript", c("scripts/reports/cf453_gene_lipid_by_diet_panels.R", paste0("--output=", out)), stdout = FALSE, stderr = FALSE)
stopifnot(all(file.exists(file.path(out, sprintf("Figure6%s.pdf", c("F", "G", "H", "I"))))))
cat("Figures 6F to 6I: selection, classes, links and drawing passed.\n")
