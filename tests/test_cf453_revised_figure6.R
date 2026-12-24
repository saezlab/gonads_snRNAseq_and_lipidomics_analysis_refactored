# Check the shipped December panel inputs and optionally a full Workflow 16 ledger.
source("scripts/reports/cf453_revised_figure6.R")
read_csv <- function(path) utils::read.csv(path, na.strings = c("", "NA"))
expect_error <- function(expr, message) {
  error <- tryCatch({ force(expr); NULL }, error = conditionMessage)
  stopifnot(is.character(error), grepl(message, error, fixed = TRUE))
}

paths <- cf6_revised_input_paths()
lipid_tests <- read_csv(paths[["lipids"]])
b <- cf6_revised_lipids(lipid_tests)
# 966 Workflow 49 lipids since 22 Dec 2026 (before: 1129, 39 female, 228 male; SM(40:1;O2) and PE(40:1) were labelled
# where PI(17:0_20:3) and SM(38:1;O2(FA 18:0)) now are). Ids are Workflow 49 rows.
stopifnot(nrow(b) == 966L, sum(b$larger_diet_effect == "female") == 28L,
  sum(b$larger_diet_effect == "male") == 221L,
  setequal(b$lipid_label[b$labelled], c("CoQ8", "PC(20:0_20:4)", "PE(17:0_20:3)", "PE(18:0_22:1)", "PI(17:0_20:3)",
    "SM(38:1;O2(FA 18:0))")))
bad <- lipid_tests
bad$q[which(bad$contrast == "sex_diet")[1L]] <- .001
expect_error(cf6_revised_lipids(bad), "complete Workflow 15 lipid interaction BH family")

anchors <- read_csv(paths[["anchors"]])
c <- cf6_revised_anchors(anchors)
programmes <- unique(c[c("context", "gene")])
stopifnot(nrow(c) == 40L, length(unique(c$gene)) == 35L,
  identical(unname(table(c$anchor_diet))[1L], 20L),
  setequal(c$gene[c$labelled], c("Bmper", "Cyp17a1", "Tafa2", "Dpy19l3", "Sult1e1", "Slc4a10",
    "Clic5", "Meg3", "Cyp3a11", "Osbpl3")),
  all(c$arrow_style[c$threeway_q <= .05] == "solid"), all(c$arrow_style[c$threeway_q > .05] == "dashed"))
# 6H draws and names every tracked gene once; bold type marks exactly the genes with a direct three-way q <= 0.05.
tracked <- cf6_revised_genes(c)
stopifnot(nrow(tracked) == 35L, !anyDuplicated(tracked$column), sum(tracked$labelled) == 10L)
plot_h <- cf6_revised_plot_c(c)
invisible(ggplot2::ggplotGrob(plot_h))
names_h <- plot_h$scales$get_scales("x")$labels
bold_h <- grepl("***", names_h, fixed = TRUE)
stopifnot(length(names_h) == 35L, identical(gsub("<[^>]*>|\\*", "", names_h), tracked$gene),
  identical(bold_h, tracked$labelled), all(tracked$labelled == (tracked$threeway_q <= .05)))
# No axis title of Figure 6 is bold (James, 24 December 2026).
stopifnot(!grepl("**", c(plot_h$labels$y, cf6_revised_plot_b(b)$labels$x), fixed = TRUE))
bad <- anchors
i <- which(bad$anchor_diet == "WD")[1L]
bad$x_start[i] <- bad$x_SD[i]
expect_error(cf6_revised_anchors(bad), "oriented from the selection diet")

class_table <- read_csv(paths[["classes"]])
class_order <- read_csv(paths[["class-order"]])
d <- cf6_revised_classes(class_table, class_order, b, programmes)
visible <- subset(d, !is.na(display_order))
# Harmonised classes (scripts/core/lipid_classes.R): FAHFA species are in FA; classes need five species to be shown.
fa <- subset(visible, lipid_class == "FA" & context == "male_PP")
stopifnot(nrow(d) == 108L, all(d$bootstrap_includes_zero), nrow(visible) == 72L,
  identical(d$delta_percentage_points, class_table$delta_percentage_points),
  !any(c("FAHFA", "CoQ8", "CoQ9", "CoQ10") %in% d$lipid_class),
  nrow(fa) == 1L, fa$display_label == "\u22128",
  !any(c("LPG", "LPI", "CoQ") %in% visible$lipid_class))

network <- read_csv(paths[["network"]])
expect_error(cf6_revised_network(network, subset(network, row_type == "selected_edge"), b, programmes),
  "must contain every anchor context/gene and lipid pair")
args <- commandArgs(TRUE)
stopifnot(length(args) <= 1L)
if (length(args)) {
  full <- read_csv(args[[1L]])
  e <- cf6_revised_network(network, full, b, programmes)
  edges <- subset(e$source, row_type == "selected_edge")
  reps <- subset(e$source, row_type == "context_representative")
  # 35 genes x 966 lipids since the 22 Dec 2026 deduplication (before: 39,515 pairs, 79,030 tests)
  stopifnot(e$pairs == 33810L, e$tests == 67620L, e$discoveries == 0L, nrow(edges) == 24L,
    all(reps$n_edges == 6L), setequal(reps$gene, c("Fmo3", "Cyp3a41a", "Col27a1", "Osbpl3")),
    all((abs(edges$r_WD) > abs(edges$r_SD)) == (edges$plot_direction == "gained")))
  bad <- network
  bad$r_SD[which(bad$row_type == "selected_edge")[1L]] <- .25
  expect_error(cf6_revised_network(bad, full, b, programmes), "differ from the full Workflow 16 ledger")
  bad <- full
  bad$q_WD[1L] <- 0
  expect_error(cf6_revised_network(network, bad, b, programmes), "pooled SD and WD correlation BH family")

  # Empty display bins keep the complete underlying tests.
  empty <- subset(network, row_type == "context_representative")
  empty$n_edges <- 0L
  empty$gene <- NA_character_
  no_examples <- cf6_revised_network(empty, full, b, programmes)
  stopifnot(no_examples$tests == e$tests, all(is.na(no_examples$source$display_slot)))
  invisible(ggplot2::ggplotGrob(cf6_revised_plot_e(no_examples$source)))
}
cat("Revised Figure 6 panel checks passed.\n")
