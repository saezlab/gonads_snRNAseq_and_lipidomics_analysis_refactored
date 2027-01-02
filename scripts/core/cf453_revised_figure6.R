# Saved-table validation and display data for the revised manuscript Figure 6.
source("scripts/core/lipid_classes.R")
cf6_revised_contexts <- c("female_PC", "female_PP", "male_PC", "male_PP")
cf6_revised_q <- 0.05

cf6_revised_require_columns <- function(data, fields, label) {
  missing <- setdiff(fields, names(data))
  if (length(missing)) stop(label, " is missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
}

cf6_revised_bh_matches <- function(p, q) {
  all(is.finite(p) & p >= 0 & p <= 1) && all(is.finite(q) & q >= 0 & q <= 1) &&
    isTRUE(all.equal(stats::p.adjust(p, method = "BH"), q, tolerance = 1e-12))
}

cf6_revised_lipids <- function(tests) {
  data <- cf453_manuscript_lipid_contrasts(tests)
  p <- data$interaction_p
  q <- data$interaction_BH_q
  if (!cf6_revised_bh_matches(p, q) || anyNA(data$lipid_class) || anyNA(data$lipid_label)) {
    stop("Figure 6E requires the complete Workflow 15 lipid interaction BH family.", call. = FALSE)
  }
  data$larger_diet_effect <- "other"
  data$larger_diet_effect[q <= cf6_revised_q & data$diet_sex_male_minus_female > 0] <- "male"
  data$larger_diet_effect[q <= cf6_revised_q & data$diet_sex_male_minus_female < 0] <- "female"
  data$minus_log10_q <- -log10(pmax(q, .Machine$double.xmin))
  data$labelled <- FALSE
  for (sex in c("female", "male")) {
    rows <- which(data$larger_diet_effect == sex)
    # The top three by q retain the saved row order at a tied cutoff.
    data$labelled[head(rows[order(q[rows])], 3L)] <- TRUE
  }
  data
}

cf6_revised_anchors <- function(data) {
  coordinates <- c("x_SD", "y_SD", "x_WD", "y_WD", "x_start", "y_start", "x_end", "y_end")
  keys <- c("anchor_diet", "context", "gene")
  cf6_revised_require_columns(data, c(keys, coordinates, "threeway_q"), "Workflow 16 anchor table")
  sd <- data$anchor_diet == "SD"
  if (nrow(data) == 0L || anyNA(data[keys]) || anyDuplicated(data[keys]) ||
      any(!data$anchor_diet %in% c("SD", "WD")) || any(!data$context %in% cf6_revised_contexts) ||
      !all(is.finite(as.matrix(data[coordinates]))) ||
      !all(is.finite(data$threeway_q) & data$threeway_q >= 0 & data$threeway_q <= 1) ||
      !all(data$x_start == ifelse(sd, data$x_SD, data$x_WD)) ||
      !all(data$y_start == ifelse(sd, data$y_SD, data$y_WD)) ||
      !all(data$x_end == ifelse(sd, data$x_WD, data$x_SD)) ||
      !all(data$y_end == ifelse(sd, data$y_WD, data$y_SD))) {
    stop("Figure S20C requires unique anchors and trajectories oriented from the selection diet.", call. = FALSE)
  }
  data$labelled <- data$threeway_q <= cf6_revised_q
  data$arrow_style <- ifelse(data$labelled, "solid", "dashed")
  data
}

cf6_revised_classes <- function(data, class_order, lipids, programmes) {
  keys <- c("context", "lipid_class")
  cf6_revised_require_columns(data, c(keys, "n_lipids", "n_genes", "delta_percentage_points",
    "bootstrap_low", "bootstrap_high"), "Workflow 16 class table")
  cf6_revised_require_columns(class_order, "lipid_class", "Workflow 03 class-order table")
  n_lipids <- table(lipids$lipid_class)
  n_genes <- table(factor(programmes$context, levels = cf6_revised_contexts))
  if (anyNA(data[keys]) || anyDuplicated(data[keys]) ||
      nrow(data) != length(n_genes) * length(n_lipids) ||
      !isTRUE(all(data$n_genes == n_genes[data$context] & data$n_lipids == n_lipids[data$lipid_class])) ||
      !all(is.finite(data$delta_percentage_points))) {
    stop("old Figure 6L class estimates must cover the same lipid and anchor programmes as Figures 6E and S20C.",
         call. = FALSE)
  }
  # Figure 1 class order, classes with at least lipid_class_min_species species (scripts/core/lipid_classes.R).
  class_sequence <- class_order$lipid_class
  class_sequence <- class_sequence[class_sequence %in% names(n_lipids)[n_lipids >= lipid_class_min_species]]
  if (length(class_sequence) < 2L || anyNA(class_sequence) || anyDuplicated(class_sequence) ||
      any(!class_sequence %in% data$lipid_class)) {
    stop("old Figure 6L needs a unique display order of classes present in the saved estimates.", call. = FALSE)
  }
  # Ordering only affects the display. Keep the estimates and intervals for all classes.
  data$display_order <- match(data$lipid_class, class_sequence)
  data$display_block <- ifelse(data$display_order <= ceiling(length(class_sequence) / 2), 1L, 2L)
  delta <- data$delta_percentage_points
  rounded <- round(delta)
  data$display_label <- ifelse(is.na(data$display_order), NA_character_,
    ifelse(rounded == 0, "0", sub("-", "\u2212", sprintf("%+.0f", rounded))))
  data$display_shading_magnitude <- ifelse(is.na(data$display_order), NA_real_, pmin(abs(delta), 25))
  data$bootstrap_includes_zero <- data$bootstrap_low <= 0 & data$bootstrap_high >= 0
  data
}

cf6_revised_network <- function(network, full, lipids, programmes) {
  keys <- c("context", "gene", "lipid")
  statistics <- c("r_SD", "r_WD", "p_SD", "p_WD", "q_SD", "q_WD")
  cf6_revised_require_columns(full, c(keys, statistics), "Full Workflow 16 edge ledger")
  cf6_revised_require_columns(network, c(keys, statistics, "row_type", "n_edges", "display_rank",
    "plot_direction", "lipid_label"), "Workflow 16 selected network table")
  programme_key <- paste(programmes$context, programmes$gene, sep = "\t")
  # Unique keys within the expected Cartesian product and the expected row count prove full coverage.
  if (anyNA(full[keys]) || anyDuplicated(full[keys]) || nrow(full) != nrow(programmes) * nrow(lipids) ||
      any(!paste(full$context, full$gene, sep = "\t") %in% programme_key) ||
      any(!full$lipid %in% lipids$lipid)) {
    stop("The full Workflow 16 edge ledger must contain every anchor context/gene and lipid pair. Supply tables/edges.csv.",
         call. = FALSE)
  }
  p <- c(full$p_SD, full$p_WD)
  q <- c(full$q_SD, full$q_WD)
  r <- c(full$r_SD, full$r_WD)
  if (!all(is.finite(r) & abs(r) <= 1) || !cf6_revised_bh_matches(p, q)) {
    stop("The full edge ledger must contain Pearson r and the pooled SD and WD correlation BH family.",
         call. = FALSE)
  }

  edge_rows <- which(network$row_type == "selected_edge")
  data <- network[edge_rows, ]
  representatives <- subset(network, row_type == "context_representative")
  nr <- table(factor(data$context, levels = cf6_revised_contexts))
  selected_gene <- representatives$gene[match(data$context, representatives$context)]
  if (!setequal(representatives$context, cf6_revised_contexts) || anyDuplicated(representatives$context) ||
      !isTRUE(all(representatives$n_edges == nr[representatives$context])) ||
      !all(network$row_type %in% c("selected_edge", "context_representative")) ||
      anyNA(data[keys]) || anyDuplicated(data[keys]) || any(!data$context %in% cf6_revised_contexts) ||
      anyNA(data$lipid_label) || !isTRUE(all(data$gene == selected_gene)) ||
      any(!data$display_rank %in% seq_len(6L)) || anyDuplicated(data[c("context", "display_rank")])) {
    stop("old Figure 6M requires one representative per context and up to six distinct saved partners.", call. = FALSE)
  }
  full_key <- paste(full$context, full$gene, full$lipid, sep = "\t")
  rows <- match(paste(data$context, data$gene, data$lipid, sep = "\t"), full_key)
  strength_change <- abs(data$r_WD) - abs(data$r_SD)
  if (length(edge_rows) && (anyNA(rows) || !isTRUE(all.equal(data[statistics], full[rows, statistics],
        tolerance = 1e-12, check.attributes = FALSE)) ||
      !all(data$lipid_label == lipids$lipid_label[match(data$lipid, lipids$lipid)]) ||
      !isTRUE(all(strength_change != 0 & data$plot_direction == ifelse(strength_change > 0, "gained", "lost"))))) {
    stop("The selected old Figure 6M edges or their saved statistics differ from the full Workflow 16 ledger.",
         call. = FALSE)
  }
  data <- data[order(data$context, data$plot_direction, data$display_rank), ]
  # The revised boxes fill row-first, with gains before losses within each context.
  network$display_slot <- NA_integer_
  network$display_slot[match(row.names(data), row.names(network))] <-
    as.integer(stats::ave(seq_len(nrow(data)), data$context, FUN = seq_along))
  network$display_r <- NA_character_
  format_r <- function(x) sub("-", "\u2212", sprintf("%+.2f", x))
  if (length(edge_rows)) {
    network$display_r[edge_rows] <- paste(format_r(network$r_SD[edge_rows]), "\u2192",
                                          format_r(network$r_WD[edge_rows]))
  }
  list(source = network, pairs = nrow(full), tests = length(q), discoveries = sum(q <= cf6_revised_q))
}

# Figure 6D: the gene counterpart of Figure 6E, the diet x sex interaction averaged over the two zones, (DS_PC + DS_PP) / 2
# of Table S33. Positive: the WD-minus-SD change is more positive in males. The saved effect is a natural log, drawn
# as log2. The BH family of the saved q is shared by the three primary contrasts (diet x sex, diet x zone, diet x sex
# x zone) of the 18,680 genes, 56,040 tests.
cf6_revised_gene_interactions <- function(genes, definitions) {
  d <- genes[genes$contrast == "diet_sex", ]; definition <- definitions[definitions$contrast == "diet_sex", ]
  if (nrow(d) != 18680L || anyDuplicated(d$gene) || nrow(genes) != 3L * nrow(d) || any(genes$bh_family != "primary_direct_diet") ||
      nrow(definition) != 1L || definition$genes_tested != nrow(d) || any(!is.finite(d$effect_natural_log)) || any(!is.finite(d$q))) {
    stop("Figure 6D requires the complete Workflow 15 gene interaction BH family.", call. = FALSE)
  }
  out <- data.frame(gene = d$gene, diet_sex_male_minus_female_log2 = d$effect_natural_log / log(2), q = d$q,
    minus_log10_q = -log10(pmax(d$q, .Machine$double.xmin)))
  out$larger_diet_effect <- ifelse(out$q > cf6_revised_q, "other", ifelse(out$diet_sex_male_minus_female_log2 > 0, "male", "female"))
  if (sum(out$larger_diet_effect != "other") != definition$genes_at_bh_q_at_most_0.05) {
    stop("The significant genes of Figure 6D differ from the count in the contrast definitions of Table S33.", call. = FALSE)
  }
  out$labelled <- FALSE   # the three smallest q on each side, as in Figure 6E
  for (side in c("female", "male")) { i <- which(out$larger_diet_effect == side); out$labelled[utils::head(i[order(out$q[i])], 3L)] <- TRUE }
  out
}
