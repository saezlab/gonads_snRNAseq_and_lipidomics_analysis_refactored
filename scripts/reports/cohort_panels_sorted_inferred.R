# Figure S16E (right) and the letter's sorted-fraction test of the Figure 6
# zone associations: does the zone a lipid is ASSOCIATED with through its
# sex-polarised partner gene (Figure 6B-C, Table S28) match the zone in which
# the lipid is MEASURED in the magnetically sorted PC and PP fractions?
#
# Sorted lipidome: both ion modes of the TIC-normalised curated export, cleaned
# as the FCG and GDX lipid inputs were (internal standards and isotope-labelled
# features dropped; one row per lipid, highest pooled-QC mean (Workflow 49);
# repository-excluded classes and acyl-sphingolipids dropped; names mapped with
# the FCG crosswalk, Workflow 50).
# Measured zone per sex: mean over five mice of log2 PC - log2 PP (> 0 = PC).
# Inferred zone: the zone of the gene's class (TPC/TPP male, OPC/OPP female).
# A gene agrees when more than half of its matched partner lipids are measured
# in its own zone. Null: the measured values are permuted across the matched
# lipids within each sex (10,000 times), keeping every gene's partner count.
SORTED_EXCLUDED_CLASSES <- c("BA", "DGGA", "HBMP", "LPE-N", "NATau", "PEtOH", "PMeOH", "SL", "CAR", "SPB", "VAE")
SORTED_EXCLUDED_ONTOLOGY <- c("ASM", "Cer_EOS", "Cer_EODS")
SORTED_LIPID_EXPERIMENT <- "sorted_hepatocytes_exp1_20261106"
if (!exists("lipid_crosswalk_names", mode = "function")) source("scripts/core/lipid_crosswalk.R")
SORTED_INFERRED_PERMUTATIONS <- 10000L
SORTED_INFERRED_SEED <- 20261205L
SORTED_ZONE_MIN <- 0.05

sorted_canonical_lipid <- function(x) {
  label <- trimws(sub("^.*\\|", "", trimws(x)))
  sub("^([^\\s()]+)\\s+(.+)$", "\\1(\\2)", label, perl = TRUE)
}

sorted_clean_lipidome <- function(path) {
  modes <- lapply(c(neg = "neg", pos = "pos"), function(mode) {
    lines <- sub("\r$", "", assay_sorted_fraction_lines(path, mode, "Normalized_TIC/Normalized-TIC_curated_TIC.txt"))
    classes <- strsplit(lines[1L], "\t", fixed = TRUE)[[1L]]
    data <- utils::read.delim(text = lines[-seq_len(4L)], check.names = FALSE, quote = "", colClasses = "character")
    samples <- grep("^[0-9]+_M[0-9]+_P[CP]$", names(data), value = TRUE)
    qc <- grep("^QC[0-9]+$", names(data), value = TRUE)
    stopifnot(length(samples) == 20L, length(qc) == 8L)
    mouse <- as.integer(sub("^[0-9]+_M([0-9]+)_.*$", "\\1", samples))
    expected <- paste0(ifelse(mouse >= 6L, "female", "male"), ifelse(endsWith(samples, "PC"), "_pericentral", "_periportal"))
    stopifnot(identical(classes[match(samples, names(data))], expected))
    values <- vapply(c(samples, qc), function(column) as.numeric(data[[column]]), numeric(nrow(data)))
    data.frame(name = data[["Metabolite name"]], alignment_id = data[["Alignment ID"]], ontology = data$Ontology, ion_mode = mode,
      avg_qc = rowMeans(values[, qc, drop = FALSE]), values[, samples, drop = FALSE], check.names = FALSE)
  })
  stopifnot(identical(names(modes$neg)[-(1:5)], names(modes$pos)[-(1:5)]))
  all <- rbind(modes$neg, modes$pos)
  samples <- names(all)[-(1:5)]
  all$canonical <- sorted_canonical_lipid(all$name)
  all$class <- sub("\\(.*$", "", all$canonical)
  # 22 Dec 2026: one row per lipid from Workflow 49 (same name, or same formula and retention time)
  # and the FCG name from Workflow 50 when it is the same peak. Before, only names were compared.
  root <- file.path("data/metabolomics", SORTED_LIPID_EXPERIMENT)
  ledger <- utils::read.csv(file.path(root, paste0(SORTED_LIPID_EXPERIMENT, "_feature_ledger.csv")), check.names = FALSE,
    colClasses = "character")
  at <- match(paste(all$ion_mode, all$alignment_id), paste(ledger$ion_mode, ledger$alignment_id))
  stopifnot(nrow(ledger) == nrow(all), !anyNA(at), !anyDuplicated(at), identical(ledger$metabolite_name[at], all$name))
  all$fate <- ledger$fate[at]
  is_kept <- all$fate == "kept"
  all$canonical[is_kept] <- lipid_crosswalk_names(SORTED_LIPID_EXPERIMENT, ledger$reported_as[at][is_kept])
  all$class <- sub("\\(.*$", "", all$canonical)
  all$fate[is_kept & all$class %in% SORTED_EXCLUDED_CLASSES] <- "excluded_class"
  all$fate[all$fate == "kept" & all$ontology %in% SORTED_EXCLUDED_ONTOLOGY] <- "excluded_acyl_sphingolipid"
  kept <- all[all$fate == "kept", ]
  stopifnot(!anyDuplicated(kept$canonical))
  logged <- log2(pmax(as.matrix(kept[samples]), 1e-12))
  mouse <- as.integer(sub("^[0-9]+_M([0-9]+)_.*$", "\\1", samples))
  zone <- sub("^.*_(P[CP])$", "\\1", samples)
  zonation <- data.frame(lipid = kept$canonical, name = kept$name, ion_mode = kept$ion_mode)
  for (sex in c("male", "female")) {
    mice <- if (sex == "male") 1:5 else 6:10
    delta <- vapply(mice, function(m) logged[, samples[mouse == m & zone == "PC"]] - logged[, samples[mouse == m & zone == "PP"]],
      numeric(nrow(logged)))
    mean_delta <- rowMeans(delta)
    sd_delta <- apply(delta, 1L, stats::sd)
    t <- ifelse(sd_delta > 0, mean_delta / (sd_delta / sqrt(length(mice))), 0)
    zonation[[paste0("log2_PC_PP_", sex)]] <- mean_delta
    zonation[[paste0("p_", sex)]] <- 2 * stats::pt(abs(t), length(mice) - 1L, lower.tail = FALSE)
  }
  list(zonation = zonation, ledger = all[c("name", "canonical", "ion_mode", "ontology", "avg_qc", "fate")])
}

sorted_inferred_zone_agreement <- function(path) {
  root <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions"
  edges <- utils::read.csv(file.path(root, "supplementary_tables/TableS14_current_thresholded_zonal_network.csv"), check.names = FALSE)
  edges <- edges[edges$edge_type == "gene_lipid", ]
  genes <- utils::read.csv(file.path(root, "supplementary_tables/TableS13_selected_zonation_genes.csv"))
  stopifnot(length(unique(genes$gene)) > 1L, length(unique(edges$node2)) > 1L)  # 173 / 580 before the 22 Dec 2026 lipid re-run
  cleaned <- sorted_clean_lipidome(path)
  measured <- cleaned$zonation
  edges$sex <- ifelse(startsWith(edges$category, "T"), "male", "female")
  edges$zone <- substr(edges$category, 2L, 3L)
  matched <- edges[edges$node2 %in% measured$lipid, ]
  value <- function(lipid, sex, what) measured[[paste0(what, "_", sex)]][match(lipid, measured$lipid)]
  matched$sorted_log2_PC_PP <- mapply(value, matched$node2, matched$sex, MoreArgs = list(what = "log2_PC_PP"))
  matched$sorted_p <- mapply(value, matched$node2, matched$sex, MoreArgs = list(what = "p"))
  matched$expected_signed <- ifelse(matched$correlation > 0, matched$zone, ifelse(matched$zone == "PC", "PP", "PC"))
  matched$supported <- abs(matched$sorted_log2_PC_PP) > SORTED_ZONE_MIN & matched$sorted_p < .05
  lipids <- unique(matched$node2)
  pool <- lapply(c(male = "male", female = "female"), function(sex) value(lipids, sex, "log2_PC_PP"))
  agreement <- function(edges, values, signed) {
    expected <- if (signed) edges$expected_signed else edges$zone
    ifelse(values > 0, "PC", "PP") == expected
  }
  observed_values <- function(edges) edges$sorted_log2_PC_PP
  set.seed(SORTED_INFERRED_SEED)
  permutations <- lapply(seq_len(SORTED_INFERRED_PERMUTATIONS), function(i) lapply(pool, sample))
  categories <- c("TPC", "TPP", "OPC", "OPP")
  summarise <- function(label, edges, signed) {
    statistic <- function(agree) {
      gene <- tapply(agree, edges$node1, mean)
      gene_category <- edges$category[match(names(gene), edges$node1)]
      c(gene = mean(gene > .5), edge = mean(agree),
        stats::setNames(vapply(categories, function(k) mean(gene[gene_category == k] > .5), numeric(1L)), paste0("gene_", categories)))
    }
    observed <- statistic(agreement(edges, observed_values(edges), signed))
    index <- match(edges$node2, lipids)
    null <- vapply(permutations, function(p) {
      values <- ifelse(edges$sex == "male", p$male[index], p$female[index])
      statistic(agreement(edges, values, signed))
    }, numeric(length(observed)))
    gene_agree <- tapply(agreement(edges, observed_values(edges), signed), edges$node1, mean)
    n <- c(gene = length(gene_agree), edge = nrow(edges),
      stats::setNames(vapply(categories, function(k) sum(edges$category[match(names(gene_agree), edges$node1)] == k), numeric(1L)),
        paste0("gene_", categories)))
    dplyr::bind_rows(lapply(names(observed), function(s) {
      x <- null[s, ]
      data.frame(comparison = label, level = s, n = n[[s]], n_agree = round(observed[[s]] * n[[s]]),
        pct_agree = 100 * observed[[s]], null_mean_pct = 100 * mean(x),
        null_lo_pct = 100 * stats::quantile(x, .025, names = FALSE), null_hi_pct = 100 * stats::quantile(x, .975, names = FALSE),
        perm_p = (sum(abs(x - mean(x)) >= abs(observed[[s]] - mean(x)) - 1e-12) + 1) / (length(x) + 1))
    }))
  }
  summary <- dplyr::bind_rows(
    summarise("unsigned, all matched partners (primary)", matched, FALSE),
    summarise("signed (negative r -> opposite zone)", matched, TRUE),
    summarise("unsigned, partners with supported measured zonation", matched[matched$supported, ], FALSE))
  matched$agree <- agreement(matched, matched$sorted_log2_PC_PP, FALSE)
  matched$agree_signed <- agreement(matched, matched$sorted_log2_PC_PP, TRUE)
  per_gene <- dplyr::summarise(dplyr::group_by(matched, gene = node1, category, sex, zone),
    n_partners = dplyr::n(), n_agree = sum(agree), frac_agree = mean(agree), gene_agrees = mean(agree) > .5,
    n_agree_signed = sum(agree_signed), .groups = "drop")
  binary <- utils::read.csv(file.path(root, "fcg05/lipid_category_binary_matrix.csv"), check.names = FALSE)
  per_lipid <- dplyr::bind_rows(lapply(list(c("male", "TPC", "TPP"), c("female", "OPC", "OPP")), function(x) {
    one <- binary[(binary[[x[2]]] + binary[[x[3]]]) == 1L & binary$lipid %in% measured$lipid, ]
    inferred <- ifelse(one[[x[2]]] == 1L, "PC", "PP")
    m <- value(one$lipid, x[1], "log2_PC_PP")
    data.frame(sex = x[1], lipid = one$lipid, inferred_zone = inferred, sorted_log2_PC_PP = m,
      sorted_p = value(one$lipid, x[1], "p"), agree = ifelse(m > 0, "PC", "PP") == inferred)
  }))
  lipid_summary <- dplyr::bind_rows(lapply(c("male", "female"), function(s) {
    d <- per_lipid[per_lipid$sex == s, ]
    rate <- mean(d$sorted_log2_PC_PP > 0)
    data.frame(comparison = paste("lipid,", s), level = "lipid", n = nrow(d), n_agree = sum(d$agree),
      pct_agree = 100 * mean(d$agree), null_mean_pct = 100 * mean(ifelse(d$inferred_zone == "PC", rate, 1 - rate)),
      null_lo_pct = NA_real_, null_hi_pct = NA_real_, perm_p = NA_real_)
  }))
  summary <- rbind(summary, lipid_summary)
  primary <- summary[summary$comparison == "unsigned, all matched partners (primary)" & startsWith(summary$level, "gene"), ]
  message(sprintf("S16E inferred vs sorted zone: %d of %d genes agree (%.1f%%; null %.1f%%, p = %.3g); %d of %d Figure 6 lipids matched",
    primary$n_agree[1], primary$n[1], primary$pct_agree[1], primary$null_mean_pct[1], primary$perm_p[1], length(unique(matched$node2)), length(unique(edges$node2))))
  list(summary = summary, per_gene = as.data.frame(per_gene),
    per_edge = matched[c("node1", "node2", "category", "sex", "zone", "correlation", "sorted_log2_PC_PP", "sorted_p",
      "supported", "agree", "agree_signed")],
    per_lipid = per_lipid, sorted_zonation = measured, ledger = cleaned$ledger)
}

sorted_inferred_zone_plot <- function(result) {
  primary <- result$summary[result$summary$comparison == "unsigned, all matched partners (primary)" &
    startsWith(result$summary$level, "gene"), ]
  primary$group <- factor(ifelse(primary$level == "gene", "All", sub("^gene_", "", primary$level)),
    levels = c("All", "OPC", "OPP", "TPC", "TPP"))
  # Two lines, not one: the five counts sit over five categories, and on the narrower S16E of
  # 28 December 2026 a one-line "37/107" is wider than the category it names, so neighbouring
  # labels ran into each other ("37/1072/10"). Stacked, each label is at most three glyphs wide.
  primary$label <- sprintf("%d/\n%d", primary$n_agree, primary$n)
  colours <- c(All = "black", ZONATION_GONAD_COLORS[c("OPC", "OPP", "TPC", "TPP")])
  ggplot2::ggplot(primary, ggplot2::aes(group, pct_agree, colour = group)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = null_lo_pct, ymax = null_hi_pct), colour = "grey70", width = 0, linewidth = 2.2) +
    ggplot2::geom_point(ggplot2::aes(y = null_mean_pct), shape = 95, size = 4, colour = "grey45") +
    ggplot2::geom_point(size = 1.8) +
    ggplot2::geom_text(ggplot2::aes(y = 100, label = label), size = 7 / ggplot2::.pt, family = manuscript_panel_font,
      colour = "black", vjust = 1) +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_y_continuous(limits = c(0, 100), expand = ggplot2::expansion(mult = c(0, .02))) +
    ggplot2::labs(x = "Figure 6 gene class", y = "Genes whose partner lipids are\nmeasured in the gene's zone (%)") +
    msp_theme(7.5) + ggplot2::theme(axis.ticks.x = ggplot2::element_blank())
}
