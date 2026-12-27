# Matched-lipid concordance for every siRNA round, for Table S19 and Figure S10D.
#
# Added 20 December 2026. Before this, Table S19 carried a matched-lipid ULM only
# for the three 23 April targets that sit in the global (Figure 4) network: every
# round-1 arm had an empty ulm_score and the label "not validated", and the two
# 23 April targets drawn from the zonal (Figure 6) network were labelled "not in
# network" even though they are in one. The reviewer letter quotes round-1 and
# zonal round-2 scores, so the table has to carry them.
#
# The rule is the one Workflow 38 fixed and the one Figures 4G and 5G plot: a
# gene is scored against the network its round was drawn from, over the lipids
# that network assigns to it, using fig3fg_matched_ulm(). The 19 March and
# 25 March candidates were picked from the global and zonal networks
# respectively; the 23 April retest mixes the two, so its genes carry an
# explicit per-gene assignment. A gene with no lipid edges in its network is not
# scorable and is reported as such rather than scored against something else.
#
# Source scripts/core/cyp2c38_reference.R (wp1_canonical_lipid),
# scripts/core/validation_fig3fg.R (fig3fg_matched_ulm) and
# scripts/core/lipid_crosswalk.R (lipid_crosswalk_wide) into the same
# environment before use.
#
# These values are checked against the independent Workflow 38 computation
# (results/revision_controls/task04_target_expression_gate/concordance_scores.csv)
# by scripts/reports/cohort_panels_sirna.R.

# Which network each round's candidates were picked from. Identical to
# ROUND_NETWORK / APRIL_NETWORK in scripts/workflows/38_target_expression_gate.R.
ALLROUND_ROUND_NETWORK <- c("2025-03-19" = "global", "2025-03-25" = "zonal",
                            "2025-04-23" = "per-gene")
ALLROUND_APRIL_NETWORK <- c(Cyp2b9 = "global", Cyp2c38 = "global", Cyp2d9 = "global",
                            Mtmr11 = "zonal", Sult3a1 = "zonal")
# The lipidomics control of each round-1 transfection. 19 March is scored against
# luciferase, 25 March against Neg2; both are the controls those plates carry.
ALLROUND_LIPID_CONTROL <- c("2025-03-19" = "luc", "2025-03-25" = "neg2")
ALLROUND_CONTEXT <- c("Ovaries pericentral" = "ova_central",
                      "Ovaries periportal" = "Ovaries_portal",
                      "Testes pericentral" = "testes_central",
                      "Testes periportal" = "testes_portal")

# One round-1 lipidome as log2 intensities, one row per canonical lipid.
#
# `experiment` is a Workflow 49 experiment folder under data/metabolomics. Read through
# lipid_crosswalk_wide(), exactly as read_lipids() in Workflow 38 does, so the two really are
# the same computation: until 22 December 2026 this read the retired facility merges
# data/metabolomics/lipidomics_2025031{9,25}transfections.csv while Workflow 38 read the
# deduplicated tables, which made the agreement check below a comparison of two different
# lipid sets. LIPID_LEGACY_COLUMNS fixes the historical column order and, for 19 March,
# leaves out the unused neg2 well. Source scripts/core/lipid_crosswalk.R first.
# See docs/corrections/2026-12-22_lipid_intake_uniformity_audit.md, gap C.
allround_read_lipids <- function(experiment, control) {
  raw <- lipid_crosswalk_wide(experiment)
  names(raw)[1L] <- "metabolite_name"
  values <- as.matrix(raw[, -1L, drop = FALSE])
  storage.mode(values) <- "double"
  stopifnot(all(is.finite(values)), all(values > 0))
  lipid <- wp1_canonical_lipid(raw$metabolite_name)
  condition <- sub("_rep[0-9]+$", "", colnames(values))
  replicate <- sub("^.*_rep", "", colnames(values))
  stopifnot(control %in% condition, length(unique(replicate)) >= 2L)
  o <- order(lipid, -rowMeans(values))           # one row per canonical lipid
  keep <- sort(o[!duplicated(lipid[o])])
  values <- values[keep, , drop = FALSE]
  rownames(values) <- lipid[keep]
  list(y = log2(values), condition = condition, replicate = replicate, control = control)
}

# Blocked limma contrast of every arm against its round's own lipidomics control.
allround_fit_lipids <- function(d, round_label) {
  condition <- factor(d$condition, levels = c(d$control, setdiff(unique(d$condition), d$control)))
  block <- factor(d$replicate)
  design <- stats::model.matrix(~ 0 + condition + block)
  colnames(design)[seq_along(levels(condition))] <- make.names(levels(condition))
  arms <- setdiff(make.names(levels(condition)), make.names(d$control))
  fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(d$y, design),
    limma::makeContrasts(contrasts = paste0(arms, "-", make.names(d$control)), levels = design)))
  do.call(rbind, lapply(seq_along(arms), function(i) {
    tt <- limma::topTable(fit, coef = i, number = Inf, sort.by = "none", adjust.method = "BH")
    data.frame(round = round_label, arm = arms[i], control = d$control, ID = rownames(d$y),
               t = tt$t, stringsAsFactors = FALSE)
  }))
}

#' Round-1 lipid t-statistics in the shape fig3fg_matched_ulm() expects.
#'
#' @param lipid_paths named character vector, round -> Workflow 49 experiment folder name.
#' @return data.frame of ID plus one lowercase column per transfected arm, over
#'   the lipids measured in both rounds; pooled exactly as Workflow 38 pools them.
allround_round1_t_table <- function(lipid_paths) {
  fits <- do.call(rbind, lapply(names(lipid_paths), function(r)
    allround_fit_lipids(allround_read_lipids(lipid_paths[[r]], ALLROUND_LIPID_CONTROL[[r]]), r)))
  ids <- unique(fits$ID)
  t_table <- data.frame(ID = ids, stringsAsFactors = FALSE)
  for (a in unique(fits$arm)) {
    s <- fits[fits$arm == a, ]
    t_table[[a]] <- s$t[match(ids, s$ID)]
  }
  stopifnot(!anyNA(t_table))
  t_table
}

# The lipid set a gene's score is taken over, or NULL when it has no lipid edges.
allround_design_network <- function(gene, which, global_sif, zonal_sifs, gene_context) {
  if (identical(which, "zonal")) {
    ctx <- unname(gene_context[gene])
    if (length(ctx) != 1L || is.na(ctx)) return(list(net = NULL, label = NA_character_))
    s <- zonal_sifs[[ctx]]
    s <- s[s$source == gene & grepl("[(]", s$target), ]
    if (!nrow(s)) return(list(net = NULL, label = NA_character_))
    return(list(net = s, label = paste0("zonal, ", ctx, " (Figure 6)")))
  }
  s <- global_sif[global_sif$source == gene & grepl("[(]", global_sif$target), ]
  if (!nrow(s)) return(list(net = NULL, label = NA_character_))
  list(net = s, label = "global (Figure 4)")
}

#' Matched-lipid ULM for every scorable arm of every lipidomics round.
#'
#' @param t_tables named list, round -> lipid t-table (ID plus lowercase arms).
#' @param global_sif the global (Figure 4) network, source/target/mor.
#' @param zonal_sifs named list, context -> zonal (Figure 6) network.
#' @param gene_context named character vector, gene -> zonal context (Table S13).
#' @param genes data.frame(round, gene), the arms to score.
#' @return the same two columns plus network, n_matched_lipids, ulm_score, ulm_p
#'   and note; a gene with no lipid edges in its network gets NA scores and a note.
allround_concordance <- function(t_tables, global_sif, zonal_sifs, gene_context, genes) {
  stopifnot(is.data.frame(genes), all(c("round", "gene") %in% names(genes)),
            all(genes$round %in% names(t_tables)), !anyDuplicated(genes))
  do.call(rbind, lapply(seq_len(nrow(genes)), function(i) {
    round <- genes$round[i]
    gene <- genes$gene[i]
    which <- if (identical(unname(ALLROUND_ROUND_NETWORK[round]), "per-gene"))
      unname(ALLROUND_APRIL_NETWORK[gene]) else unname(ALLROUND_ROUND_NETWORK[round])
    blank <- data.frame(round = round, gene = gene, network = NA_character_,
                        n_matched_lipids = NA_integer_, ulm_score = NA_real_, ulm_p = NA_real_,
                        note = "no lipid edges in the network its round was drawn from",
                        stringsAsFactors = FALSE)
    if (is.na(which)) return(blank)
    t_table <- t_tables[[round]]
    if (!tolower(gene) %in% names(t_table)) {
      blank$note <- "no lipidomics arm in this round"
      return(blank)
    }
    dn <- allround_design_network(gene, which, global_sif, zonal_sifs, gene_context)
    if (is.null(dn$net)) return(blank)
    fit <- try(fig3fg_matched_ulm(t_table, dn$net, gene,
                                  paste0("Table S19 (", round, ", ", gene, ")")), silent = TRUE)
    if (inherits(fit, "try-error")) {
      blank$network <- dn$label
      blank$note <- "fewer than three of the gene's lipids were measured in this round"
      return(blank)
    }
    data.frame(round = round, gene = gene, network = dn$label,
               n_matched_lipids = fit$n_matched_lipids, ulm_score = fit$score,
               ulm_p = fit$p_value, note = NA_character_, stringsAsFactors = FALSE)
  }))
}
