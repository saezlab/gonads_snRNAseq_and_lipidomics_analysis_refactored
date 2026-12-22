# Data and signed-path audits for revised Figures S14B and S15A and Table S17.
# Keep calculation IDs in the frozen uncompressed space; translate at display.

moon_ms_threshold <- .75
moon_ms_pa <- c("PA(16:0_18:2)", "PA(16:1_18:2)", "PA(18:1_18:2)")
moon_ms_measured_id <- function(label) paste0("Metab__MeasuredLipid:", label, "_unknown")
moon_ms_pa_ids <- moon_ms_measured_id(moon_ms_pa)
moon_ms_lpc <- c("LPC(18:0)", "LPC(18:0/0:0)")
moon_ms_lpc_ids <- c(moon_ms_measured_id(moon_ms_lpc[1L]), "Metab__CHEBI:73858_unknown")

# The fit these panels are read from. The default is Aurelien's published fit and is what runs
# unless MOON_MS_FIT_ROOT names another; the refit on the deduplicated lipid panel lives in
# results/causal_modelling/factor1_current and writes the same file names, so only the two
# directory stems differ. Nothing about the method, the cutoffs or the extraction changes here
# (James, 22 Dec 2026: preserve Aurelien's analysis approach).
moon_ms_paths <- function(depth, root = Sys.getenv("MOON_MS_FIT_ROOT", "")) {
  if (nzchar(root)) {
    fit <- file.path(root, sprintf("layers%d", depth))
    extraction <- paste0(fit, "_thresholds")
  } else {
  fit <- file.path("results/causal_modelling/factor1_tf_to_lipid_expanded_species",
    sprintf("currency_v2_expanded_layers%d", depth))
  extraction <- paste0(fit, "_lower_thresholds")
  }
  c(manifest = file.path(fit, "completed_manifest.json"),
    state = file.path(fit, "run_state.rds"), inputs = file.path(fit, "analysis_inputs.rds"),
    grid = file.path(extraction, "threshold_grid_results.csv"),
    summary = file.path(extraction, "results_summary.json"),
    sif = file.path(extraction, "network_SIF.csv"), att = file.path(extraction, "network_ATT.csv"),
    labelled_sif = file.path(extraction, "expanded_network_audit", "network_labeled_SIF.csv"),
    labelled_att = file.path(extraction, "expanded_network_audit", "network_labeled_ATT.csv"))
}

moon_ms_catalyst_paths <- function(edges, enzymes, observations) {
  # The two constituent signs are retained alongside their product.
  columns <- c("source", "target", "interaction")
  into <- edges[edges$source %in% enzymes & startsWith(edges$target, "Enzyme__"), columns]
  out <- edges[startsWith(edges$source, "Enzyme__") & edges$target %in% observations, columns]
  names(into) <- c("source", "via", "interaction_in")
  names(out) <- c("via", "target", "interaction_out")
  merged <- merge(into, out, by = "via")
  merged$interaction <- merged$interaction_in * merged$interaction_out
  merged[, c("source", "target", "via", "interaction_in", "interaction_out", "interaction")]
}

moon_ms_route <- function(ans) {
  roots <- c("Gene__Nr2f1", "Gene__Nr4a2")
  core <- c("Gene__Rxra", "Gene__Pld1", moon_ms_pa_ids)
  nodes <- ans$ATT$source
  edges <- ans$SIF
  has_nodes <- all(core %in% nodes) && any(roots %in% nodes)
  prefix <- edges[edges$source %in% roots & edges$target == "Gene__Rxra" & edges$interaction == 1, ]
  middle <- any(edges$source == "Gene__Rxra" & edges$target == "Gene__Pld1" & edges$interaction == 1)
  tails <- moon_ms_catalyst_paths(edges, "Gene__Pld1", moon_ms_pa_ids)
  signed_pa <- moon_ms_pa_ids %in% tails$target[tails$interaction == 1]
  retained <- middle && all(signed_pa)
  signed_roots <- retained & roots %in% intersect(prefix$source, nodes[ans$ATT$type == "upstream_input"])
  stopifnot(!any(signed_roots) || has_nodes)
  # pa_species_retained counts how many of the three PA species carry the signed route, so a
  # network that keeps part of it is reported as such instead of only as "not retained".
  # signed_route_retained keeps its all-three definition unchanged.
  #
  # A data.frame, not c(): one integer among logicals in a vector coerces every element to
  # numeric, and the flags then fail isTRUE() even when they are true. rbind() over one-row
  # data.frames keeps each column's own type.
  data.frame(route_nodes_present = has_nodes, signed_route_retained = any(signed_roots),
    nr2f1_route_retained = signed_roots[1L], nr4a2_route_retained = signed_roots[2L],
    pa_species_retained = sum(signed_pa), pld1_to_pa_signed = middle)
}

# assert_signed_route: whether a selected solution that does not retain the full signed route is
# an error. Every other check on a selected solution compares the re-extraction with the saved
# network read from this same fit, so each one asks "does re-extraction reproduce this fit?" and
# holds for any fit. The signed-route check is the one exception: it compares against a fixed
# expectation, not against saved state. Asserting it on a fit made from different measurements
# would mean the code could only ever run when the route is retained, and so could only ever
# report that it is -- the conclusion would be a precondition. It therefore stays an assertion
# for the fit it was pinned to, and becomes a reported quantity elsewhere; retention is written
# to the grid either way, so nothing is hidden (James, 22 Dec 2026).
moon_ms_replay_depth <- function(depth, paths, assert_signed_route = TRUE) {
  read_csv <- function(key) utils::read.csv(paths[[key]], check.names = FALSE)
  manifest <- jsonlite::read_json(paths[["manifest"]], simplifyVector = TRUE)
  summary <- jsonlite::read_json(paths[["summary"]], simplifyVector = TRUE)
  fit <- readRDS(paths[["state"]])
  input <- readRDS(paths[["inputs"]])
  engine <- utils::packageDescription("cosmosR")
  if (!identical(engine$RemoteSha, manifest$cosmos_commit)) {
    stop("Saved extraction requires cosmosR commit ", manifest$cosmos_commit, " (", engine$Version,
      " installed). See docs/workflow_plans/moon_factor1_manuscript_panels.md.", call. = FALSE)
  }
  stopifnot(isTRUE(manifest$completed), manifest$mode == "expanded",
    manifest$currency_policy == "no_generic_substrate", manifest$n_layers == depth,
    fit$n_layers == depth, isTRUE(fit$converged), isTRUE(summary$no_rescoring),
    utils::tail(fit$coherence_ledger$edges_removed, 1L) == 0L,
    manifest$orientation$label == "testes_positive_Factor1_coordinate",
    input$orientation$label == manifest$orientation$label,
    isTRUE(summary$layer_consistent_extraction), summary$n_layers == depth,
    summary$selected$primary == moon_ms_threshold, summary$selected$secondary == moon_ms_threshold,
    !anyDuplicated(fit$scores$source), all(is.finite(fit$scores$score)),
    setequal(fit$scores$source[fit$scores$level == 0], names(fit$prepared$downstream)))
  level <- stats::setNames(fit$scores$level, fit$scores$source)
  net <- fit$pkn_final
  i <- which(level[net$source] == level[net$target] + 1)
  net <- net[i, , drop = FALSE]
  stopifnot(nrow(net) == summary$extraction_edges, !anyDuplicated(net[c("source", "target")]),
    !any(net$source == net$target), all(net$interaction %in% c(-1, 1)))

  grid <- read_csv("grid")
  msp_require(grid, c("primary", "secondary", "valid_pair", "edges", "nodes", "upstream_tfs",
    "observed_lipids", "validated"), c("primary", "secondary"))
  stopifnot(nrow(grid) == summary$grid_rows, sum(grid$valid_pair) == summary$valid_pairs,
    all(grid$valid_pair == (grid$primary >= grid$secondary)))
  grid <- grid[grid$valid_pair, , drop = FALSE]
  stopifnot(all(grid$validated))
  selected <- grid$primary == moon_ms_threshold & grid$secondary == moon_ms_threshold
  stopifnot(sum(selected) == 1L)
  reference_edges <- read_csv("sif")
  reference_nodes <- read_csv("att")
  labelled_edges <- read_csv("labelled_sif")
  labelled_nodes <- read_csv("labelled_att")
  pos <- match(reference_nodes$source, labelled_nodes$node_id)
  level_zero <- labelled_nodes$level == 0L
  stopifnot(identical(labelled_nodes$source, labelled_nodes$node_id), !anyDuplicated(pos), !anyNA(pos),
    nrow(reference_nodes) == nrow(labelled_nodes), !anyDuplicated(moon_edge_keys(labelled_edges)),
    !anyDuplicated(moon_edge_keys(reference_edges)),
    setequal(moon_edge_keys(labelled_edges), moon_edge_keys(reference_edges)),
    all(labelled_nodes$level[pos] == reference_nodes$level),
    isTRUE(all.equal(labelled_nodes$score[pos], reference_nodes$score, tolerance = 1e-12)),
    isTRUE(all.equal(labelled_nodes$factor1_weight[level_zero], labelled_nodes$score[level_zero], tolerance = 1e-12)),
    isTRUE(all.equal(labelled_nodes$moon_score[!level_zero], labelled_nodes$score[!level_zero], tolerance = 1e-12)))

  # Re-extract from fixed scores. Compare all four published size metrics.
  message(depth, " layers: ", nrow(fit$scores), " scores; ", nrow(net), " adjacent edges; ",
    nrow(grid), " valid threshold pairs")
  counts <- c("edges", "nodes", "upstream_tfs", "observed_lipids")
  membership <- vector("list", nrow(grid))
  routes <- vector("list", nrow(grid))
  for (j in seq_len(nrow(grid))) {
    primary <- grid$primary[j]
    secondary <- grid$secondary[j]
    ans <- moon_extract_paths(fit$scores, net, fit$prepared$upstream, primary, secondary, input$rna)
    observed <- c(nrow(ans$SIF), nrow(ans$ATT), ans$audit$retained_upstream, ans$audit$retained_observed)
    if (!all(observed == unlist(grid[j, counts]))) {
      stop("Saved grid count mismatch at depth ", depth, ", primary ", primary, ", secondary ", secondary)
    }
    membership[[j]] <- ans$ATT$source
    routes[[j]] <- moon_ms_route(ans)
    if (selected[j]) {
      moon_validate_solution(ans, fit, primary, secondary)
      m <- match(reference_nodes$source, ans$ATT$source)
      stopifnot(!anyNA(m), nrow(reference_nodes) == nrow(ans$ATT),
        setequal(moon_edge_keys(reference_edges), moon_edge_keys(ans$SIF)),
        all(reference_nodes$level == ans$ATT$level[m]), all(reference_nodes$type == ans$ATT$type[m]),
        isTRUE(all.equal(reference_nodes$score, ans$ATT$score[m], tolerance = 1e-12)))
      if (assert_signed_route) {
        stopifnot(isTRUE(routes[[j]][["signed_route_retained"]]))
      } else {
        message(depth, " layers, primary ", primary, ", secondary ", secondary,
          ": signed route retained = ", routes[[j]][["signed_route_retained"]],
          "; PA species on the signed route = ", routes[[j]][["pa_species_retained"]], " of ",
          length(moon_ms_pa_ids), "; Rxra to Pld1 signed = ", routes[[j]][["pld1_to_pa_signed"]])
      }
    }
  }
  grid <- data.frame(layers = depth, grid, selected = selected, do.call(rbind, routes), row.names = NULL)
  ledger <- list(layers = depth, orientation = manifest$orientation,
    fitting_manifest = paths[["manifest"]], extraction_manifest = paths[["summary"]],
    cosmosR = engine$Version, cosmos_commit = manifest$cosmos_commit,
    pruning_steps = fit$pruning_steps, coherence_iterations = nrow(fit$coherence_ledger),
    prepared_tfs = length(fit$prepared$upstream), prepared_lipids = length(fit$prepared$downstream),
    score_nodes = nrow(fit$scores), adjacent_edges = nrow(net), valid_pairs = nrow(grid))
  list(grid = grid, membership = membership, edges = labelled_edges, nodes = labelled_nodes, ledger = ledger)
}

moon_ms_grid <- function(replays) {
  reference <- replays[["4"]]$membership[[which(replays[["4"]]$grid$selected)]]
  grid <- do.call(rbind, lapply(replays, `[[`, "grid"))
  membership <- do.call(c, lapply(replays, `[[`, "membership"))
  grid$node_jaccard_vs_4_layer_reference <- vapply(membership, function(ids) {
    if (length(ids)) length(intersect(ids, reference)) / length(union(ids, reference)) else NA_real_
  }, numeric(1L))
  grid$is_jaccard_reference <- grid$layers == 4L & grid$selected
  grid$displayed_in_S14A <- grid$primary <= 1.25 & grid$secondary <= 1
  stopifnot(grid$node_jaccard_vs_4_layer_reference[grid$is_jaccard_reference] == 1,
    all(grid$nodes[!grid$displayed_in_S14A] == 0),
    all(grid$nodes[grid$primary > 1 | grid$secondary > .75] == 0))
  row <- rep(seq_len(nrow(grid)), lengths(membership))
  nodes <- data.frame(grid[row, c("layers", "primary", "secondary")],
    node_id = unlist(membership, use.names = FALSE), row.names = NULL)
  list(metrics = grid, membership = nodes)
}

# Which CSB336 siRNA arm tests each reviewed enzyme. Pld2 is only ever silenced together with
# Pld1, so the combined arm is the only readout that bears on a Pld2 edge.
moon_ms_kd_arm <- c(Pld1 = "Pld1", Pld2 = "Pld1_Pld2", Pla2g4a = "Pla2g4a",
  Rxra = "Rxra", Cebpb = "Cebpb")

# Join each reviewed enzyme-to-lipid edge to its CSB336 prespecified readout. An edge counts as
# tested only when an arm silenced that enzyme AND the lipid was measured in that experiment;
# "supported" additionally requires significance in the predicted direction.
moon_ms_attach_knockdown <- function(wanted, knockdown) {
  label <- stats::setNames(c(moon_ms_pa, moon_ms_lpc), c(moon_ms_pa_ids, moon_ms_lpc_ids))
  wanted$knockdown_feature <- unname(label[wanted$target])
  wanted$knockdown_arm <- unname(moon_ms_kd_arm[sub("^Gene__", "", wanted$source)])
  blank <- rep(NA, nrow(wanted))
  wanted$knockdown_logFC <- as.numeric(blank)
  wanted$knockdown_adj_P <- as.numeric(blank)
  wanted$knockdown_significant <- as.logical(blank)
  wanted$knockdown_as_predicted <- as.logical(blank)
  wanted$knockdown_specific <- as.logical(blank)
  if (!is.null(knockdown)) {
    msp_require(knockdown, c("feature", "sirna", "logFC", "adj.P.Val", "measured",
      "as_predicted", "significant", "as_predicted_and_specific"))
    k <- knockdown[knockdown$feature %in% label & knockdown$sirna %in% moon_ms_kd_arm, ]
    k <- unique(k[c("feature", "sirna", "logFC", "adj.P.Val", "measured", "as_predicted",
      "significant", "as_predicted_and_specific")])
    key <- paste(k$feature, k$sirna, sep = "\t")
    stopifnot(!anyDuplicated(key))
    i <- match(paste(wanted$knockdown_feature, wanted$knockdown_arm, sep = "\t"), key)
    ok <- !is.na(i) & c(FALSE, k$measured)[ifelse(is.na(i), 1L, i + 1L)]
    i[!ok] <- NA_integer_
    wanted$knockdown_logFC <- k$logFC[i]
    wanted$knockdown_adj_P <- k$adj.P.Val[i]
    wanted$knockdown_significant <- k$significant[i]
    wanted$knockdown_as_predicted <- k$as_predicted[i]
    wanted$knockdown_specific <- k$as_predicted_and_specific[i]
  }
  wanted$knockdown_tested <- !is.na(wanted$knockdown_logFC)
  wanted$knockdown_supported <- wanted$knockdown_tested &
    !is.na(wanted$knockdown_significant) & wanted$knockdown_significant &
    !is.na(wanted$knockdown_as_predicted) & wanted$knockdown_as_predicted
  wanted
}

moon_ms_display_edges <- function(replays, assert_display_set = TRUE, knockdown = NULL) {
  gene <- function(x) paste0("Gene__", x)
  # The requested display is a source-reviewed subset of the frozen fit.
  direct <- rbind(
    data.frame(source = gene(c("Nr2f1", "Nr4a2")), target = gene("Rxra"), route = "Pld1"),
    data.frame(source = gene("Rxra"), target = gene("Pld1"), route = "Pld1"),
    data.frame(source = gene("Hoxa10"), target = gene(c("Ednra", "Ptger3")), route = "Pld2"),
    data.frame(source = gene(c("Ednra", "Ptger3")), target = gene("Gnai1"), route = "Pld2"),
    data.frame(source = gene("Gnai1"), target = gene("Pld2"), route = "Pld2"),
    data.frame(source = gene("Mapk1"), target = gene("Pla2g4a"), route = "Pla2g4a"))
  tails <- rbind(
    data.frame(source = gene("Pld1"), target = moon_ms_pa_ids, route = "Pld1"),
    data.frame(source = gene("Pld2"), target = moon_ms_pa_ids, route = "Pld2"),
    data.frame(source = gene("Pla2g4a"), target = moon_ms_lpc_ids, route = "Pla2g4a"))
  wanted <- rbind(direct, tails)
  keys <- function(x) paste(x$source, x$target, sep = "\t")
  wanted$key <- keys(wanted)
  raw <- do.call(rbind, lapply(names(replays), function(depth) {
    edges <- replays[[depth]]$edges
    att <- replays[[depth]]$nodes
    path <- moon_ms_catalyst_paths(edges, unique(tails$source), unique(tails$target))
    path <- path[keys(path) %in% keys(tails), ]
    i <- match(path$via, att$node_id)
    stopifnot(all(att$node_type[i] == "enzyme_reaction_instance"), all(att$level[i] == 1L),
      all(att$catalysts[i] == path$source))
    via <- merge(path, att[, c("node_id", "reaction_id")], by.x = "via", by.y = "node_id")
    raw_direct <- edges[keys(edges) %in% keys(direct), c("source", "target", "interaction")]
    raw_direct$via <- raw_direct$reaction_id <- NA_character_
    raw_direct$interaction_in <- raw_direct$interaction
    raw_direct$interaction_out <- NA_real_
    shown <- rbind(raw_direct, via[names(raw_direct)])
    shown$layers <- as.integer(depth)
    shown$key <- keys(shown)
    shown
  }))
  signs <- unique(raw[c("key", "interaction")])
  # The reviewed set bounds the display: an edge is drawn only if the fit scored it, and no
  # edge outside the review is ever added. For the published fit the two sets coincide, and
  # that identity is asserted; for any other fit the shortfall is reported, not presumed.
  stopifnot(!anyDuplicated(signs$key), all(raw$key %in% wanted$key))
  wanted$in_4_layers <- wanted$key %in% raw$key[raw$layers == 4]
  wanted$in_6_layers <- wanted$key %in% raw$key[raw$layers == 6]
  if (assert_display_set) {
    stopifnot(all(wanted$in_6_layers), identical(wanted$in_4_layers, wanted$route != "Pld2"))
  } else if (!all(wanted$in_6_layers)) {
    message("display edges absent from this fit at both depths: ",
      paste(sub("\t", " -> ", gsub("Gene__|Metab__MeasuredLipid:|_unknown", "",
        wanted$key[!wanted$in_6_layers & !wanted$in_4_layers])), collapse = "; "))
  }
  wanted$interaction <- signs$interaction[match(wanted$key, signs$key)]

  # A reviewed enzyme-to-lipid edge is also drawn when we silenced that enzyme and measured
  # that lipid, whether or not this fit scores the edge: the experiment, not an earlier fit,
  # is what puts it on the panel, and a readout that went the wrong way is shown as such.
  wanted <- moon_ms_attach_knockdown(wanted, knockdown)
  drawn <- wanted$in_4_layers | wanted$in_6_layers | wanted$knockdown_tested
  if (!assert_display_set && any(drawn & !(wanted$in_4_layers | wanted$in_6_layers))) {
    message("display edges carried by CSB336 alone: ",
      paste(sub("\t", " -> ", gsub("Gene__|Metab__MeasuredLipid:|_unknown", "",
        wanted$key[drawn & !(wanted$in_4_layers | wanted$in_6_layers)])), collapse = "; "))
  }
  wanted <- wanted[drawn, ]
  wanted$interaction[is.na(wanted$interaction)] <- 1
  stopifnot(all(wanted$key[wanted$interaction == -1] %in% "Gene__Gnai1\tGene__Pld2"))

  exclusions <- data.frame(source = gene(c("Cebpa", "Gata6")), target = gene(c("Pld1", "Mapk1")),
    action = "omit_from_display", source_record = "docs/cosmos_factor1_ko_validation_targets.md",
    reason = c("The audited promoter study supports CEBPB in adipocytes.",
      "The audited source shows ERK phosphorylation of GATA6."))
  excluded_scored <- keys(exclusions) %in% keys(replays[["4"]]$edges)
  if (assert_display_set) {
    stopifnot(all(excluded_scored))
  }
  exclusions <- exclusions[excluded_scored, ]
  extension <- moon_ms_attach_knockdown(data.frame(source = gene("Cebpb"), target = gene("Pld1"),
    route = "Cebpb", key = paste(gene("Cebpb"), gene("Pld1"), sep = "\t"), in_4_layers = FALSE,
    in_6_layers = FALSE, interaction = 1), NULL)
  stopifnot(!extension$source %in% replays[["6"]]$nodes$node_id)
  shown <- rbind(wanted, extension[names(wanted)])
  shown$retained_by_fit <- shown$in_4_layers | shown$in_6_layers
  shown$evidence <- ifelse(shown$in_4_layers, "fitted_four_and_six_layers",
    ifelse(shown$in_6_layers, "fitted_six_layers",
      ifelse(shown$knockdown_tested, "tested_not_fitted", "unscored_literature_extension")))
  # The lipid outcomes have arrived (CSB336), so each tested edge now carries its own result
  # rather than the "pending" placeholder, including where the result does not support it.
  shown$knockdown_readout <- ifelse(shown$knockdown_tested,
    paste0(shown$knockdown_arm, " knockdown: log2FC ", sprintf("%+.2f", shown$knockdown_logFC),
      ", adj.P ", signif(shown$knockdown_adj_P, 2),
      ifelse(shown$knockdown_supported,
        ifelse(shown$knockdown_specific, " (as predicted, arm-specific)", " (as predicted)"),
        " (not supported)")),
    ifelse(shown$source %in% gene(c("Rxra", "Cebpb")),
      "Pld1 transcript check unsupported (draft Figure S16B)", ""))
  shown$style <- ifelse(shown$source %in% gene(c("Rxra", "Cebpb")), "unsupported",
    ifelse(shown$source %in% gene(c("Pld1", "Pld2", "Pla2g4a")), "tested",
      ifelse(shown$in_4_layers, "fitted", "six")))
  notes <- rbind(exclusions, data.frame(source = extension$source, target = extension$target,
    action = "add_unscored_extension", source_record = "docs/cosmos_factor1_ko_validation_targets.md",
    reason = "Source-corrected literature extension from the adipocyte promoter study."))
  designs <- data.frame(design = c("Pld1", "Pld1 + Pld2", "Rxra", "Cebpb", "Pla2g4a"),
    displayed_targets = c("Gene__Pld1", "Gene__Pld1|Gene__Pld2", "Gene__Rxra", "Gene__Cebpb", "Gene__Pla2g4a"),
    annotation = c(rep(if (is.null(knockdown)) "lipid outcome pending" else
      "lipid outcome measured (CSB336, Figure S16A)", 2),
      rep("Pld1 transcript check unsupported (draft Figure S16B)", 2),
      if (is.null(knockdown)) "lipid outcome pending" else
        "lipid outcome measured (CSB336, Figure S16A)"))
  list(edges = shown, raw_paths = raw, source_audit = notes, knockdown_designs = designs)
}
