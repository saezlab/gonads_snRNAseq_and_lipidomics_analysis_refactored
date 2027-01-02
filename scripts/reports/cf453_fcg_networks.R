# The zonation and the FCG gene-lipid networks of Figures 3C and 5D in the diet cohort: the tables of Figures S19H to S19P.
#
# 1. Zonation on each diet (S19H, S19I). The model of cf453_gene_lipid_by_diet.R on the 14 mice of one diet: z-scored
#    expression ~ sex-by-zone means, the mouse as a block. The genes named in the panels are the 111 of Figure 6F, which
#    were selected once on all 28 mice; nothing is selected here.
# 2. The Figure 3C network (S19K to S19M). The same 4 genes and 10 lipids in the 9-month CF453 mice, both sexes pooled as
#    in Figure 3, n = 14 on each diet: whole-hepatocyte log2 counts per million against whole-liver log2 lipid levels.
# 3. The Figure 5D network (S19N to S19P). The same 4 genes and their 24 lipids within the sex and the zone of each gene,
#    n = 7 on each diet.
# 4. State of a pair on one diet, from Pearson's r there and r in the FCG mice:
#      a link of the FCG network      |r| >= cutoff, same sign: kept; other sign: sign reversed; |r| < cutoff: lost
#      another gene-lipid pair        |r| >= cutoff here and below the FCG cutoff there: gained; above both: also in FCG
#      not measured                   the gene or the lipid is absent from CF453
#    Cutoffs: |r| >= 0.65 for Figure 5D, the published rule of that figure. Figure 3C has no cutoff of its own, so the p of
#    |r| = 0.65 at n = 21 is carried to n = 14, and to n = 43 for the pairs the FCG network leaves out.
# 5. Chance: whole lipid profiles reassigned among the mice (9,999 draws), among all 14 or within each sex.
# 6. Diet: Fisher's z test of r on SD against r on WD for every pair the panels draw as a link on either diet.
# The states describe thresholds passed by single correlations. They are not tests of a difference.
#
# Usage: Rscript scripts/reports/cf453_fcg_networks.R --output=FRESH_DIR | --validate-only
source("scripts/reports/cf453_gene_lipid_by_diet.R")   # gld_zonation_t, gld_p_of_r, gld_r_of_p, gls_*; its own run is guarded

CFN_ROOT <- "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_fcg_networks"
CFN_SELECTED <- file.path(GLD_ROOT, "tables/selected_genes.csv")
CFN_NETWORKS <- "results/current/03_gonadal_sex_biased_regulatory_circuitry/"
CFN_FIG5 <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/panel_source_data/Fig5D_%s_%s.csv"
CFN_DRAWS <- 9999L
# The excerpt of Figure 3C, as msp_cyp_subnetwork() in saved_panels_networks.R draws it, and the four genes of Figure 5D.
CFN_3C_GENES <- c("Cyp2d9", "Cyp2c38", "Cyp2b13", "Cyp2b9")
CFN_3C_LIPIDS <- c("PS(20:0_22:6)", "FA(15:2)", "Cer(18:0;O2/24:4)", "ST(29:2;O;S)", "TG(16:0_15:2_22:6)", "PG(18:1_15:2)",
  "DG(22:0_22:6)", "HexCer(18:1;O2/18:0)", "FA(15:2;O)", "SHexCer(34:2;O2)")
CFN_5D_GENES <- c(Fmo3 = "OPP", Mtmr11 = "TPP", Sult3a1 = "OPC", Kitl = "TPC")
CFN_R_5D <- .65
CFN_R_3C <- gld_r_of_p(gld_p_of_r(.65, 21), c(CF453 = 14, FCG = 43))

cfn_paths <- function() c(gls_paths(), selected_genes = CFN_SELECTED,
  figure3_edges = paste0(CFN_NETWORKS, "supplementary_tables/TableS8_sparse_gene_lipid_TF_edges.csv"),
  figure3_correlations = paste0(CFN_NETWORKS, "mofa/networks/gene_lipid_correlations_factor1.csv"),
  stats::setNames(sprintf(CFN_FIG5, names(CFN_5D_GENES), CFN_5D_GENES), paste0("figure5d_", names(CFN_5D_GENES))))

cfn_zonation <- function(data, selected) {
  zone <- function(name) as.matrix(data$input$rna_data[[name]])[, data$mice$mouse_id]
  pc <- zone("Pericentral"); pp <- zone("Periportal"); stopifnot(identical(rownames(pc), rownames(pp)))
  do.call(rbind, lapply(c("SD", "WD"), function(d) {
    i <- which(data$mice$diet == d); stopifnot(length(i) == 14L, sum(data$male[i]) == 7L)
    t <- gld_zonation_t(cbind(pc[, i], pp[, i]), rep(data$male[i], 2L), rep(c(FALSE, TRUE), each = 14L), rep(data$mice$mouse_id[i], 2L))
    # `context` of gld_zonation_t() would be a selection on this diet alone; the panels show the joint one of Figure 6F.
    data.frame(diet = d, t[c("gene", "t_zonation_female", "t_zonation_male")],
      context = ifelse(t$gene %in% selected$gene, selected$context[match(t$gene, selected$gene)], ""))
  }))
}

cfn_state <- function(link, r, r_fcg, cutoff, cutoff_fcg) ifelse(is.na(r), "not measured", ifelse(link,
  ifelse(abs(r) < cutoff, "lost", ifelse(r * r_fcg > 0, "kept", "sign reversed")),
  ifelse(abs(r) < cutoff, "none", ifelse(abs(r_fcg) >= cutoff_fcg, "also in FCG", "gained"))))

# The pairs of one network with r and state on each diet, its counts, and Fisher's z. `blocks` lists the sets of pairs that
# share their mice: the whole network with both sexes (3C), or one gene within its sex and zone (5D). x(block) gives the
# expression of its genes in the 28 mice and mice(block) the mice it uses.
cfn_network <- function(name, pairs, data, x, block, mice, cutoff, cutoff_fcg) {
  pairs$cf453_lipid <- data$described$lipid[match(pairs$lipid, data$described$lipid_label)]
  blocks <- lapply(split(seq_len(nrow(pairs)), block), function(at) {
    e <- x(pairs[at[1L], ]); ok <- at[pairs$gene[at] %in% rownames(e) & !is.na(pairs$cf453_lipid[at])]
    list(at = ok, x = e[pairs$gene[ok], , drop = FALSE], y = data$lipid[pairs$cf453_lipid[ok], , drop = FALSE], use = mice(pairs[at[1L], ]))
  })
  r_of <- function(b, i, order = i) rowSums(gls_unit(b$x[, i, drop = FALSE]) * gls_unit(b$y[, order, drop = FALSE]))
  summary <- list()
  for (d in c("SD", "WD")) {
    on <- data$mice$diet == d; r <- rep(NA_real_, nrow(pairs)); for (b in blocks) r[b$at] <- r_of(b, which(b$use & on))
    state <- cfn_state(pairs$link, r, pairs$r_FCG, cutoff, cutoff_fcg); pairs[[paste0("r_", d)]] <- r; pairs[[paste0("state_", d)]] <- state
    count <- function(s) c(kept = sum(s == "kept"), sign_reversed = sum(s == "sign reversed"), lost = sum(s == "lost"), gained = sum(s == "gained"))
    observed <- count(state)
    # One reassignment of the lipid profiles among the mice of this diet serves every block.
    permuted <- function(within_sex) { set.seed(1); replicate(CFN_DRAWS, {
      o <- seq_along(data$male); groups <- if (within_sex) split(which(on), data$male[on]) else list(which(on))
      for (g in groups) o[g] <- sample(g)
      v <- rep(NA_real_, nrow(pairs)); for (b in blocks) { i <- which(b$use & on); v[b$at] <- r_of(b, i, o[i]) }
      count(cfn_state(pairs$link, v, pairs$r_FCG, cutoff, cutoff_fcg)) }) }
    pooled <- any(vapply(blocks, function(b) length(unique(data$male[b$use])) == 2L, NA))
    for (shuffle in c(if (pooled) "all mice", "within each sex")) { n <- permuted(shuffle == "within each sex")
      summary[[length(summary) + 1L]] <- data.frame(network = name, diet = d, mice = sum(blocks[[1L]]$use & on), cutoff = cutoff,
        links = sum(pairs$link), measured = sum(pairs$link & !is.na(r)), t(observed), shuffled = shuffle,
        kept_by_chance = mean(n["kept", ]), p_kept = gls_p(n["kept", ], observed[["kept"]]), reversed_by_chance = mean(n["sign_reversed", ]),
        gained_by_chance = mean(n["gained", ]), p_gained = gls_p(n["gained", ], observed[["gained"]]), row.names = NULL) }
  }
  drawn <- pairs[!is.na(pairs$r_SD) & (pairs$link | pairs$state_SD == "gained" | pairs$state_WD == "gained"), ]
  n <- summary[[1L]]$mice
  drawn$z <- (atanh(drawn$r_WD) - atanh(drawn$r_SD)) / sqrt(2 / (n - 3)); drawn$p <- 2 * stats::pnorm(-abs(drawn$z))
  drawn$q <- stats::p.adjust(drawn$p, "BH")
  change <- data.frame(network = name, mice = n, drawn[c("gene", "context", "lipid", "link", "r_SD", "r_WD", "state_SD", "state_WD", "z", "p", "q")], row.names = NULL)
  list(pairs = data.frame(network = name, pairs), summary = do.call(rbind, summary), change = change[order(change$p), ])
}

cfn_figure3c <- function(data, paths) {
  counts <- as.matrix(pb_read(paths[["hepatocytes"]])$layers$counts); colnames(counts) <- sub("_.*", "", colnames(counts))
  counts <- counts[, data$mice$mouse_id]   # as in the Figure 3 comparison of Figure S19G
  x <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts)), log = TRUE, prior.count = 2)[rowSums(counts > 0) >= 14L, ]
  edges <- utils::read.csv(paths[["figure3_edges"]], check.names = FALSE)
  r <- as.matrix(utils::read.csv(paths[["figure3_correlations"]], row.names = 1L, check.names = FALSE))
  pairs <- expand.grid(gene = CFN_3C_GENES, lipid = CFN_3C_LIPIDS, stringsAsFactors = FALSE)
  at <- match(paste(pairs$gene, pairs$lipid), paste(edges$node2, edges$node1))
  pairs <- data.frame(pairs["gene"], context = "", pairs["lipid"], link = !is.na(at), r_FCG = r[cbind(pairs$gene, pairs$lipid)])
  stopifnot("The Figure 3C network no longer has 25 links" = sum(pairs$link) == 25L,
    "The edge table and the FCG correlations disagree" = max(abs(edges$mor[at] - pairs$r_FCG)[pairs$link]) < 1e-9)
  cfn_network("Figure 3C", pairs, data, function(p) x, rep("all", nrow(pairs)), function(p) rep(TRUE, 28L), CFN_R_3C[["CF453"]], CFN_R_3C[["FCG"]])
}

cfn_figure5d <- function(data, paths) {
  links <- do.call(rbind, lapply(names(CFN_5D_GENES), function(g) utils::read.csv(paths[[paste0("figure5d_", g)]])[c("gene", "context", "lipid", "r_new")]))
  stopifnot("The Figure 5D networks no longer have 24 links" = nrow(links) == 24L, identical(unname(CFN_5D_GENES[links$gene]), links$context),
    !anyDuplicated(links$lipid), all(abs(links$r_new) >= CFN_R_5D))
  context <- function(p) gld_contexts[match(p$context, gld_contexts$context), ]
  # r in the FCG mice of the same sex and zone for all gene-lipid pairs, so that a gained link is known to be absent there.
  fcg <- as.matrix(pb_read(paths[["fcg_zonation"]])$layers$scale.data)
  lipid <- log2(t(as.matrix(utils::read.csv(paths[["fcg_lipids"]], row.names = 1L, check.names = FALSE))))
  plain <- function(v) sub("[-_]0*", "_", v); colnames(lipid) <- plain(colnames(lipid))
  profile <- data.frame(mouse = plain(sub("_Peri.*", "", colnames(fcg))), zone = sub(".*_(Peri[a-z]+)_.*", "\\1", colnames(fcg)),
    male = grepl("Testes$", colnames(fcg)))
  pairs <- expand.grid(gene = names(CFN_5D_GENES), lipid = links$lipid, stringsAsFactors = FALSE)
  pairs <- data.frame(pairs["gene"], context = unname(CFN_5D_GENES[pairs$gene]), pairs["lipid"])
  at <- match(paste(pairs$gene, pairs$lipid), paste(links$gene, links$lipid)); pairs$link <- !is.na(at)
  pairs$r_FCG <- vapply(seq_len(nrow(pairs)), function(i) { k <- context(pairs[i, ])
    j <- which(profile$zone == k$zone & profile$male == k$male & profile$mouse %in% colnames(lipid)); stopifnot(length(j) == if (k$male) 22L else 21L)
    stats::cor(fcg[pairs$gene[i], j], lipid[pairs$lipid[i], profile$mouse[j]]) }, 0)
  stopifnot("Figure 5D and the FCG correlations disagree" = max(abs(links$r_new[at] - pairs$r_FCG)[pairs$link]) < 1e-9)
  cfn_network("Figure 5D", pairs, data, function(p) as.matrix(data$input$rna_data[[context(p)$zone]])[, data$mice$mouse_id], pairs$gene,
    function(p) data$male == context(p)$male, CFN_R_5D, CFN_R_5D)
}

cfn_run <- function(args = commandArgs(TRUE)) {
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args))) stop("Usage: cf453_fcg_networks.R --output=FRESH_DIR | --validate-only", call. = FALSE)
  if (!validate) { output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
    if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE) }
  paths <- cfn_paths(); stopifnot(all(file.exists(paths)))
  data <- gls_load(paths)
  selected <- utils::read.csv(paths[["selected_genes"]])
  stopifnot("The joint selection no longer has 111 genes" = nrow(selected) == 111L)
  if (validate) CFN_DRAWS <<- 99L
  networks <- list(cfn_figure3c(data, paths), cfn_figure5d(data, paths)); part <- function(what) do.call(rbind, lapply(networks, `[[`, what))
  options(width = 220); print(part("summary"), row.names = FALSE, digits = 3); print(part("change"), row.names = FALSE, digits = 3)
  if (validate) return(invisible(TRUE))
  tables <- list(zonation_t_by_diet = cfn_zonation(data, selected), network_pairs = part("pairs"), network_summary = part("summary"), network_change_between_diets = part("change"))
  dir.create(file.path(output, "tables"), recursive = TRUE)
  for (name in names(tables)) utils::write.csv(tables[[name]], file.path(output, "tables", paste0(name, ".csv")), row.names = FALSE)
  used <- paths[c("lipids", "edges", "hepatocytes", "fcg_zonation", "fcg_lipids", "selected_genes", "figure3_edges", "figure3_correlations",
    paste0("figure5d_", names(CFN_5D_GENES)))]
  utils::write.csv(analysis_portable_manifest(data.frame(role = names(used), path = unname(used),
    sha256 = vapply(used, digest::digest, "", file = TRUE, algo = "sha256"))), file.path(output, "input_sha256.csv"), row.names = FALSE)
  message("Wrote the tables of Figures S19H to S19P to ", output)
}

if (sys.nframe() == 0L) cfn_run()
