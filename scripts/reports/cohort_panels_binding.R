# Figure S6E and Table S7. Replay the published AR and ERα control liver ChIP peaks.
binding_peak_ranges <- function(file, chain) {
  bed <- utils::read.delim(gzfile(file), header = FALSE, skip = 1L, stringsAsFactors = FALSE)
  stopifnot(ncol(bed) >= 3L, nrow(bed) > 0L, !anyNA(bed[1:3]), all(bed[[2L]] >= 0), all(bed[[3L]] > bed[[2L]]))
  mm9 <- GenomicRanges::GRanges(bed[[1L]], IRanges::IRanges(bed[[2L]] + 1L, bed[[3L]]))
  lifted <- rtracklayer::liftOver(mm9, chain)
  mm10 <- GenomicRanges::reduce(unlist(lifted))
  list(ranges = mm10, n_input = length(mm9), n_lifted = sum(lengths(lifted) > 0L), n_reduced = length(mm10))
}

binding_overlap <- function(paths) {
  genes <- rtracklayer::import(paths[["gtf"]], feature.type = "gene")
  stopifnot(length(genes) > 0L, !anyNA(genes$gene_name))
  # Use every annotated locus for each symbol and clip the flanks at coordinate one.
  ranges <- GenomicRanges::GRanges(GenomicRanges::seqnames(genes),
    IRanges::IRanges(pmax(1L, BiocGenerics::start(genes) - 10000L), BiocGenerics::end(genes) + 10000L),
    gene_name = genes$gene_name)
  chain_file <- tempfile("mm9_mm10_", fileext = ".chain")
  on.exit(unlink(chain_file))
  writeLines(readLines(gzfile(paths[["chain"]])), chain_file)
  chain <- rtracklayer::import.chain(chain_file)
  peaks <- list(AR = binding_peak_ranges(paths[["ar"]], chain), ERa = binding_peak_ranges(paths[["era"]], chain))
  occupied_genes <- lapply(peaks, function(x) unique(ranges$gene_name[IRanges::overlapsAny(ranges, x$ranges)]))
  audit <- dplyr::bind_rows(lapply(peaks, function(x) as.data.frame(x[c("n_input", "n_lifted", "n_reduced")])),
    .id = "receptor")

  saved <- new.env(parent = emptyenv())
  load(paths[["fcg-reference"]], envir = saved)
  effects <- saved$ttop_full_list[["Testes vs Ovaries"]][["Hepatocytes"]]
  msp_require(effects, c("logFC", "t_Hepatocytes", "adj.P.Val"), "ID")
  stopifnot(nrow(effects) == 20123L, all(is.finite(effects$adj.P.Val)),
    sum(effects$adj.P.Val < .05) == 4103L)
  table <- data.frame(gene = effects$ID, logFC_testes_vs_ovaries = effects$logFC, t = effects$t_Hepatocytes,
    adj_P = effects$adj.P.Val, bias = ifelse(effects$adj.P.Val >= .05, "none",
      ifelse(effects$logFC > 0, "male", "female")), matched = effects$ID %in% ranges$gene_name)
  table$AR_site <- ifelse(table$matched, table$gene %in% occupied_genes$AR, NA)
  table$ERa_site <- ifelse(table$matched, table$gene %in% occupied_genes$ERa, NA)

  matched <- table[table$matched, ]
  sets <- list(all = rep(TRUE, nrow(matched)), male = matched$bias == "male", female = matched$bias == "female",
    sexbiased = matched$bias != "none")
  statistics <- dplyr::bind_rows(lapply(names(peaks), function(receptor) {
    has_site <- matched[[paste0(receptor, "_site")]]
    dplyr::bind_rows(lapply(names(sets), function(group) {
      members <- sets[[group]]
      contingency <- base::table(factor(members, levels = c(TRUE, FALSE)), factor(has_site, levels = c(TRUE, FALSE)))
      data.frame(receptor = receptor, set = group, n = sum(members), n_site = sum(has_site[members]),
        pct = 100 * mean(has_site[members]), fold = mean(has_site[members]) / mean(has_site),
        fisher_p = if (group == "all") NA_real_ else stats::fisher.test(contingency)$p.value)
    }))
  }))
  list(table = table, statistics = statistics, peak_audit = audit)
}

binding_overlap_panel <- function(result) {
  s <- result$statistics
  s$set <- factor(s$set, levels = c("all", "male", "female", "sexbiased"))
  s$facet <- factor(s$receptor, levels = c("AR", "ERa"), labels = c("AR", "ERα"))
  s$effect_label <- ifelse(s$set == "all", sprintf("%.1f%%", s$pct), sprintf("%.1f%%\n%.2f×", s$pct, s$fold))
  significant <- s[s$set != "all", ]
  # msp_p_plotmath() rather than a second copy of the same construct here: this one wrote the
  # exponent as plotmath "10^-51", which R draws at 0.7 em - 4.5 pt against the 6.4 pt these rotated
  # labels are given - and which Illustrator opens as loose pieces (24 December 2026).
  significant$p_label <- msp_p_plotmath(significant$fisher_p)
  colors <- get_color_palette("gonadal")
  plot <- ggplot2::ggplot(s, ggplot2::aes(set, pct, fill = set)) +
    ggplot2::geom_hline(data = s[s$set == "all", ], ggplot2::aes(yintercept = pct),
      linewidth = .25, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_col(width = .67) +
    ggplot2::geom_text(ggplot2::aes(label = effect_label), vjust = -.18, lineheight = .94,
      family = manuscript_panel_font, size = 7 / ggplot2::.pt) +
    ggplot2::geom_text(data = significant, ggplot2::aes(y = 2, label = p_label), parse = TRUE,
      angle = 90, hjust = 0, colour = "white", family = manuscript_panel_font, size = 6.4 / ggplot2::.pt) +
    ggplot2::facet_wrap(~facet, nrow = 1) +
    ggplot2::scale_fill_manual(values = c(all = "grey65", male = colors[["Testes"]], female = colors[["Ovaries"]],
      sexbiased = "grey32"), guide = "none") +
    ggplot2::scale_x_discrete(labels = c(all = "All expressed", male = "Male-biased",
      female = "Female-biased", sexbiased = "All sex-biased")) +
    ggplot2::scale_y_continuous(breaks = seq(0, 60, 20),
      expand = ggplot2::expansion(mult = c(0, .2))) +
    ggplot2::labs(y = "Genes with a binding site (%)", x = NULL) + msp_theme() +
    ggplot2::theme(strip.background = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"), axis.text.x = ggplot2::element_text(size = 7))
  msp_panel(plot, list(enrichment = result$statistics, peak_audit = result$peak_audit), 175, 59)
}

binding_cohort_panels <- function(input, panels, overrides = character()) {
  files <- c(ar = "kkzl_183_3_rd_v_pool_1_glitr.gz", era = "kkzl_183_1_rd_v_pool_p5_glitr.gz",
    gtf = "gencode.vM23.annotation.gtf.gz", chain = "mm9ToMm10.over.chain.gz")
  paths <- c(cohort_paths(input, files, overrides), "fcg-reference" = analysis_current(
    "02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData"))
  paths[] <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  stopifnot(!any(dir.exists(paths)))
  sources <- c(stats::setNames(paste0("https://www.ebi.ac.uk/biostudies/files/E-MTAB-805/", files[c("ar", "era")]),
    c("ar", "era")), gtf = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M23/gencode.vM23.annotation.gtf.gz",
    chain = "https://hgdownload.soe.ucsc.edu/goldenPath/mm9/liftOver/mm9ToMm10.over.chain.gz")
  provenance <- data.frame(path = unname(paths), resolved_path = unname(paths), source_url = unname(sources[names(paths)]),
    sha256 = unname(vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    sha256_scope = "file_bytes", verification = "direct_file_bytes")
  comparison <- binding_overlap(paths)
  print(comparison$statistics, row.names = FALSE)
  list(panels = list(S6E = binding_overlap_panel(comparison)), tables = list(TableS7_AR_ERa_binding_overlap = comparison$table),
    section = "02_gonadal_sex_and_hepatocyte_gene_expression", provenance = provenance,
    panel_inputs = data.frame(panel = panels, input = names(paths), path = unname(paths)),
    title = "Liver AR and ERα binding-site overlap",
    description = "Uses the E-MTAB-805 wild-type liver peaks, UCSC mm9-to-mm10 chain and GENCODE M23 gene bodies with 10 kb flanks.")
}
