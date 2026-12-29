# Independent XO minus XX liver lipid effects and their FCG chromosome matches.
xo_curated_lipids <- function(path, mode, normalization) {
  member <- sprintf("Normalized_%s/Normalized-%s_curated.txt", normalization, normalization)
  # The repository tracks the curated members as plain text under
  # ../misc/data/metabolomics/xx_vs_xo_20260619/<archive name>/; an original MS-DIAL zip is still accepted.
  if (dir.exists(path)) {
    lines <- readLines(file.path(path, member), warn = FALSE)
  } else {
    # Let readLines open the member itself: reading a whole member from a
    # connection pre-opened with open = "rt" fails with "seek not enabled" on
    # some R builds.
    connection <- unz(path, member)
    on.exit(close(connection), add = TRUE)
    lines <- readLines(connection, warn = FALSE)
  }
  groups <- strsplit(lines[1L], "\t", fixed = TRUE)[[1L]]
  data <- utils::read.delim(text = lines[-seq_len(4L)], check.names = FALSE, quote = "")
  msp_require(data, c("Metabolite name", "Alignment ID", "Ontology"), "Alignment ID")
  stopifnot(length(groups) <= ncol(data), !anyDuplicated(names(data)))
  columns <- which(groups %in% c("XX", "XO", "QC"))
  roster <- data.frame(sample = names(data)[columns], karyotype = groups[columns])
  counts <- table(factor(roster$karyotype, levels = c("XX", "XO", "QC")))
  stopifnot(identical(as.integer(counts), c(10L, 14L, 9L)))
  keep <- !startsWith(data$Ontology, "IS") & !startsWith(data[["Metabolite name"]], "IS:")
  features <- data.frame(lipid = data[["Metabolite name"]], class = data$Ontology, mode = mode,
    alignment_id = data[["Alignment ID"]], mean_qc = rowMeans(data[roster$sample[roster$karyotype == "QC"]]),
    data[roster$sample], check.names = FALSE)[keep, ]
  msp_require(features, c("lipid", "class", "mean_qc"))
  stopifnot(!anyNA(features[c("lipid", "class")]), all(nzchar(features$lipid)), all(is.finite(features$mean_qc)))
  list(roster = roster, features = features)
}

# The Workflow 49 compounds of the XO run (22 Dec 2026, task 30 option 1): one ion per compound,
# both modes merged, duplicates and co-eluting same-formula ions folded, named by the Workflow 50
# crosswalk. Both normalisations take exactly these ions from their curated export.
XO_EXPERIMENT <- "xx_vs_xo_20260619"
xo_workflow49 <- function(path = file.path("data/metabolomics", paste0(XO_EXPERIMENT, "_merged.csv"))) {
  x <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, colClasses = c(alignment_id = "character"))
  msp_require(x, c("lipid", "class", "ion_mode", "alignment_id"), "lipid")
  x$key <- paste(x$ion_mode, x$alignment_id)
  stopifnot(!anyDuplicated(x$key))
  x
}

xo_lipid_fit <- function(paths, normalization) {
  neg <- xo_curated_lipids(paths[["xo-neg"]], "neg", normalization)
  pos <- xo_curated_lipids(paths[["xo-pos"]], "pos", normalization)
  stopifnot(identical(neg$roster, pos$roster))
  w49 <- xo_workflow49(paths[["workflow49"]])
  features <- dplyr::bind_rows(neg$features, pos$features)
  i <- match(w49$key, paste(features$mode, features$alignment_id))
  if (anyNA(i)) stop("Workflow 49 XO ions missing from the ", normalization, " exports", call. = FALSE)
  features <- features[i, ]
  features$msdial_name <- features$lipid
  features$lipid <- w49$lipid
  features$class <- w49$class
  rownames(features) <- NULL
  if (normalization == "TIC") {
    # the Workflow 49 table carries the TIC values of the chosen ion
    s <- intersect(names(w49), neg$roster$sample[neg$roster$karyotype != "QC"])
    stopifnot(length(s) == 24L, max(abs(as.matrix(w49[s]) - as.matrix(features[s])) /
      pmax(1, abs(as.matrix(w49[s])))) < 1e-6)
  }
  roster <- transform(neg$roster, used_in_fit = karyotype != "QC")
  samples <- roster[roster$used_in_fit, ]
  values <- as.matrix(features[samples$sample])
  rownames(values) <- features$lipid
  karyotype <- factor(samples$karyotype, levels = c("XX", "XO"))
  design <- stats::model.matrix(~ karyotype)
  stopifnot(identical(colnames(values), samples$sample), all(is.finite(values)), all(values > 0))
  fit <- limma::eBayes(limma::lmFit(log2(values), design))
  table <- followup_fit_table(fit, "karyotypeXO", "lipid")
  stopifnot(identical(table$lipid, features$lipid))
  list(table = table, features = features[c("lipid", "msdial_name", "class", "mode", "alignment_id", "mean_qc")], roster = roster)
}

xo_fcg_lipid_matches <- function(tic, bmis, path) {
  object <- new.env(parent = emptyenv())
  load(path, envir = object)
  f <- object$ttop_full_list[["XY vs XX"]][["XY vs XX"]]
  msp_require(f, c("ID", "t", "P.Value"), "ID")
  table <- tic$table
  stopifnot(identical(table$lipid, tic$features$lipid), identical(tic$roster, bmis$roster))
  names(table)[names(table) == "logFC"] <- "logFC_XO_vs_XX"
  table$class <- tic$features$class
  table$mode <- tic$features$mode
  b <- match(table$lipid, bmis$table$lipid)
  table$t_BMIS <- bmis$table$t[b]
  table$P.Value_BMIS <- bmis$table$P.Value[b]
  # The Workflow 50 crosswalk name in the FCG matrix's CLASS(chains) form: the FCG lipid when RT
  # confirms it is the same peak, otherwise the run's own name, which matches nothing in FCG.
  table$lipid_fcg <- lipid_crosswalk_names(XO_EXPERIMENT, table$lipid, matrix = TRUE)
  i <- match(table$lipid_fcg, f$ID)
  table$fcg_t_XY_vs_XX <- f$t[i]
  table$fcg_P_XY_vs_XX <- f$P.Value[i]
  table[c("lipid", "class", "mode", "logFC_XO_vs_XX", "t", "P.Value", "adj.P.Val", "t_BMIS",
    "P.Value_BMIS", "lipid_fcg", "fcg_t_XY_vs_XX", "fcg_P_XY_vs_XX")]
}

xo_lipid_panel <- function(table, tic) {
  points <- table[!is.na(table$fcg_t_XY_vs_XX), ]
  points <- points[!duplicated(points$lipid_fcg), ]
  points$direction <- ifelse(points$P.Value >= .05, "Other", ifelse(points$t > 0, "XO", "XX"))
  points <- points[order(points$direction != "Other"), ]
  overall <- stats::cor.test(points$t, points$fcg_t_XY_vs_XX, method = "spearman", exact = FALSE)
  within <- function(x) stats::ave(x, points$class, FUN = function(v) v - mean(v))
  centred <- stats::cor.test(within(points$t), within(points$fcg_t_XY_vs_XX), method = "spearman", exact = FALSE)
  summary <- data.frame(n_tested = nrow(table), n_matched = nrow(points), n_XO = sum(tic$roster$karyotype == "XO"),
    n_XX = sum(tic$roster$karyotype == "XX"), n_XO_nominal = sum(table$P.Value < .05),
    n_XO_BH = sum(table$adj.P.Val < .05), min_XO_BH = min(table$adj.P.Val),
    n_nominal_both = sum(points$P.Value < .05 & points$fcg_P_XY_vs_XX < .05),
    rho = unname(overall$estimate), rho_p = overall$p.value,
    class_centred_rho = unname(centred$estimate), class_centred_p = centred$p.value)
  annotation <- sprintf("\u03c1 = %.2f (%d lipids)\nClass-centred \u03c1 = %.2f\nXO vs XX: %d of %d at BH q < 0.05",
    summary$rho, summary$n_matched, summary$class_centred_rho, summary$n_XO_BH, summary$n_tested)
  palette <- get_color_palette("allosome")
  plot <- ggplot2::ggplot(points, ggplot2::aes(fcg_t_XY_vs_XX, t, colour = direction)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey65", linewidth = .25) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey65", linewidth = .25) +
    ggplot2::geom_point(size = .55, stroke = 0) +
    ggplot2::annotate("text", x = Inf, y = -Inf, label = annotation, hjust = 1.04, vjust = -.2,
      family = manuscript_panel_font, size = 6.5 / ggplot2::.pt, lineheight = 1) +
    ggplot2::scale_colour_manual(values = c(Other = "grey70", XX = palette[["XX"]], XO = palette[["XY"]]),
      breaks = c("XX", "XO"), labels = c("Higher in XX", "Higher in XO"), name = NULL) +
    ggplot2::labs(x = "FCG chromosome t (XY \u2212 XX)", y = "Female liver t (XO \u2212 XX)") +
    msp_theme(8) + ggplot2::theme(legend.position = "bottom") +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 1.7)))
  msp_panel(plot, list(points = points, summary = summary, sample_roster = tic$roster,
    selected_TIC_features = tic$features), 84, 62)
}

xo_cohort_panels <- function(input, panels, overrides = character()) {
  # Default input: the curated TIC and BMIS tables extracted from the two
  # MS-DIAL archives (../misc/data/metabolomics/xx_vs_xo_20260619; provenance in ../misc/data/metabolomics/xx_vs_xo_20260619/README.md).
  if (identical(input, ".")) input <- "../misc/data/metabolomics/xx_vs_xo_20260619"
  files <- c("xo-neg" = "raw/neg", "xo-pos" = "raw/pos")
  paths <- c(cohort_paths(input, files, overrides),
    "fcg-reference" = analysis_current("01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData"),
    workflow49 = file.path("data/metabolomics", paste0(XO_EXPERIMENT, "_merged.csv")),
    crosswalk = "../misc/data/metabolomics/lipid_crosswalk.csv")
  paths[] <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  hashed <- unlist(lapply(paths, function(path) if (dir.exists(path)) sort(list.files(path, recursive = TRUE, full.names = TRUE)) else path),
    use.names = FALSE)
  provenance <- data.frame(path = hashed, resolved_path = hashed,
    sha256 = unname(vapply(hashed, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    sha256_scope = "file_bytes", verification = "direct_file_bytes")
  tic <- xo_lipid_fit(paths, "TIC")
  bmis <- xo_lipid_fit(paths, "BMIS")
  if (!exists("lipid_crosswalk_names", mode = "function")) source("scripts/core/lipid_crosswalk.R")
  table <- xo_fcg_lipid_matches(tic, bmis, paths[["fcg-reference"]])
  panel <- xo_lipid_panel(table, tic)
  message("TIC XO comparison: ", panel$data$summary$n_tested, " tested lipids; ",
    panel$data$summary$n_matched, " matched to the FCG chromosome contrast.")
  list(panels = list(S1C = panel), tables = list(TableS5 = table[order(table$P.Value), ]),
    provenance = provenance, panel_inputs = data.frame(panel = panels, input = names(paths), path = unname(paths)),
    section = "01_gonadal_sex_and_hepatic_lipid_homeostasis", title = "XO versus XX liver lipidomics",
    description = c("The curated TIC headers give 14 XO and 10 XX sample identities and nine pooled QC injections.",
      "TIC limma fits and the saved Workflow 03 XY minus XX effects supply the scatter and primary table columns.",
      "Table S5 also reports the BMIS sensitivity fit."))
}
