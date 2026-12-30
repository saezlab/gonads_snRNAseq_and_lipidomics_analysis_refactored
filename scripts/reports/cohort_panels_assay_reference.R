# The upright page of assay_ko_proteomics_panel(), from which Figure 4E is redrawn on its side.
if (!exists("FIG4_PROTEIN_PAGE_PT")) FIG4_PROTEIN_PAGE_PT <- c(117, 122)
# FCG and GDX RNA, sorted-hepatocyte lipidomics and KO proteomics panels.
# fold_gene = TRUE (single-gene panels such as 6E): the coloured gene name moves
# from the label under the boxes into the y-axis title ("Cyp2c38 expression (max-normalised)").
# `top` is where the normalised data tops out: 1 when the scaling is to the maximum, which every
# panel uses today and which leaves this function's geometry exactly as it was. A panel may
# scale to the MINIMUM instead (min-normalised rather than max-normalised), because its perturbation raises the measurement rather than lowering it -
# dividing by the maximum would put the applied ceramide at 1 and squash the four vehicle wells
# onto the floor. Its data therefore runs to ~24, so the bracket, the limits and the breaks are
# expressed as fractions of `top` rather than of 1.
# `below` (Figure 4E: the three points at 0, signposted in the legend) is the animals in which the protein was not
# quantified at all. They are drawn as open markers on the zero line and are NOT in `points`, so
# they enter neither the boxes nor the test: the limma contrast was fitted without them, and a box
# that included them would describe a different set of animals from the p value printed above it.
# The marker is a shape, never a colour, because red and blue in these panels mean sex.
assay_scaled_box <- function(points, tests, colours, axis_title, width, height, italic = FALSE,
                             fold_gene = FALSE, top = 1, breaks = c(0, .5, 1) * top, below = NULL,
                             below_step = .09) {
  # A label already written as a bound keeps that form. The alternative for the first loading panel was its
  # exact blocked-limma FDR, 1.3e-18, which can only be set in a panel as a plotmath exponent, and
  # Illustrator opens plotmath as loose pieces - these panels are linked artwork, not images. The
  # exact FDR is given in the legend, where there is room to say what it is a test of.
  bound <- grepl("^p <", tests$label)
  p_label <- ifelse(bound, sprintf('italic(p) < "%s"', sub("^p < ", "", tests$label)),
    ifelse(tests$p_value < .001, msp_p_plotmath(tests$p_value),
      sprintf('italic(p) == "%s"', sub("^p = ", "", tests$label))))
  plot <- ggplot2::ggplot(points, ggplot2::aes(group, scaled, fill = facet)) +
    ggplot2::geom_boxplot(width = .62, outlier.shape = NA, linewidth = .2, median.linewidth = .2) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .08, height = 0, seed = 1L), shape = 16, size = 1) +
    msp_box_bracket(tests$facet, p_label, y = 1.14 * top, drop = .04 * top,
      size = if (any(tests$p_value < .001 & !bound)) 6.2 else 7) +
    ggplot2::scale_y_continuous(breaks = breaks, labels = msp_sparse_labels(range(breaks))) +
    ggplot2::coord_cartesian(ylim = c(0, 1.3 * top), clip = "off") +
    ggplot2::labs(x = NULL, y = axis_title) + msp_theme() + msp_box_format(colours, italic)
  if (!is.null(below) && nrow(below)) {
    # Spread evenly across the cell rather than jittered: there are only a handful of these and the
    # reader has to be able to count them, which a random offset cannot promise. Same 1 pt diameter
    # as the measured points, so the open centre is the only difference - "not detected", not "low".
    cell <- interaction(below$facet, below$group, drop = TRUE)
    nudge <- unsplit(lapply(split(seq_len(nrow(below)), cell),
      function(index) (seq_along(index) - (length(index) + 1) / 2) * below_step), cell)
    plot <- plot + ggplot2::geom_point(data = below, ggplot2::aes(group, scaled), inherit.aes = FALSE,
      position = ggplot2::position_nudge(x = nudge),
      shape = 21, fill = "white", colour = "black", size = 1, stroke = .2)
  }
  if (fold_gene) {
    stopifnot(length(colours) == 1L)
    mark <- if (italic) "***" else "**"
    plot <- plot + ggplot2::labs(y = sprintf("<span style='color:%s'>%s%s%s</span> %s", colours, mark, names(colours), mark,
      sub("\n", "<br>", axis_title, fixed = TRUE))) +
      msp_markdown_titles("y") + ggplot2::theme(strip.text = ggplot2::element_blank())
  }
  msp_panel(plot, c(list(points = points, tests = tests),
    if (!is.null(below) && nrow(below)) list(below_limit_of_detection = below)), width, height)
}

assay_ko_proteomics_panel <- function(path) {
  if (!exists("wp1_group_levels", mode = "function")) source("scripts/core/cyp2c38_models.R")
  if (!exists("wp1_pairing_protein", mode = "function")) source("scripts/core/cyp2c38_protein_pairing.R")
  paths <- wp1_pairing_paths()
  paths$matrix <- path
  protein <- wp1_pairing_protein(paths)
  # Drawn group by group, so the jitter of the points keeps its place.
  key <- protein$key[order(protein$key$group), ]
  points <- data.frame(sample = key$sample_id,
    facet = factor(key$sex, levels = c("F", "M"), labels = c("Female", "Male")),
    group = factor(key$genotype, levels = c("WT", "KO"), labels = c("+/+", "+/−")),
    intensity = 2^unname(protein$y["Cyp2c38", key$sample_id]))
  points$measured <- !is.na(points$intensity)
  measured <- points$intensity[points$measured]
  stopifnot(!anyDuplicated(points$sample), all(is.finite(measured) & measured >= 0), max(measured) > 0)
  points$scaled <- points$intensity / max(measured)

  comparisons <- c(Female = "Female_KO - Female_WT", Male = "Male_KO - Male_WT")
  stats <- cohort_csv(path)
  stats <- stats[which(stats$gene == "Cyp2c38"), ]
  tests <- data.frame(comparison = unname(comparisons),
    facet = factor(c("Female", "Male"), levels = c("Female", "Male")),
    p_value = c(stats$female_KO_vs_WT_p, stats$male_KO_vs_WT_p))
  stopifnot(nrow(tests) == 2L, all(tests$p_value > 0 & tests$p_value <= 1))
  tests$label <- sprintf("p = %.2g", tests$p_value)
  # The three animals in which CYP2C38 was not quantified. Until 25 December 2026 the panel simply
  # left them out, so it drew six of the nine male +/- mice with nothing to say the other three
  # were the ones in which the protein had disappeared - the strongest observation in the panel.
  # They are now drawn on the zero line, and nowhere else: the boxes and
  # the p value stay the six measured male +/- animals the limma contrast was fitted on. Putting
  # them in the box instead would move the male +/- lower hinge from 0.2198 to 0 and the mean from
  # 0.2246 to 0.1497, and the picture and the statistic would then describe different animals.
  # Zero is on the axis already (the scale runs 0 to 1.3), so nothing about the geometry changes.
  below <- points[!points$measured, , drop = FALSE]
  below$scaled <- 0
  stopifnot(
    "CYP2C38 is not quantified in some number of animals other than three" = nrow(below) == 3L,
    "An animal without a CYP2C38 measurement is not a male +/-" =
      all(below$facet == "Male") & all(below$group == levels(points$group)[2L]),
    "A CYP2C38 animal drawn at zero is also in the boxes" =
      !any(below$sample %in% points$sample[points$measured]),
    # The lowest measured animal is 0.1506 of the maximum, so an open marker on the zero line
    # cannot be mistaken for the bottom of the measured range.
    "A measured CYP2C38 animal sits on the zero line" = min(points$scaled[points$measured]) > .05)
  result <- assay_scaled_box(points[points$measured, ], tests,
    stats::setNames(unname(get_color_palette("gonadal")[c("Ovaries", "Testes")]), names(comparisons)),
    # This upright form is what Figure 4E is redrawn from, lying on its side, by assay_protein_flat()
    # in cohort_panels_flat_box.R.
    "**CYP2C38** protein<br>(max-normalised)", msp_page_mm(FIG4_PROTEIN_PAGE_PT[[1L]]),
    msp_page_mm(FIG4_PROTEIN_PAGE_PT[[2L]]),
    below = below[, c("sample", "facet", "group", "scaled")], below_step = .2)
  # The sexes are named by symbol (James, 29 December 2026), drawn in strokes where the words stood.
  symbols <- lapply(c("Female", "Male"), function(sex) {
    drawn <- msp_sex_symbol(tolower(sex), grid::unit(.5, "npc"), grid::unit(-19, "bigpts"),
      get_color_palette("gonadal")[[c(Female = "Ovaries", Male = "Testes")[[sex]]]])
    drawn$data <- data.frame(facet = factor(sex, levels = c("Female", "Male")))
    drawn
  })
  result$plot <- result$plot + msp_markdown_titles("y") + symbols + ggplot2::facet_wrap(ggplot2::vars(facet), nrow = 1,
    strip.position = "bottom", labeller = ggplot2::as_labeller(c(Female = "&nbsp;", Male = "&nbsp;")))
  result$data$sample_qc <- points[, c("sample", "facet", "group", "measured")]
  result
}

# The curated exports are tracked under ../misc/data/metabolomics/<experiment>/raw/<mode>/;
# the original core-facility tar (one zip per ion mode) is still accepted.
SORTED_DELIVERIES <- c(metabolites = "../misc/data/metabolomics/sorted_hepatocytes_metab_exp1_20261103/raw",
  lipids = "../misc/data/metabolomics/sorted_hepatocytes_exp1_20261106/raw")

sorted_input_files <- function(paths) {
  unlist(lapply(paths, function(path) {
    if (dir.exists(path)) sort(list.files(path, recursive = TRUE, full.names = TRUE)) else path
  }), use.names = FALSE)
}

cohort_file_provenance <- function(paths) {
  files <- sorted_input_files(paths)
  data.frame(path = files, resolved_path = files,
    sha256 = unname(vapply(files, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    sha256_scope = "file_bytes", verification = "direct_file_bytes")
}

assay_sorted_fraction_lines <- function(path, mode = "neg", export = "RawData/RawData_curated_raw.txt") {
  if (dir.exists(path)) return(readLines(file.path(path, mode, export), warn = FALSE))
  if (!endsWith(path, ".tar")) return(readLines(path, warn = FALSE))
  archive_dir <- tempfile("sorted_lipids_")
  dir.create(archive_dir)
  on.exit(unlink(archive_dir, recursive = TRUE), add = TRUE)
  members <- utils::untar(path, list = TRUE)
  member <- grep(paste0("^([a-zA-Z0-9_]+)/\\1_", mode, "\\.zip$"), members, value = TRUE, perl = TRUE)
  stopifnot(length(member) == 1L)
  status <- utils::untar(path, files = member, exdir = archive_dir)
  zip <- file.path(archive_dir, member)
  stopifnot(status == 0L, file.exists(zip))
  # Extract the member to a file: some R builds cannot stream a zip member
  # through unz() ("seek not enabled for this connection").
  extracted <- utils::unzip(zip, files = export, exdir = archive_dir)
  stopifnot(length(extracted) == 1L, file.exists(extracted))
  readLines(extracted, warn = FALSE)
}

SORTED_EXPERIMENT <- "sorted_hepatocytes_exp1_20261106"

assay_sorted_lipid_panel <- function(path, reference) {
  raw <- sub("\r$", "", assay_sorted_fraction_lines(path))
  input <- utils::read.delim(text = raw[-seq_len(4L)], check.names = FALSE, quote = "")
  msp_require(input, c("Metabolite name", "Ontology"))
  samples <- grep("^[0-9]+_M[0-9]+_P[CP]$", names(input), value = TRUE)
  qc <- grep("^QC", names(input), value = TRUE)
  mouse <- as.integer(sub("^[0-9]+_M([0-9]+)_.*$", "\\1", samples))
  zone <- sub("^.*_(P[CP])$", "\\1", samples)
  stopifnot(length(samples) == 20L, length(qc) == 8L, setequal(mouse, 1:10),
    setequal(zone, c("PC", "PP")), all(table(mouse, zone) == 1L))
  # Which feature is which compound is Workflow 49's decision, not a name match (gap B, 22 December
  # 2026). Until now the fit ran on 491 features deduplicated by annotation name alone, which kept
  # co-eluting ions of one compound apart and dropped the lower-QC ion of a shared name without
  # checking retention time. It now runs on the negative-mode features Workflow 49 kept, named
  # through the Workflow 50 crosswalk, so the sorted lipidome is read exactly like every other
  # lipidome in the paper. The archive is still the source of the raw areas: Workflow 49 covers the
  # TIC normalisation alone, and this panel needs the raw areas.
  msp_require(input, "Alignment ID")
  ledger <- utils::read.csv(file.path("../misc/data/metabolomics", SORTED_EXPERIMENT, paste0(SORTED_EXPERIMENT, "_feature_ledger.csv")),
    stringsAsFactors = FALSE, colClasses = c(alignment_id = "character"))
  ledger <- ledger[ledger$ion_mode == "neg", ]
  at <- match(as.character(input[["Alignment ID"]]), ledger$alignment_id)
  stopifnot(!anyNA(at))
  kept <- ledger$fate[at] == "kept"
  features <- input[kept, , drop = FALSE]
  if (!exists("lipid_crosswalk_names", mode = "function")) source("scripts/core/lipid_crosswalk.R")
  features$lipid_name <- lipid_crosswalk_names(SORTED_EXPERIMENT, ledger$reported_as[at][kept])
  matrix <- log2(as.matrix(features[samples]))
  rownames(matrix) <- features$lipid_name
  stopifnot(nrow(matrix) > 0L, all(is.finite(matrix)))
  centred <- sweep(matrix, 2L, apply(matrix, 2L, stats::median))
  pooled <- vapply(1:10, function(id) rowMeans(centred[, mouse == id, drop = FALSE]), numeric(nrow(matrix)))
  rownames(pooled) <- rownames(matrix)
  colnames(pooled) <- paste0("M", 1:10)
  sex <- factor(ifelse(1:10 <= 5L, "male", "female"), levels = c("female", "male"))
  fit <- limma::eBayes(limma::lmFit(pooled, stats::model.matrix(~ sex)))
  effects <- followup_fit_table(fit, "sexmale", "lipid")
  # Carry the feature back to the raw export as well as to the crosswalk: the crosswalk name is
  # what the paper reads a lipid by, but a reader of Table S3c needs the MS-DIAL annotation and the
  # alignment ID to find the row in RawData_curated_raw.txt and in the Workflow 49 ledger.
  rows <- match(effects$lipid, features$lipid_name)
  stopifnot(!anyNA(rows))
  effects$class <- features$Ontology[rows]
  effects$metabolite_name <- features[["Metabolite name"]][rows]
  effects$alignment_id <- as.character(features[["Alignment ID"]][rows])
  # The fit is already keyed by the Workflow 50 crosswalk name (22 Dec 2026, task 30 option 1 and
  # gap B), so the FCG counterpart is a direct name match against the saved FCG matrix. A compound
  # with no FCG peak stays unmatched. Before: name rewrite, then a per-ion ledger lookup.
  effects$lipid_fcg <- effects$lipid
  env <- new.env(parent = emptyenv())
  load(reference, envir = env)
  fcg <- env$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
  msp_require(fcg, c("logFC", "t", "adj.P.Val"), "ID")
  matched <- match(effects$lipid_fcg, fcg$ID)
  effects$fcg_logFC <- fcg$logFC[matched]
  effects$fcg_t <- fcg$t[matched]
  effects$fcg_adj.P.Val <- fcg$adj.P.Val[matched]
  points <- effects[!is.na(effects$fcg_t) & !is.na(effects$lipid_fcg) & !duplicated(effects$lipid_fcg), ]
  significant <- points$fcg_adj.P.Val < .05
  stopifnot(nrow(points) > 1L, any(significant), !anyNA(significant))
  summary <- data.frame(matched_lipids = nrow(points), fcg_bh_lipids = sum(significant),
    spearman_rho = stats::cor(points$fcg_t, points$t, method = "spearman"),
    same_direction = sum(sign(points$t[significant]) == sign(points$fcg_t[significant])))
  summary$same_direction_pct <- 100 * summary$same_direction / summary$fcg_bh_lipids
  points$direction <- ifelse(!significant, "Other", ifelse(points$fcg_t > 0, "Testes", "Ovaries"))
  points$fcg_t_display <- pmax(-20, pmin(20, points$fcg_t))
  points <- points[order(points$direction != "Other"), ]
  colours <- c(get_color_palette("gonadal"), Other = "grey75")
  plot <- ggplot2::ggplot(points, ggplot2::aes(fcg_t_display, t, colour = direction)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = "grey65") +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25, colour = "grey65") +
    ggplot2::geom_point(size = .8, stroke = 0) +
    ggplot2::scale_colour_manual(values = colours, breaks = c("Ovaries", "Testes"),
      labels = c("Female-biased", "Male-biased"), name = "FCG") +
    ggplot2::labs(x = "FCG whole-liver t (testes − ovaries)", y = "Sorted hepatocytes t (male − female)",
      subtitle = sprintf("Spearman ρ = %.2f  •  %d matched lipids", summary$spearman_rho, summary$matched_lipids),
      caption = sprintf("%.0f%% agree in direction among %d FCG BH-significant lipids",
        summary$same_direction_pct, summary$fcg_bh_lipids)) + msp_theme() +
    ggplot2::theme(legend.position = "bottom", plot.caption = ggplot2::element_text(hjust = 0, size = 6.4),
      plot.subtitle = ggplot2::element_text(size = 7))
  roster <- data.frame(sample = samples, mouse = paste0("M", mouse), zone = zone, sex = sex[mouse])
  message("Sorted lipids: ", nrow(matrix), " species × ", ncol(matrix), " fractions (",
    paste(utils::head(samples, 4L), collapse = ", "), ")")
  msp_panel(plot, list(points = points, summary = summary, sorted_lipid_effects = effects, roster = roster), 79, 69)
}

# Table S3c from the Figure S1H fit. The column names and the row order (ascending sorted-hepatocyte
# p-value) are those the table has carried since it was first tracked, so that a copy already
# exported by hand differs from this one in its rows and not in how it reads; `logFC` keeps the
# explicit name it was given there, because the sign of this column is the whole point of the table.
# `lipid` is now the Workflow 50 crosswalk name, which is also what the FCG match is made on, so
# `lipid_fcg` repeats it; `metabolite_name` and `alignment_id` are added because the crosswalk name
# alone no longer identifies the row in the MS-DIAL export.
sorted_lipid_sex_bias_table <- function(effects) {
  columns <- c("lipid", "lipid_fcg", "metabolite_name", "alignment_id", "class",
    "logFC", "t", "P.Value", "adj.P.Val", "fcg_logFC", "fcg_t", "fcg_adj.P.Val")
  msp_require(effects, columns)
  table <- effects[order(effects$P.Value), columns]
  names(table)[names(table) == "logFC"] <- "logFC_male_vs_female"
  rownames(table) <- NULL
  table
}

assay_receptor_panel <- function(path) {
  receptors <- c("Ghr", "Esr1", "Ar", "Esr2", "Gper1")
  cell_types <- c("Hepatocytes", "Endothelial cells", "Stellate cells", "Immune cells", "Cholangiocytes")
  object <- readRDS(path)
  metadata <- object[[]]
  counts <- SeuratObject::LayerData(object[["RNA"]], layer = "counts")
  rm(object)
  msp_require(metadata, c("cell_type", "gonadal_type"), c("sample_name", "cell_type"))
  stopifnot(identical(rownames(metadata), colnames(counts)), all(receptors %in% rownames(counts)),
    setequal(metadata$cell_type, cell_types), all(Matrix::colSums(counts) > 0),
    setequal(metadata$gonadal_type, c("Ovaries", "Testes")))
  group_n <- table(metadata$cell_type, factor(metadata$gonadal_type, levels = c("Ovaries", "Testes")))
  stopifnot(all(group_n[, "Ovaries"] == 21L), all(group_n[, "Testes"] == 22L))
  cpm <- edgeR::cpm(counts)[receptors, , drop = FALSE]
  rm(counts)
  points <- data.frame(pseudobulk = rep(colnames(cpm), each = length(receptors)),
    gene = factor(rep(receptors, ncol(cpm)), levels = receptors), cpm = as.vector(cpm))
  points <- cbind(points, metadata[points$pseudobulk, c("sample_name", "cell_type", "gonadal_type")])
  points$cell_type <- factor(points$cell_type, levels = cell_types)
  points$gonadal_type <- factor(points$gonadal_type, levels = c("Ovaries", "Testes"))
  summarise_cpm <- function(data) {
    dplyr::summarise(data, n_mice = dplyr::n(), mean_cpm = mean(cpm), sd_cpm = stats::sd(cpm),
      median_cpm = stats::median(cpm), .groups = "drop")
  }
  by_sex <- summarise_cpm(dplyr::group_by(points, cell_type, gonadal_type, gene))
  combined <- dplyr::mutate(summarise_cpm(dplyr::group_by(points, cell_type, gene)), gonadal_type = "All")
  table <- dplyr::bind_rows(combined, dplyr::mutate(by_sex, gonadal_type = as.character(gonadal_type)))
  table <- table |>
    dplyr::select(cell_type, gonadal_type, gene, n_mice, mean_cpm, sd_cpm, median_cpm) |>
    dplyr::arrange(cell_type, factor(gonadal_type, levels = c("All", "Ovaries", "Testes")), gene) |>
    dplyr::mutate(dplyr::across(c(mean_cpm, sd_cpm, median_cpm), ~signif(.x, 4L)))
  plot <- ggplot2::ggplot(points, ggplot2::aes(gene, cpm + .1, colour = gonadal_type)) +
    ggplot2::geom_errorbar(data = by_sex, ggplot2::aes(y = mean_cpm + .1, ymin = mean_cpm + .1, ymax = mean_cpm + .1),
      position = ggplot2::position_dodge(width = .75), width = .55, linewidth = .4) +
    ggplot2::geom_point(position = ggplot2::position_jitterdodge(jitter.width = .22, dodge.width = .75, seed = 1L),
      size = .65, alpha = .75) +
    ggplot2::facet_grid(cols = ggplot2::vars(cell_type)) +
    ggplot2::scale_colour_manual(values = get_color_palette("gonadal"), name = NULL) +
    ggplot2::scale_y_log10(breaks = c(.1, 1, 10, 100, 1e3, 1e4), labels = c("0", "1", "10", "100", "1,000", "10,000")) +
    ggplot2::labs(x = NULL, y = "Counts per million") + msp_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, face = "italic"),
      strip.background = ggplot2::element_blank(), legend.position = "top")
  message("Receptor CPM: ", ncol(cpm), " cell-type pseudobulks (",
    paste(utils::head(colnames(cpm), 3L), collapse = ", "), ")")
  list(panel = msp_panel(plot, list(points = points, means = by_sex), 150, 56), table = table)
}

assay_growth_hormone_panel <- function(fcg, gdx) {
  fits <- followup_adult_liver_fits(followup_hepatocyte_counts(fcg), followup_hepatocyte_counts(gdx))
  genes <- c("Cux2", "Bcl6", "Stat5a", "Stat5b")
  terms <- c("FCG gonadal bias", "Male gonadectomy")
  points <- dplyr::bind_rows(lapply(seq_along(terms), function(i) {
    fit <- fits[[i]]
    rows <- match(genes, fit$gene)
    stopifnot(!anyNA(rows))
    dplyr::mutate(fit[rows, ], contrast = terms[i])
  }))
  points$gene <- factor(points$gene, levels = genes)
  points$contrast <- factor(points$contrast, levels = terms)
  points$direction <- ifelse(points$contrast == terms[2L], terms[2L], ifelse(points$t < 0, "Ovaries", "Testes"))
  points$star <- ifelse(points$adj.P.Val < .001, "***", ifelse(points$adj.P.Val < .01, "**",
    ifelse(points$adj.P.Val < .05, "*", "")))
  gdx_t <- fits$gdx$t[match(fits$fcg$gene, fits$gdx$gene)]
  include <- fits$fcg$adj.P.Val < .05 & is.finite(gdx_t)
  matched <- fits$fcg[include, ]
  matched$gdx_t <- gdx_t[include]
  matched$reversed <- sign(matched$t) != sign(matched$gdx_t)
  matched$top_quartile <- abs(matched$t) >= stats::quantile(abs(matched$t), .75)
  reversal <- data.frame(set = factor(c("All", "Top 25% |t|"), levels = c("All", "Top 25% |t|")),
    n = c(nrow(matched), sum(matched$top_quartile)),
    n_reversed = c(sum(matched$reversed), sum(matched$reversed & matched$top_quartile)))
  reversal$pct <- 100 * reversal$n_reversed / reversal$n
  dodge <- ggplot2::position_dodge(width = .8)
  left <- ggplot2::ggplot(points, ggplot2::aes(gene, t, group = contrast)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .25) +
    ggplot2::geom_col(ggplot2::aes(fill = direction), width = .72, position = dodge) +
    ggplot2::geom_text(ggplot2::aes(y = t + sign(t) * .65, label = star), position = dodge,
      family = manuscript_panel_font, size = 7 / ggplot2::.pt) +
    ggplot2::scale_fill_manual(values = c(get_color_palette("gonadal"), "Male gonadectomy" = "grey35"),
      labels = c(Ovaries = "Ovaries bias", Testes = "Testes bias"), name = NULL) +
    ggplot2::labs(x = NULL, y = "Hepatocyte moderated t") + msp_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(face = "italic"), legend.position = "top")
  right <- ggplot2::ggplot(reversal, ggplot2::aes(set, pct)) +
    ggplot2::geom_col(width = .66, fill = "grey35") +
    ggplot2::geom_hline(yintercept = 50, linewidth = .25, linetype = "dashed", colour = "grey65") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", pct)), vjust = -.45,
      family = manuscript_panel_font, size = 7 / ggplot2::.pt) +
    ggplot2::scale_x_discrete(labels = sprintf("%s\nn = %s", reversal$set, format(reversal$n, big.mark = ",", trim = TRUE))) +
    ggplot2::scale_y_continuous(breaks = c(0, 50, 100), limits = c(0, 107)) +
    ggplot2::labs(x = "Sex-biased genes", y = "% reversed after\nmale gonadectomy") + msp_theme()
  msp_panel(patchwork::wrap_plots(left, right, widths = c(2.15, 1)),
    list(points = points, reversal = reversal, matched_genes = matched), 135, 56)
}
