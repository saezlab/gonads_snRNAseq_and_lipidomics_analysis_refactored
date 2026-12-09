# Source analyses for the October paired hepatocyte sorting and optional S22D replay.
source("scripts/reports/cohort_panels_assay_reference.R", local = TRUE)
source("scripts/reports/cohort_panels_sorting_qc.R", local = TRUE)

sorted_fraction_profiles <- function(path, mode, export, centre = FALSE, deduplicate = FALSE) {
  lines <- assay_sorted_fraction_lines(path, mode, export)
  data <- utils::read.delim(text = sub("\r$", "", lines[-seq_len(4L)]), check.names = FALSE, quote = "")
  msp_require(data, c("Metabolite name", "Ontology"))
  samples <- grep("^[0-9]+_M[0-9]+_P[CP]$", names(data), value = TRUE)
  qc <- grep("^QC", names(data), value = TRUE)
  mouse <- as.integer(sub("^[0-9]+_M([0-9]+)_.*$", "\\1", samples))
  zone <- sub("^.*_(P[CP])$", "\\1", samples)
  stopifnot(length(samples) == 20L, length(qc) == 8L, setequal(mouse, 1:10),
    setequal(zone, c("PC", "PP")), all(table(mouse, zone) == 1L))
  features <- data[!startsWith(data[["Metabolite name"]], "IS"), ]
  if (deduplicate) {
    features <- features[order(rowMeans(features[qc]), decreasing = TRUE), ]
    features <- features[!duplicated(features[["Metabolite name"]]), ]
  }
  msp_require(features, "Ontology", "Metabolite name")
  values <- log2(as.matrix(features[samples]))
  rownames(values) <- features[["Metabolite name"]]
  stopifnot(all(is.finite(values)))
  medians <- apply(values, 2L, stats::median)
  if (centre) values <- sweep(values, 2L, medians)
  sex <- factor(ifelse(mouse <= 5L, "Male", "Female"), levels = c("Female", "Male"))
  list(values = values, features = data.frame(feature = rownames(values), class = features$Ontology,
      qc_cv = apply(features[qc], 1L, function(v) stats::sd(v) / mean(v))),
    samples = data.frame(sample = samples, mouse = mouse, sex = sex, zone = zone, log2_median_raw_area = medians))
}

sorted_pc_minus_pp <- function(profiles) {
  v <- profiles$values
  samples <- profiles$samples
  index <- function(zone) match(paste(1:10, zone), paste(samples$mouse, samples$zone))
  delta <- v[, index("PC"), drop = FALSE] - v[, index("PP"), drop = FALSE]
  colnames(delta) <- paste0("M", 1:10)
  delta
}

sorted_metabolite_sources <- function(path) {
  files <- c(median_centred = "RawData/RawData_curated_raw.txt",
    TIC = "Normalized_TIC/Normalized-TIC_curated_TIC.txt",
    BMIS = "Normalized_BMIS/Normalized-BMIS_curated_BMIS.txt")
  inputs <- lapply(names(files), function(normalisation) {
    sorted_fraction_profiles(path, "neg", files[[normalisation]], centre = normalisation == "median_centred")
  })
  fits <- dplyr::bind_rows(Map(function(profiles, normalisation) {
    dplyr::bind_rows(lapply(c("PC", "PP"), function(zone) {
      columns <- profiles$samples$zone == zone
      sex <- profiles$samples$sex[columns]
      design <- stats::model.matrix(~ sex)
      fit <- limma::eBayes(limma::lmFit(profiles$values[, columns, drop = FALSE], design))
      table <- followup_fit_table(fit, "sexMale", "feature")
      dplyr::left_join(transform(table, normalisation = normalisation, zone = zone), profiles$features, by = "feature")
    }))
  }, inputs, names(files)))
  primary <- inputs[[1L]]
  delta <- sorted_pc_minus_pp(primary)
  markers <- c("Glutamine", "Cholic acid", "Taurocholic acid", "Glutamic acid")
  stopifnot(all(markers %in% rownames(delta)))
  marker_effects <- data.frame(feature = markers, n_PC_higher = rowSums(delta[markers, ] > 0),
    median_log2_PC_vs_PP = apply(delta[markers, ], 1L, stats::median),
    paired_t_p = apply(delta[markers, ], 1L, function(x) stats::t.test(x)$p.value),
    qc_cv = primary$features$qc_cv[match(markers, primary$features$feature)])
  list(metabolite_check = marker_effects,
    metabolite_pairs = data.frame(feature = markers, delta[markers, ]), metabolite_sex_fits = fits)
}

sorted_lipid_sources <- function(path) {
  fits <- lapply(c("neg", "pos"), function(mode) {
    profiles <- sorted_fraction_profiles(path, mode, "RawData/RawData_curated_raw.txt", centre = TRUE, deduplicate = TRUE)
    samples <- profiles$samples
    pooled <- vapply(1:10, function(mouse) rowMeans(profiles$values[, samples$mouse == mouse, drop = FALSE]),
      numeric(nrow(profiles$values)))
    rownames(pooled) <- rownames(profiles$values)
    sex <- samples$sex[match(1:10, samples$mouse)]
    design <- stats::model.matrix(~ 0 + sex)
    contrasts <- limma::makeContrasts(sex_female_minus_male = sexFemale - sexMale, levels = design)
    sex_fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(pooled, design), contrasts))
    contrasts <- limma::makeContrasts(all_PC_minus_PP = (sexFemale + sexMale) / 2,
      female_PC_minus_PP = sexFemale, male_PC_minus_PP = sexMale,
      sex_by_zone = sexFemale - sexMale, levels = design)
    zone_fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(sorted_pc_minus_pp(profiles), design), contrasts))
    stats <- dplyr::bind_rows(lapply(list(sex_fit, zone_fit), function(fit) {
      dplyr::bind_rows(lapply(colnames(fit$coefficients), function(term) {
        transform(followup_fit_table(fit, term, "feature"), contrast = term)
      }))
    }))
    list(effects = dplyr::left_join(transform(stats, ion_mode = mode), profiles$features, by = "feature"),
      samples = transform(samples, ion_mode = mode))
  })
  list(lipid_relative_fits = dplyr::bind_rows(lapply(fits, function(x) x$effects)),
    lipid_samples = dplyr::bind_rows(lapply(fits, function(x) x$samples)))
}

sorted_cohort_panels <- function(input, panels, overrides = character()) {
  keys <- c(S22D = "sorted-metabolites", S22E = "sorted-lipids")
  folder <- "metabolomics/spatial_sorting"
  files <- stats::setNames(file.path(folder, c("20261103_Metabolomics_Hepatocytes_Exp1.tar",
    "20261106_Lipidomics_Hepatocytes_Exp1.tar")), unname(keys))
  extras <- intersect(c("sorted-rna", "facs-cpm", "metabolite-reference"), names(overrides))
  render <- "S22D" %in% panels && "sorted-rna" %in% extras
  if (length(extras) && !render) stop("Input overrides for the S22D checks require S22D and --sorted-rna.", call. = FALSE)
  files["zone-markers"] <- "data/RNA/zonation/current/Zonation_Genes.csv"
  panel_keys <- list(S22D = c(keys[["S22D"]], if (render) c(extras, "zone-markers")), S22E = keys[["S22E"]])
  required <- unlist(panel_keys[panels], use.names = FALSE)
  paths <- stats::setNames(file.path(input, files[keys[panels]]), keys[panels])
  if (render) paths <- c(paths, "zone-markers" = files[["zone-markers"]])
  paths[names(overrides)] <- overrides
  paths <- cohort_paths(".", character(), paths[required])
  paths[] <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  stopifnot(all(endsWith(paths[keys[panels]], ".tar")), !any(dir.exists(paths)))
  provenance <- data.frame(path = unname(paths), resolved_path = unname(paths),
    sha256 = unname(vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    sha256_scope = "file_bytes", verification = "direct_file_bytes")
  sources <- list(S22D = sorted_metabolite_sources, S22E = sorted_lipid_sources)
  calculated <- stats::setNames(lapply(panels, function(panel) sources[[panel]](paths[[keys[[panel]]]])), panels)
  rendered <- if (render) list(S22D = sorted_qc_panel(calculated[["S22D"]], as.list(paths))) else list()
  panel_inputs <- dplyr::bind_rows(lapply(panels, function(panel) {
    inputs <- panel_keys[[panel]]
    data.frame(panel = panel, input = inputs, path = unname(paths[inputs]))
  }))
  list(panels = rendered, partial_sources = calculated[setdiff(names(calculated), names(rendered))],
    section = "04_pericentral_and_periportal_hepatocyte_bias", panel_inputs = panel_inputs, provenance = provenance,
    title = "Figure S22 sorted-fraction analyses",
    description = c("S22D reproduces the four negative-ion metabolite checks and fits the within-zone sex effects.",
      "S22E uses sample-median-centred log2 raw lipid areas, independently in each ion mode. The paired contrasts describe relative abundance.",
      "The S22D RNA benchmark uses the executed TFN29 paired contrast. The S22E class-association design remains pending."))
}
