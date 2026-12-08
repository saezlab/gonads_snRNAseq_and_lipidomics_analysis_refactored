# Published mouse liver effects for the FCG lipidome comparison in Figure S2C.
source("scripts/core/fcg_lipidome_reference.R", local = TRUE)

soares_liver_effects <- function(bars, fcg, class_abundances) {
  stopifnot(nrow(bars) == 142L, all(is.finite(bars$value)))
  classes <- c(DAG = "DG", TG = "TG", PG = "PG", LBPA = "BMP", PtdCho = "PC", PtdEt = "PE",
    PtdSer = "PS", PtdIns = "PI", SM = "SM", Cer = "Cer", GlcCer = "HexCer")
  class_bars <- bars |>
    dplyr::filter(panel == "A", label %in% names(classes)) |>
    dplyr::transmute(lipid = unname(classes[label]), published_name = label, published_log2FC = -log2(1 + value))
  stopifnot(nrow(class_bars) == 11L, all(is.finite(class_bars$published_log2FC)), !anyDuplicated(class_bars$lipid))

  species_classes <- classes[c("TG", "PtdCho", "PtdEt", "SM", "PtdIns")]
  species <- bars |>
    dplyr::filter(panel != "A") |>
    tidyr::pivot_wider(id_cols = c(class, label), names_from = sex, values_from = value) |>
    dplyr::mutate(lipid_class = unname(species_classes[class]),
      composition = sub("^(diacyl|monoacyl|1-alkyl,2-acyl)_", "", label),
      lipid = dplyr::case_when(
        grepl("^monoacyl_", label) ~ paste0("LPE ", composition),
        grepl("^1-alkyl,2-acyl_", label) ~ paste0("PE O-", composition),
        lipid_class == "SM" ~ paste0("SM ", composition, ";O2"),
        TRUE ~ paste(lipid_class, composition)),
      published_name = paste(class, label), published_log2FC = log2(M / F))
  stopifnot(nrow(species) == 65L, !anyDuplicated(species$lipid), all(species$M > 0), all(species$F > 0),
    !anyNA(species$lipid_class), all(is.finite(species$published_log2FC)))

  # The Soares species panels are within-class percentages. Their PE panel includes the displayed lyso species.
  denominator_classes <- list(TG = "TG", PC = c("PC", "PC O-"), PE = c("PE", "PE O-", "LPE"), SM = "SM", PI = "PI")
  fcg_shares <- dplyr::bind_rows(lapply(names(denominator_classes), function(lipid_class) {
    lipids <- intersect(species$lipid[species$lipid_class == lipid_class], rownames(fcg$summed))
    denominator <- colSums(fcg$raw[fcg$classes %in% denominator_classes[[lipid_class]], , drop = FALSE])
    shares <- sweep(fcg$summed[lipids, , drop = FALSE], 2L, denominator, "/")
    fcg_lipid_effect_fit(shares, fcg$roster)
  }))
  fcg_shares <- dplyr::left_join(fcg_shares, fcg$fit[c("lipid", "n_fcg_features")], by = "lipid", relationship = "one-to-one")

  class_matrix <- rbind(class_abundances[setdiff(class_bars$lipid, c("PC", "PE")), , drop = FALSE],
    PC = colSums(class_abundances[c("PC", "PC O-"), , drop = FALSE]),
    PE = colSums(class_abundances[c("PE", "PE O-"), , drop = FALSE]))
  fcg_classes <- fcg_lipid_effect_fit(class_matrix, fcg$roster)
  list(species = dplyr::transmute(species, lipid, published_name, published_log2FC,
    published_male = M, published_female = F), classes = class_bars,
    fcg_species = fcg_shares, fcg_classes = fcg_classes)
}

surma_liver_effects <- function(workbook) {
  raw <- readxl::read_excel(workbook, sheet = "Lipidomes")
  stopifnot(all(c("animal", "organ", "sex", "genetics", "diet", "feature", "n (pmol)") %in% names(raw)))
  liver <- raw |>
    dplyr::filter(organ == "Liver") |>
    dplyr::transmute(animal, sex = factor(sex, levels = c("f", "m")), genetics = factor(genetics),
      diet = factor(diet), feature, pmol = `n (pmol)`)
  rm(raw)
  roster <- dplyr::distinct(liver, animal, sex, genetics, diet)
  stopifnot(nrow(liver) == 5294L, !anyNA(liver), !anyDuplicated(liver[c("animal", "feature")]),
    all(is.finite(liver$pmol)), all(liver$pmol > 0), nrow(roster) == 23L, !anyDuplicated(roster$animal),
    identical(as.integer(table(roster$sex)), c(12L, 11L)), setequal(levels(roster$diet), c("14", "18")),
    setequal(levels(roster$genetics), c("in", "out")))
  message("Surma liver ", paste(class(liver), collapse = "/"), " (", nrow(liver), " × ", ncol(liver),
    "): ", nrow(roster), " animals including ", paste(utils::head(roster$animal, 3L), collapse = ", "))

  lipid_class <- sub("^([A-Za-z]+( O-)?) .*", "\\1", liver$feature)
  base_class <- sub(" O-$", "", lipid_class)
  aliases <- c(DAG = "DG", TAG = "TG")
  alias <- base_class %in% names(aliases)
  base_class[alias] <- unname(aliases[base_class[alias]])
  ether <- grepl(" O-$", lipid_class)
  lipid_class <- paste0(base_class, ifelse(ether, " O-", ""))
  body <- sub("^[A-Za-z]+( O-)? ", "", liver$feature)
  body <- ifelse(lipid_class == "CE", sub("^27:1;0-", "", body), body)
  body <- ifelse(lipid_class %in% c("Cer", "HexCer", "SM"), sub(";([0-9])", ";O\\1", body), gsub(";0", "", body))
  liver$lipid_class <- lipid_class
  liver$lipid <- mapply(lipid_sum_composition, base_class, ifelse(ether, paste0("O-", body), body), USE.NAMES = FALSE)
  stopifnot(!anyNA(liver$lipid))
  liver <- liver |>
    dplyr::group_by(animal) |>
    dplyr::mutate(mol_pct = 100 * pmol / sum(pmol)) |>
    dplyr::ungroup()

  fit_effects <- function(grouped) {
    grouped |>
      dplyr::summarise(mol_pct = sum(mol_pct), .groups = "drop") |>
      dplyr::inner_join(roster, by = "animal", relationship = "many-to-one") |>
      dplyr::group_by(lipid) |>
      dplyr::filter(sum(sex == "f") >= 6L, sum(sex == "m") >= 6L) |>
      dplyr::group_modify(function(data, key) {
        fit <- stats::coef(summary(stats::lm(log2(mol_pct) ~ sex + diet + genetics, data = data)))
        stopifnot("sexm" %in% rownames(fit), all(is.finite(fit["sexm", c(1L, 4L)])))
        data.frame(published_log2FC = unname(fit["sexm", 1L]), published_p = unname(fit["sexm", 4L]),
          published_n_f = sum(data$sex == "f"), published_n_m = sum(data$sex == "m"))
      }) |>
      dplyr::ungroup()
  }
  species <- fit_effects(dplyr::group_by(liver, animal, lipid))
  feature_counts <- liver |>
    dplyr::distinct(lipid, feature) |>
    dplyr::count(lipid, name = "n_published_features")
  species <- dplyr::left_join(species, feature_counts, by = "lipid", relationship = "one-to-one")
  # Surma measures cholesterol in ST. The FCG ST group contains chemically distinct sterols.
  classes <- liver |>
    dplyr::filter(lipid_class != "ST") |>
    dplyr::group_by(animal, lipid = lipid_class) |>
    fit_effects()
  list(species = species, classes = classes, roster = roster)
}

match_mouse_lipidomes <- function(fcg, bars, surma) {
  class_abundances <- rowsum(fcg$raw, factor(fcg$classes), reorder = TRUE)
  fcg_classes <- fcg_lipid_effect_fit(class_abundances, fcg$roster)
  soares <- soares_liver_effects(bars, fcg, class_abundances)
  match_effects <- function(published, fcg_fit, dataset, level, fcg_metric, published_metric) {
    matched <- dplyr::inner_join(published, fcg_fit, by = "lipid", relationship = "one-to-one")
    if (!"published_name" %in% names(matched)) matched$published_name <- matched$lipid
    for (field in c("n_fcg_features", "published_p", "published_male", "published_female")) {
      if (!field %in% names(matched)) matched[[field]] <- NA_real_
    }
    dplyr::transmute(matched, dataset, level, lipid, published_name, fcg_log2FC, fcg_t, fcg_p,
      n_fcg_features, published_log2FC, published_p, published_male, published_female,
      agree = sign(fcg_log2FC) == sign(published_log2FC), fcg_metric, published_metric)
  }
  table <- dplyr::bind_rows(
    match_effects(soares$species, soares$fcg_species, "Soares 2017", "species",
      "log2FC Testes/Ovaries of % of class (limma)", "log2(%M / %F) of % of class, Fig. 5B-F (digitised)"),
    match_effects(soares$classes, soares$fcg_classes, "Soares 2017", "class",
      "log2FC Testes/Ovaries of class total (limma)", "-log2(1 + F/M fold change), Fig. 5A (digitised)"),
    match_effects(surma$species, fcg$fit, "Surma 2021", "species",
      "log2FC Testes/Ovaries of sum-composition total (limma)", "log2 M/F of mol%, lm(~ sex + diet + genetics), Suppl. Data 1"),
    match_effects(surma$classes, fcg_classes, "Surma 2021", "class",
      "log2FC Testes/Ovaries of class total (limma)", "log2 M/F of class mol%, lm(~ sex + diet + genetics), Suppl. Data 1"))
  counts <- vapply(split(table$lipid, list(table$level, table$dataset)), length, integer(1L))
  stopifnot(identical(unname(counts), c(11L, 62L, 18L, 151L)), !anyNA(table$agree),
    !anyDuplicated(table[c("dataset", "level", "lipid")]))
  table
}
