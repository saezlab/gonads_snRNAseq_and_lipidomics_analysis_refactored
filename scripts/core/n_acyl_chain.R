# N-acyl chain length of chain-resolved sphingolipids, and the chain axis built from it.
#
# The rule is that of Figures 3H and S12C (scripts/reports/c22_ceramide_chain_specificity.R), which is the
# rule of the acyl-chain panels (scripts/reports/saved_panels_lipids.R::msp_lipid_chains): a sphingolipid is
# chain-resolved when the name inside its brackets splits into exactly two chains across "_" or "/" and
# contains "/". The N-acyl chain is the second, stripped of ";O" or "(2OH)" suffixes and of an O- or P-
# prefix. Species given only as a sum composition carry no N-acyl information and return NA.
#
# Every script that sources this file checks its result against a table the Figure 3H and S12C script has
# saved, so the two copies of the rule cannot drift apart unnoticed.
N_ACYL_SPHINGOLIPID_CLASSES <- c("Cer", "HexCer", "Hex2Cer", "Hex3Cer", "SM", "GM3", "SHexCer", "PE-Cer")

# Chain lengths with fewer species than this are not summarised (Figure S12C drops them as well).
N_ACYL_MIN_SPECIES <- 3L

n_acyl_carbons <- function(id) {
  id <- as.character(id)
  class <- sub("[(].*", "", id)
  inner <- ifelse(grepl("[(]", id), sub("^[^(]*\\((.*)\\)$", "\\1", id), "")
  chains <- lapply(strsplit(inner, "[_/]"), function(x) x[x != "0:0"])
  resolved <- class %in% N_ACYL_SPHINGOLIPID_CLASSES & lengths(chains) == 2L & grepl("/", inner, fixed = TRUE)
  acyl <- vapply(seq_along(id), function(i) {
    if (!resolved[i]) return(NA_character_)
    sub("^[OP]-", "", sub("[;(].*$", "", chains[[i]][2L]))
  }, character(1))
  ifelse(grepl("^[0-9]+:[0-9]+$", acyl) & !is.na(acyl), suppressWarnings(as.integer(sub(":.*", "", acyl))), NA_integer_)
}

# The chain lengths that are summarised: those carried by at least N_ACYL_MIN_SPECIES species.
n_acyl_lengths <- function(carbons) {
  as.integer(names(which(table(carbons) >= N_ACYL_MIN_SPECIES)))
}

# Median t statistic of the species of each chain length. `t` and `carbons` are parallel vectors over species;
# species without a resolved N-acyl chain (NA) are ignored.
n_acyl_chain_axis <- function(t, carbons, effect = NULL, significant = NULL) {
  do.call(rbind, lapply(n_acyl_lengths(carbons), function(k) {
    i <- which(carbons == k)
    row <- data.frame(C = k, n = length(i), median_t = stats::median(t[i]))
    if (!is.null(effect)) row$median_effect <- stats::median(effect[i])
    if (!is.null(significant)) {
      row$n_significant_negative <- sum(significant[i] & t[i] < 0)
      row$n_significant_positive <- sum(significant[i] & t[i] > 0)
    }
    row
  }))
}

# Weights that turn a species-by-sample matrix into one mean per sample for each set of species:
# crossprod(n_acyl_set_weights(sets, nrow(x)), x) has one row per set.
n_acyl_set_weights <- function(sets, species) {
  vapply(sets, function(i) {
    w <- numeric(species)
    w[i] <- 1 / length(i)
    w
  }, numeric(species))
}
