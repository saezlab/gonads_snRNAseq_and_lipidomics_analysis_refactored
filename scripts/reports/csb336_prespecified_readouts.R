#!/usr/bin/env Rscript
# Did the PRESPECIFIED lipid targets move in the predicted direction? (CSB336, Exp4)
#
# The prespecified panels are fixed in docs/cosmos_factor1_ko_validation_targets.md
# ("Prespecified lipid readouts") and were written before the experiment:
#   PA3   PA(16:0_18:2), PA(16:1_18:2), PA(18:1_18:2)   PC->PA products, the PLD readout
#   DG2   DG(16:0_22:6), DG(18:0_20:4)                  PLPP1-associated PA->DG products
#   DG3   DG2 plus DG(18:0_22:6)                        PLC-associated DG readouts
#   LPC18 LPC(18:0), LPC(18:0/0:0)                      the cPLA2 (Pla2g4a) readout
#
# Predicted direction after losing the catalysing activity is DOWN for each panel:
# less substrate-to-product conversion. The doc is explicit that these are conditional
# local production effects, not guaranteed changes in bulk steady-state abundance, and
# that the two LPC18 annotations overlap chemically and are NOT independent replicates.
#
# POSITIVE MODE ONLY (21 Dec 2026). PA3 carries no measurement here: phosphatidic acid
# is an acidic lipid measured in negative mode, and the positive half contains zero PA
# features. PA3 is the readout for both PLD arms and for the TF->Pld1 edges, so the
# central directional test of this experiment CANNOT be run until the negative half
# arrives. Re-run this script then; it reports whatever the fit table carries.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
suppressPackageStartupMessages(library(dplyr))

FIT <- file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
  "in_vitro_validation/tf_knockdown_csb336/csb336_pos_lipid_effects.csv")
OUT <- file.path(dirname(FIT), "csb336_prespecified_readouts.csv")

panels <- tibble::tribble(
  ~panel,  ~feature,                                     ~arm_tested,
  "PA3",   "PA 16:0_18:2",                               "Pld1, Pld1_Pld2, and the TF->Pld1 edges",
  "PA3",   "PA 16:1_18:2",                               "Pld1, Pld1_Pld2, and the TF->Pld1 edges",
  "PA3",   "PA 18:1_18:2",                               "Pld1, Pld1_Pld2, and the TF->Pld1 edges",
  "DG2",   "DG 38:4|DG 18:0_20:4",                       "PLPP1 - not a knockdown arm here",
  "DG2",   "DG 38:6|DG 16:0_22:6",                       "PLPP1 - not a knockdown arm here",
  "DG3",   "DG 40:6|DG 18:0_22:6",                       "PLC - not a knockdown arm here",
  "LPC18", "LPC 18:0",                                   "Pla2g4a",
  "LPC18", "LPC 18:0/0:0",                               "Pla2g4a")

effects <- utils::read.csv(FIT, check.names = FALSE)
stopifnot(all(c("lipid", "sirna", "logFC", "adj.P.Val") %in% names(effects)))

out <- panels |>
  left_join(effects |> select(feature = lipid, sirna, logFC, adj.P.Val, ion_mode),
    by = "feature", relationship = "many-to-many") |>
  mutate(measured = !is.na(logFC),
    direction = case_when(!measured ~ NA_character_, logFC < 0 ~ "down", TRUE ~ "up"),
    # every panel predicts a decrease after loss of the catalysing activity
    as_predicted = if_else(measured, logFC < 0, NA),
    significant = if_else(measured, adj.P.Val < .05, NA)) |>
  arrange(panel, feature, sirna)

utils::write.csv(out, OUT, row.names = FALSE)

cat("\nPrespecified readouts, positive mode only\n")
missing <- out |> filter(!measured) |> distinct(panel, feature)
if (nrow(missing)) {
  cat("\nNOT MEASURED in positive mode (needs the negative half):\n")
  print(as.data.frame(missing), row.names = FALSE)
}
cat("\nMeasured, arm that the panel actually tests:\n")
print(as.data.frame(out |> filter(measured, grepl("Pla2g4a", arm_tested), sirna == "Pla2g4a") |>
  select(panel, feature, sirna, logFC, adj.P.Val, as_predicted, significant)), row.names = FALSE)
cat("\nAll measured panel x arm results written to ", OUT, "\n", sep = "")
