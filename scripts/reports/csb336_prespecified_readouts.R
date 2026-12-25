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
# BOTH ION MODES, MERGED AND DEDUPLICATED (21 Dec 2026, evening). The negative half arrived
# and PA is measured in it. The fit this reads now merges the modes through ekd_merge(),
# keeping the higher-QC ion where a lipid was measured twice, so nothing here is counted
# twice (James, 21 December 2026).
#
# PA3 can therefore be tested at last - but only in part. Of its three prespecified species,
# TWO are in the table this script reads:
#   PA(18:1_18:2)  present, annotated so in this experiment and in the FCG panel
#   PA(16:0_18:2)  present since 22 December 2026 under the FCG name: the delivery assigns its
#                  PA 34:2 to PA 16:1_18:1, and Workflow 50 matches that peak to the FCG lipid
#                  PA 16:0_18:2 by formula and aligned retention time (0.003 min apart)
#   PA(16:1_18:2)  absent - no PA 34:3 feature at all
# So PA3 is a two-of-three test, not the three-species panel that was prespecified, and it
# should be reported that way. Both carry the usual isomer caveat: MS1 sum composition plus
# MS/MS does not always resolve which acyl pair is present, and for PA(16:0_18:2) the two
# experiments were annotated differently.
#
# Panel features are written in the canonical naming wp1_canonical_lipid() produces, which
# is also the naming the prespecification itself uses; a name that does not match is
# reported as not measured rather than silently dropped.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
suppressPackageStartupMessages(library(dplyr))

FIT <- file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
  "in_vitro_validation/tf_knockdown_csb336/csb336_lipid_effects.csv")
OUT <- file.path(dirname(FIT), "csb336_prespecified_readouts.csv")
# Each arm against the mean of the OTHER knockdown arms. This is the column that decides
# whether a move is the arm's own: every arm shares a large transfection response (median
# inter-arm rho 0.67 in negative mode, PC1 51% of the variance across arms), so a decrease
# against Control can be entirely that shared axis. Reported beside the Control contrast,
# never instead of it.
SPECIFIC <- file.path(dirname(FIT), "csb336_arm_specific_effects.csv")

panels <- tibble::tribble(
  ~panel,  ~feature,                                     ~arm_tested,
  "PA3",   "PA(16:0_18:2)",                              "Pld1, Pld1_Pld2, and the TF->Pld1 edges",
  "PA3",   "PA(16:1_18:2)",                              "Pld1, Pld1_Pld2, and the TF->Pld1 edges",
  "PA3",   "PA(18:1_18:2)",                              "Pld1, Pld1_Pld2, and the TF->Pld1 edges",
  "DG2",   "DG(18:0_20:4)",                              "PLPP1 - not a knockdown arm here",
  "DG2",   "DG(16:0_22:6)",                              "PLPP1 - not a knockdown arm here",
  "DG3",   "DG(18:0_22:6)",                              "PLC - not a knockdown arm here",
  "LPC18", "LPC(18:0)",                                  "Pla2g4a",
  "LPC18", "LPC(18:0/0:0)",                              "Pla2g4a")

effects <- utils::read.csv(FIT, check.names = FALSE)
stopifnot(all(c("lipid", "sirna", "logFC", "adj.P.Val") %in% names(effects)))
specific <- utils::read.csv(SPECIFIC, check.names = FALSE)
stopifnot(all(c("lipid", "sirna", "logFC_vs_other_kd") %in% names(specific)))

out <- panels |>
  left_join(effects |> select(feature = lipid, sirna, logFC, adj.P.Val, ion_mode),
    by = "feature", relationship = "many-to-many") |>
  mutate(measured = !is.na(logFC),
    direction = case_when(!measured ~ NA_character_, logFC < 0 ~ "down", TRUE ~ "up"),
    # every panel predicts a decrease after loss of the catalysing activity
    as_predicted = if_else(measured, logFC < 0, NA),
    significant = if_else(measured, adj.P.Val < .05, NA)) |>
  left_join(specific |> select(feature = lipid, sirna,
                               logFC_vs_other_kd, adj.P.Val_vs_other_kd),
            by = c("feature", "sirna")) |>
  # TRUE only when the move is in the predicted direction AND is the arm's own, i.e. it
  # survives the contrast against the other knockdown arms at BH 5%.
  mutate(as_predicted_and_specific = if_else(measured,
    logFC < 0 & !is.na(adj.P.Val_vs_other_kd) & logFC_vs_other_kd < 0 & adj.P.Val_vs_other_kd < .05,
    NA)) |>
  arrange(panel, feature, sirna)

utils::write.csv(out, OUT, row.names = FALSE)

cat("\nPrespecified readouts, both ion modes merged and deduplicated\n")
missing <- out |> filter(!measured) |> distinct(panel, feature)
if (nrow(missing)) {
  cat("\nNOT MEASURED (absent from the merged table):\n")
  print(as.data.frame(missing), row.names = FALSE)
}
# Each panel is judged against the arm it was written for, not against every arm.
cat("\nMeasured, arm that the panel actually tests:\n")
tested <- out |> filter(measured) |> filter(
  (panel == "PA3" & sirna %in% c("Pld1", "Pld1_Pld2", "Cebpb", "Rxra")) |
  (panel == "LPC18" & sirna == "Pla2g4a"))
print(as.data.frame(tested |>
  select(panel, feature, ion_mode, sirna, logFC, adj.P.Val, as_predicted, significant,
         logFC_vs_other_kd, adj.P.Val_vs_other_kd, as_predicted_and_specific)), row.names = FALSE)
cat("\nas_predicted compares with Control and so includes the shared transfection response.\n",
    "as_predicted_and_specific additionally requires the move to survive the contrast\n",
    "against the other knockdown arms. Where the two disagree, the second is the verdict.\n", sep = "")
cat("\nAll measured panel x arm results written to ", OUT, "\n", sep = "")
