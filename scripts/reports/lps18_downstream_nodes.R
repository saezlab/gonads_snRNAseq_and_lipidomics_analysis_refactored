# LPS(18:0) downstream-node statistics, read out of the MOON relaxed lipid-to-TF run.
#
# Why this script exists. The manuscript gives statistics for the nodes downstream of
# LPS(18:0). Those numbers do exist and are tracked -- they are MOON scores and score
# layers in results/causal_modelling/factor1_lipid_to_tf_relaxed/network_ATT.csv and
# network_SIF.csv -- but nothing names them as the downstream nodes of LPS(18:0), and the
# node is written there as the ChEBI identifier Metab__CHEBI:85403_unknown, which no
# reader will recognise. This script surfaces them under their own name, with the chain
# each node sits on and the caveats that must travel with them.
#
# WHAT THE NUMBERS ARE, AND WHAT THEY ARE NOT.
#  * cosmosR::moon() propagates recursive ULM scores BACKWARDS from the terminal TF
#    observations (Ar, Esr1), with upstream_input = NULL. `level` is therefore the score
#    layer -- graph distance from the level-0 TFs -- so LPS(18:0) at level 4 is four steps
#    UPSTREAM of the TFs, and its downstream nodes are levels 3, 2, 1 and 0.
#  * There is no p-value, q-value, FDR or permutation statistic anywhere in this run, by
#    design. A manuscript sentence that attaches a p-value to one of these nodes has no
#    source in this repository.
#  * The route is an acknowledged low-threshold EXPLORATORY sensitivity. LPS(18:0) is not
#    in the scored core PKN: its single edge to Gpr34 lives only in the exploratory PKN
#    (one GtoPdb record, PMID 16460680). Ar and Esr1 are SUPPLIED observations, so
#    recovering them is not independent validation -- the run's own config says so.
#  * LPS(18:0) was detected: the facility found it manually in negative mode as the
#    tentative annotation "LPS 18:0*". Its UPTAKE in the CSB335 treatment experiment is
#    unconfirmed (1.26-fold, q = 0.66), which is not the same as the lipid being absent.
#    Nothing here depends on the uptake result either way.
#  * Do not confuse the node scored here, Metab__CHEBI:85403_unknown (score -0.5342), with
#    Metab__MeasuredLipid:LPS(18:0)_unknown in results/causal_modelling/factor1_current/,
#    which scores -0.0840 at level 0 in the opposite (TF-to-lipid) direction and has no
#    downstream nodes at all.
#
# Run: Rscript scripts/reports/lps18_downstream_nodes.R

ROOT <- getwd()
RUN <- file.path(ROOT, "results/causal_modelling/factor1_lipid_to_tf_relaxed")
OUT <- file.path(ROOT, "results/current/03_gonadal_sex_biased_regulatory_circuitry/lps18_downstream_nodes")
stopifnot("The MOON relaxed run output is missing" = dir.exists(RUN))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

LPS_NODE <- "Metab__CHEBI:85403_unknown"

att <- read.csv(file.path(RUN, "network_ATT.csv"), stringsAsFactors = FALSE)
sif <- read.csv(file.path(RUN, "network_SIF.csv"), stringsAsFactors = FALSE)
status <- read.csv(file.path(RUN, "candidate_node_status.csv"), stringsAsFactors = FALSE)

stopifnot("LPS(18:0) is not in the displayed solution" = LPS_NODE %in% att$source)
lps <- att[att$source == LPS_NODE, ][1, ]
stopifnot("LPS(18:0) is not the upstream input of this solution" = lps$type == "upstream_input")

# The score layer is the distance from the level-0 TF observations, so steps downstream of
# LPS(18:0) is its own level minus the node's level. Assert the chain is intact before
# anything is written: every edge must descend exactly one score layer.
lvl <- setNames(att$level, att$source)
step <- lvl[sif$source] - lvl[sif$target]
stopifnot("An edge does not descend exactly one score layer; the chain is not a clean cascade" =
            all(step == 1L))
stopifnot("An edge of the displayed solution is sign-inconsistent" = all(sif$consistency))

incoming <- setNames(sif$source, sif$target)
sign_of <- setNames(sif$interaction, sif$target)

down <- att[att$source != LPS_NODE, ]
down <- down[order(-down$level), ]
tab <- data.frame(
  node = down$source,
  symbol = sub("^Gene__", "", down$source),
  steps_downstream_of_LPS18 = as.integer(lps$level - down$level),
  moon_score = down$score,
  score_layer = as.integer(down$level),
  role = ifelse(down$type == "level0", "supplied TF observation", "inferred intermediate"),
  regulated_by = incoming[down$source],
  edge_sign = ifelse(sign_of[down$source] == 1, "activation", "inhibition"),
  edge_sign_consistent = TRUE,
  p_value = NA_character_,
  stringsAsFactors = FALSE
)
tab$regulated_by <- sub("^Gene__", "", tab$regulated_by)
tab$regulated_by[down$source == "Gene__Gpr34"] <- "LPS(18:0)"
rownames(tab) <- NULL

stopifnot("Expected five downstream nodes" = nrow(tab) == 5L)
stopifnot("The two terminal TFs are not both present" =
            all(c("Ar", "Esr1") %in% tab$symbol[tab$role == "supplied TF observation"]))

write.csv(tab, file.path(OUT, "LPS18_downstream_node_statistics.csv"), row.names = FALSE)

head_row <- data.frame(
  quantity = c("upstream node", "ChEBI identifier", "MOON score of LPS(18:0)",
               "score layer of LPS(18:0)", "downstream nodes", "edges",
               "all edges sign-consistent", "mapping policy",
               "measurement value (Factor 1 loading)", "Factor 1 |weight| rank",
               "candidate edges considered", "edges surviving the score-layer constraint",
               "edges surviving sign consistency", "edges in the displayed solution",
               "p-values available"),
  value = c("LPS(18:0), stearoyl lysophosphatidylserine", "CHEBI:85403",
            sprintf("%.6f", lps$score), as.character(lps$level), "5", "5", "TRUE",
            status$pkn_source_name[1], "-0.0816346906198355", "933",
            "9792", "2987", "2748", "5",
            "none -- this pipeline emits no p-value, q-value or permutation statistic"),
  stringsAsFactors = FALSE
)
write.csv(head_row, file.path(OUT, "LPS18_run_statistics.csv"), row.names = FALSE)

cat("LPS(18:0) downstream nodes:\n")
print(tab[, c("symbol", "steps_downstream_of_LPS18", "moon_score", "score_layer", "role")],
      row.names = FALSE)
cat(sprintf("\nLPS(18:0) itself: MOON score %.6f at score layer %d.\n", lps$score, lps$level))
cat("No p-value exists for any of these nodes.\n")
cat("\nWritten:\n  ", file.path(OUT, "LPS18_downstream_node_statistics.csv"),
    "\n  ", file.path(OUT, "LPS18_run_statistics.csv"), "\n")
