# Changing the connections can break a route while retaining the same node set.
source("scripts/moon/lib/manuscript_panel_data.R")

edges <- data.frame(
  source = c("Gene__Nr2f1", "Gene__Rxra", "Gene__Pld1", rep("Enzyme__pld1", 3)),
  target = c("Gene__Rxra", "Gene__Pld1", "Enzyme__pld1", moon_ms_pa_ids),
  interaction = c(1, 1, -1, -1, -1, -1))
nodes <- unique(c(edges$source, edges$target, "Enzyme__another_catalyst"))
att <- data.frame(source = nodes, type = ifelse(nodes == "Gene__Nr2f1", "upstream_input", "other"))

retained <- moon_ms_route(list(SIF = edges, ATT = att))
stopifnot(retained[["route_nodes_present"]], retained[["route_retained_all_three_PA"]],
  retained[["nr2f1_route_retained"]], !retained[["nr4a2_route_retained"]])

different_catalyst <- edges
different_catalyst$source[6] <- "Enzyme__another_catalyst"
wrong_sign <- edges
wrong_sign$interaction[6] <- 1
wrong_direction <- edges
wrong_direction[2, c("source", "target")] <- wrong_direction[2, c("target", "source")]
for (modified in list(different_catalyst, wrong_sign, wrong_direction)) {
  lost <- moon_ms_route(list(SIF = modified, ATT = att))
  stopifnot(lost[["route_nodes_present"]], !lost[["route_retained_all_three_PA"]])
}
cat("PASS: manuscript route requires a signed, directed path through Pld1 to each PA.\n")
