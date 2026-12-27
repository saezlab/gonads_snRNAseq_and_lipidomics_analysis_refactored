# Factor 1 MOON manuscript panels

- [Figure S12A](../../../figure_panels/FigureS12/FigureS12A.pdf) with [displayed nodes](FigureS12A_nodes.csv), [edges](FigureS12A_edges.csv), and [internal signed paths](FigureS12A_fitted_paths.csv).
- [Figure S12B](../../../figure_panels/FigureS12/FigureS12B.pdf) with [Table S17](../supplementary_tables/TableS17.csv) and [node membership by cutoff](../supplementary_tables/TableS17_node_membership.csv).
- Replay settings and [input file hashes](input_sha256.csv).

The expanded Factor 1 TF-to-lipid workflow supplies the frozen fits and selected networks. Workflow 03 supplies lipid colour and Workflow 04 supplies the Factor 1 inputs.
The extraction uses the same signed, adjacent-level graph at each threshold within a depth. The four-layer network at 0.75/0.75 is the node Jaccard reference.
A route is retained only when the actual signed edges reach all three measured PA species through their catalyst-reaction IDs. Empty networks have blank Jaccard values.
S12A draws this fit's whole network: every edge it scores, with the enzyme reaction instances collapsed into the catalyst-to-lipid edges they mediate, and nothing selected by hand. The route set reviewed for the published panel no longer decides what is shown; FigureS12A_edges.csv records, per edge, whether it is in that reviewed set, and the run log lists the reviewed routes this fit does not score.
Nothing outside the fit is added except one unscored literature extension, Cebpb to Pld1, marked as such. Where the source audit disputes the citation behind an edge the fit scores, the edge is drawn and marked disputed rather than withheld; FigureS12A_source_audit.csv carries the reason.
The CSB336 lipid readouts and the S12C transcript checks annotate edges, and never add one: the knockdown targets were chosen from an earlier network, so letting an experiment place an edge would be circular. An edge is drawn as measured only where that lipid was measured in that arm, which is why one PA edge is not, and the readouts are reported including where they do not support the edge.
See docs/workflow_plans/moon_factor1_manuscript_panels.md for the full workflow and manuscript links.
