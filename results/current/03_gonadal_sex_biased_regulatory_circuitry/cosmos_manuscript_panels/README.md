# Factor 1 MOON manuscript panels

- [Figure S15B](../../../figure_panels/FigureS15/FigureS15B.pdf) with [displayed nodes](FigureS15B_nodes.csv), [edges](FigureS15B_edges.csv), and [internal signed paths](FigureS15B_fitted_paths.csv).
- [Figure S16C](../../../figure_panels/FigureS16/FigureS16C.pdf) with [Table S17](../supplementary_tables/TableS17.csv) and [node membership by cutoff](../supplementary_tables/TableS17_node_membership.csv).
- Replay settings and [input file hashes](input_sha256.csv).

The expanded Factor 1 TF-to-lipid workflow supplies the frozen fits and selected networks. Workflow 03 supplies lipid colour and Workflow 04 supplies the Factor 1 inputs.
The extraction uses the same signed, adjacent-level graph at each threshold within a depth. The four-layer network at 0.75/0.75 is the node Jaccard reference.
A route is retained only when the actual signed edges reach all three measured PA species through their catalyst-reaction IDs. Empty networks have blank Jaccard values.
S15B shows association with Factor 1 and prior-supported hypotheses. An edge is drawn only where this fit scores it, within the reviewed route set; the CSB336 lipid readouts and the draft S17C transcript checks annotate those edges in source_data, including where a readout does not support the edge.
See docs/workflow_plans/moon_factor1_manuscript_panels.md for the full workflow and manuscript links.
