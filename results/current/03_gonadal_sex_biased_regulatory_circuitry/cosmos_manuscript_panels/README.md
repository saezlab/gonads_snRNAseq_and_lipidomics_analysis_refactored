# Factor 1 MOON manuscript panels

- [Figure S14B](03_gonadal_sex_biased_regulatory_circuitry/panels/FigureS14B.pdf) with [displayed nodes](03_gonadal_sex_biased_regulatory_circuitry/source_data/FigureS14B_nodes.csv), [edges](03_gonadal_sex_biased_regulatory_circuitry/source_data/FigureS14B_edges.csv), and [internal signed paths](03_gonadal_sex_biased_regulatory_circuitry/source_data/FigureS14B_fitted_paths.csv).
- [Figure S15A](03_gonadal_sex_biased_regulatory_circuitry/panels/FigureS15A.pdf) with [Table S17](03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS17.csv) and [node membership by cutoff](03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS17_node_membership.csv).
- [Replay settings](run_manifest.json) and [input file hashes](input_sha256.csv).

The expanded Factor 1 TF-to-lipid workflow supplies the frozen fits and selected networks. Workflow 03 supplies lipid colour and Workflow 04 supplies the Factor 1 inputs.
The extraction uses the same signed, adjacent-level graph at each threshold within a depth. The four-layer network at 0.75/0.75 is the node Jaccard reference.
A route is retained only when the actual signed edges reach all three measured PA species through their catalyst-reaction IDs. Empty networks have blank Jaccard values.
S14B shows association with Factor 1 and prior-supported hypotheses. An edge is drawn only where this fit scores it, within the reviewed route set; the CSB336 lipid readouts and the draft S16B transcript checks annotate those edges in source_data, including where a readout does not support the edge.
See docs/workflow_plans/moon_factor1_manuscript_panels.md for the full workflow and manuscript links.
