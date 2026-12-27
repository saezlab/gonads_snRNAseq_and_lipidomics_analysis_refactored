# Current figure panels

These individual panels are ready for manual figure assembly and final polishing.
The [manuscript index](../current_panels.md) links panels to analyses. The local catalog at
`results/runs/manuscript_catalog.json` links plotted data and any matching assembled proofs.

The script named in the Workflow column is the canonical producer: re-running it reproduces
the file here exactly, page size included, and a change to a panel is made there and nowhere
else. For Figures 1B, 1C and 1D that is `saved_manuscript_panels`
(`scripts/reports/saved_panels_lipids.R`). `scripts/figures/figure_1.R` holds James's own
source block for the same three panels and drew them at other page sizes until 23 December
2026, when the saved route took over their layouts; it is kept for reference only, and the
page sizes here are the ones `FCGL_Fig1.ai` links at 100%.

The lines, frames and heading that run between panels are four artboard-sized pages,
`Figure1/Figure1_connectors.pdf` to `Figure5/Figure5_connectors.pdf`, drawn by
`scripts/reports/figure_connectors.R` ([checksums](connector_manifest.csv)). Each is linked at
100% with its top left corner on the artboard's, below the panels.

`scripts/reports/assemble_main_figures.py` puts the panels, the connector pages and James's
own panel letters back on the artboard of `FCGL_Fig1.ai` ... `FCGL_Fig6.ai`, every panel at
100%, from the geometry measured in [main_figure_layout.csv](main_figure_layout.csv).

[Panel file checksums](panel_manifest.csv) · [Full supplementary figures](full_supp_figures/README.md) · [Full main figures](full_main_figures/README.md)

| Panel | Formats | Workflow |
| --- | --- | --- |
| [1A](../current_panels.md#fig1a) | [PDF](Figure1/Figure1A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [1B](../current_panels.md#fig1b) | [PDF](Figure1/Figure1B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [1C](../current_panels.md#fig1c) | [PDF](Figure1/Figure1C.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [1D](../current_panels.md#fig1d) | [PDF](Figure1/Figure1D.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [1E](../current_panels.md#fig1e) | [PDF](Figure1/Figure1E.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [1F](../current_panels.md#fig1f) | [PDF](Figure1/Figure1F.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [1G](../current_panels.md#fig1g) | [PDF](Figure1/Figure1G.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [1H](../current_panels.md#fig1h) | [PDF](Figure1/Figure1H.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [1I](../current_panels.md#fig1i) | [PDF](Figure1/Figure1I.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [1J](../current_panels.md#fig1j) | [PDF](Figure1/Figure1J.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [2A](../current_panels.md#fig2a) | [PDF](Figure2/Figure2A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [2B](../current_panels.md#fig2b) | [PDF](Figure2/Figure2B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [2C](../current_panels.md#fig2c) | [PDF](Figure2/Figure2C.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [2D](../current_panels.md#fig2d) | [PDF](Figure2/Figure2D.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [2E](../current_panels.md#fig2e) | [PDF](Figure2/Figure2E.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [2F](../current_panels.md#fig2f) | [PDF](Figure2/Figure2F.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [2G](../current_panels.md#fig2g) | [PDF](Figure2/Figure2G.pdf) | [10](../../docs/WORKFLOW_REFERENCE.md#workflow-10) |
| [2H](../current_panels.md#fig2h) | [PDF](Figure2/Figure2H.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [2I](../current_panels.md#fig2i) | [PDF](Figure2/Figure2I.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [2J](../current_panels.md#fig2j) | [PDF](Figure2/Figure2J.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [2K](../current_panels.md#fig2k) | [PDF](Figure2/Figure2K.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [3A](../current_panels.md#fig3a) | [PDF](Figure3/Figure3A.pdf) | [sphingolipid_chain_length_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-sphingolipid_chain_length_panels) |
| [3B](../current_panels.md#fig3b) | [PDF](Figure3/Figure3B.pdf) | [sphingolipid_chain_length_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-sphingolipid_chain_length_panels) |
| [3C](../current_panels.md#fig3c) | [PDF](Figure3/Figure3C.pdf) | [sphingolipid_chain_length_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-sphingolipid_chain_length_panels) |
| [3D](../current_panels.md#fig3d) | [PDF](Figure3/Figure3D.pdf) | [enzyme_knockdown_design_schematic](../../docs/WORKFLOW_REFERENCE.md#workflow-enzyme_knockdown_design_schematic) |
| [3E](../current_panels.md#fig3e) | [PDF](Figure3/Figure3E.pdf) | [enzyme_knockdown_arm_grid](../../docs/WORKFLOW_REFERENCE.md#workflow-enzyme_knockdown_arm_grid) |
| [3F](../current_panels.md#fig3f) | [PDF](Figure3/Figure3F.pdf) | [enzyme_knockdown_arm_grid](../../docs/WORKFLOW_REFERENCE.md#workflow-enzyme_knockdown_arm_grid) |
| [4A](../current_panels.md#fig4a) | [PDF](Figure4/Figure4A.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [4B](../current_panels.md#fig4b) | [PDF](Figure4/Figure4B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [4C](../current_panels.md#fig4c) | [PDF](Figure4/Figure4C.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [4D](../current_panels.md#fig4d) | [PDF](Figure4/Figure4D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [4E](../current_panels.md#fig4e) | [PDF](Figure4/Figure4E.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [4F](../current_panels.md#fig4f) | [PDF](Figure4/Figure4F.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [4G](../current_panels.md#fig4g) | [PDF](Figure4/Figure4G.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [4H](../current_panels.md#fig4h) | [PDF](Figure4/Figure4H.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [4I](../current_panels.md#fig4i) | [PDF](Figure4/Figure4I.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [4J](../current_panels.md#fig4j) | [PDF](Figure4/Figure4J.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [4K](../current_panels.md#fig4k) | [PDF](Figure4/Figure4K.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [4L](../current_panels.md#fig4l) | [PDF](Figure4/Figure4L.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [5A](../current_panels.md#fig5a) | [PDF](Figure5/Figure5A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [5B](../current_panels.md#fig5b) | [PDF](Figure5/Figure5B.pdf) | [23](../../docs/WORKFLOW_REFERENCE.md#workflow-23) |
| [5C](../current_panels.md#fig5c) | [PDF](Figure5/Figure5C.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [5D](../current_panels.md#fig5d) | [PDF](Figure5/Figure5D.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [5E](../current_panels.md#fig5e) | [PDF](Figure5/Figure5E.pdf) | [10](../../docs/WORKFLOW_REFERENCE.md#workflow-10) |
| [5F](../current_panels.md#fig5f) | [PDF](Figure5/Figure5F.pdf) | [10](../../docs/WORKFLOW_REFERENCE.md#workflow-10) |
| [5G](../current_panels.md#fig5g) | [PDF](Figure5/Figure5G.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [5H](../current_panels.md#fig5h) | [PDF](Figure5/Figure5H.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [5I](../current_panels.md#fig5i) | [PDF](Figure5/Figure5I.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [5J](../current_panels.md#fig5j) | [PDF](Figure5/Figure5J.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [6A](../current_panels.md#fig6a) | [PDF](Figure6/Figure6A.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [6B](../current_panels.md#fig6b) | [PDF](Figure6/Figure6B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [6C](../current_panels.md#fig6c) | [PDF](Figure6/Figure6C.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [6D](../current_panels.md#fig6d) | [PDF](Figure6/Figure6D.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [6E](../current_panels.md#fig6e) | [PDF](Figure6/Figure6E.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [6F](../current_panels.md#fig6f) | [PDF](Figure6/Figure6F.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [6G](../current_panels.md#fig6g) | [PDF](Figure6/Figure6G.pdf) | [enzyme_panel_zonation](../../docs/WORKFLOW_REFERENCE.md#workflow-enzyme_panel_zonation) |
| [6H](../current_panels.md#fig6h) | [PDF](Figure6/Figure6H.pdf) | [05](../../docs/WORKFLOW_REFERENCE.md#workflow-05) |
| [6I](../current_panels.md#fig6i) | [PDF](Figure6/Figure6I.pdf) | [spatial_sorting_design_schematic](../../docs/WORKFLOW_REFERENCE.md#workflow-spatial_sorting_design_schematic) |
| [6J](../current_panels.md#fig6j) | [PDF](Figure6/Figure6J.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [7A](../current_panels.md#fig7a) | [PDF](Figure7/Figure7A.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [7B](../current_panels.md#fig7b) | [PDF](Figure7/Figure7B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [7C](../current_panels.md#fig7c) | [PDF](Figure7/Figure7C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [7D](../current_panels.md#fig7d) | [PDF](Figure7/Figure7D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [7E](../current_panels.md#fig7e) | [PDF](Figure7/Figure7E.pdf) | [6BE_revised](../../docs/WORKFLOW_REFERENCE.md#workflow-6be_revised) |
| [7F](../current_panels.md#fig7f) | [PDF](Figure7/Figure7F.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [7G](../current_panels.md#fig7g) | [PDF](Figure7/Figure7G.pdf) | [6BE_revised](../../docs/WORKFLOW_REFERENCE.md#workflow-6be_revised) |
| [7H](../current_panels.md#fig7h) | [PDF](Figure7/Figure7H.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [7I](../current_panels.md#fig7i) | [PDF](Figure7/Figure7I.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [7J](../current_panels.md#fig7j) | [PDF](Figure7/Figure7J.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [7K](../current_panels.md#fig7k) | [PDF](Figure7/Figure7K.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [7L](../current_panels.md#fig7l) | [PDF](Figure7/Figure7L.pdf) | [16](../../docs/WORKFLOW_REFERENCE.md#workflow-16) |
| [7M](../current_panels.md#fig7m) | [PDF](Figure7/Figure7M.pdf) | [16](../../docs/WORKFLOW_REFERENCE.md#workflow-16) |
| [S1A](../current_panels.md#figs1a) | [PDF](FigureS1/FigureS1A.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S1B](../current_panels.md#figs1b) | [PDF](FigureS1/FigureS1B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S1C](../current_panels.md#figs1c) | [PDF](FigureS1/FigureS1C.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S1D](../current_panels.md#figs1d) | [PDF](FigureS1/FigureS1D.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S1E](../current_panels.md#figs1e) | [PDF](FigureS1/FigureS1E.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S1F](../current_panels.md#figs1f) | [PDF](FigureS1/FigureS1F.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S1G](../current_panels.md#figs1g) | [PDF](FigureS1/FigureS1G.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S1H](../current_panels.md#figs1h) | [PDF](FigureS1/FigureS1H.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S1I](../current_panels.md#figs1i) | [PDF](FigureS1/FigureS1I.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S2A](../current_panels.md#figs2a) | [PDF](FigureS2/FigureS2A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S2B](../current_panels.md#figs2b) | [PDF](FigureS2/FigureS2B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S2C](../current_panels.md#figs2c) | [PDF](FigureS2/FigureS2C.pdf) | [18](../../docs/WORKFLOW_REFERENCE.md#workflow-18) |
| [S2D](../current_panels.md#figs2d) | [PDF](FigureS2/FigureS2D.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S3A](../current_panels.md#figs3a) | [PDF](FigureS3/FigureS3A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S3B](../current_panels.md#figs3b) | [PDF](FigureS3/FigureS3B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S4A](../current_panels.md#figs4a) | [PDF](FigureS4/FigureS4A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S4B](../current_panels.md#figs4b) | [PDF](FigureS4/FigureS4B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S4C](../current_panels.md#figs4c) | [PDF](FigureS4/FigureS4C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S4D](../current_panels.md#figs4d) | [PDF](FigureS4/FigureS4D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S4E](../current_panels.md#figs4e) | [PDF](FigureS4/FigureS4E.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S4F](../current_panels.md#figs4f) | [PDF](FigureS4/FigureS4F.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S4G](../current_panels.md#figs4g) | [PDF](FigureS4/FigureS4G.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S4H](../current_panels.md#figs4h) | [PDF](FigureS4/FigureS4H.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S5A](../current_panels.md#figs5a) | [PDF](FigureS5/FigureS5A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S5B](../current_panels.md#figs5b) | [PDF](FigureS5/FigureS5B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S5C](../current_panels.md#figs5c) | [PDF](FigureS5/FigureS5C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S6A](../current_panels.md#figs6a) | [PDF](FigureS6/FigureS6A.pdf) | [18](../../docs/WORKFLOW_REFERENCE.md#workflow-18) |
| [S6B](../current_panels.md#figs6b) | [PDF](FigureS6/FigureS6B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S6C](../current_panels.md#figs6c) | [PDF](FigureS6/FigureS6C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S6D](../current_panels.md#figs6d) | [PDF](FigureS6/FigureS6D.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S6E](../current_panels.md#figs6e) | [PDF](FigureS6/FigureS6E.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S7A](../current_panels.md#figs7a) | [PDF](FigureS7/FigureS7A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S7B](../current_panels.md#figs7b) | [PDF](FigureS7/FigureS7B.pdf) | [25](../../docs/WORKFLOW_REFERENCE.md#workflow-25) |
| [S7C](../current_panels.md#figs7c) | [PDF](FigureS7/FigureS7C.pdf) | [25](../../docs/WORKFLOW_REFERENCE.md#workflow-25) |
| [S7D](../current_panels.md#figs7d) | [PDF](FigureS7/FigureS7D.pdf) | [25](../../docs/WORKFLOW_REFERENCE.md#workflow-25) |
| [S7E](../current_panels.md#figs7e) | [PDF](FigureS7/FigureS7E.pdf) | [25](../../docs/WORKFLOW_REFERENCE.md#workflow-25) |
| [S8A](../current_panels.md#figs8a) | [PDF](FigureS8/FigureS8A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S8B](../current_panels.md#figs8b) | [PDF](FigureS8/FigureS8B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S8C](../current_panels.md#figs8c) | [PDF](FigureS8/FigureS8C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S8D](../current_panels.md#figs8d) | [PDF](FigureS8/FigureS8D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S8E](../current_panels.md#figs8e) | [PDF](FigureS8/FigureS8E.pdf) | [33](../../docs/WORKFLOW_REFERENCE.md#workflow-33) |
| [S8F](../current_panels.md#figs8f) | [PDF](FigureS8/FigureS8F.pdf) | [33](../../docs/WORKFLOW_REFERENCE.md#workflow-33) |
| [S9A](../current_panels.md#figs9a) | [PDF](FigureS9/FigureS9A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S9B](../current_panels.md#figs9b) | [PDF](FigureS9/FigureS9B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S9C](../current_panels.md#figs9c) | [PDF](FigureS9/FigureS9C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S9D](../current_panels.md#figs9d) | [PDF](FigureS9/FigureS9D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S10A](../current_panels.md#figs10a) | [PDF](FigureS10/FigureS10A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S10B](../current_panels.md#figs10b) | [PDF](FigureS10/FigureS10B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S10C](../current_panels.md#figs10c) | [PDF](FigureS10/FigureS10C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S10D](../current_panels.md#figs10d) | [PDF](FigureS10/FigureS10D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S10E](../current_panels.md#figs10e) | [PDF](FigureS10/FigureS10E.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S10F](../current_panels.md#figs10f) | [PDF](FigureS10/FigureS10F.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S10G](../current_panels.md#figs10g) | [PDF](FigureS10/FigureS10G.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S10H](../current_panels.md#figs10h) | [PDF](FigureS10/FigureS10H.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S11A](../current_panels.md#figs11a) | [PDF](FigureS11/FigureS11A.pdf) | [26](../../docs/WORKFLOW_REFERENCE.md#workflow-26) |
| [S11B](../current_panels.md#figs11b) | [PDF](FigureS11/FigureS11B.pdf) | [sphingolipid_chain_length_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-sphingolipid_chain_length_panels) |
| [S12A](../current_panels.md#figs12a) | [PDF](FigureS12/FigureS12A.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S12B](../current_panels.md#figs12b) | [PDF](FigureS12/FigureS12B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S12C](../current_panels.md#figs12c) | [PDF](FigureS12/FigureS12C.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S13A](../current_panels.md#figs13a) | [PDF](FigureS13/FigureS13A.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S13B](../current_panels.md#figs13b) | [PDF](FigureS13/FigureS13B.pdf) | [enzyme_knockdown_class_survey](../../docs/WORKFLOW_REFERENCE.md#workflow-enzyme_knockdown_class_survey) |
| [S14A](../current_panels.md#figs14a) | [PDF](FigureS14/FigureS14A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S14B](../current_panels.md#figs14b) | [PDF](FigureS14/FigureS14B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S14C](../current_panels.md#figs14c) | [PDF](FigureS14/FigureS14C.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S14D](../current_panels.md#figs14d) | [PDF](FigureS14/FigureS14D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S14E](../current_panels.md#figs14e) | [PDF](FigureS14/FigureS14E.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S15A](../current_panels.md#figs15a) | [PDF](FigureS15/FigureS15A.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S15B](../current_panels.md#figs15b) | [PDF](FigureS15/FigureS15B.pdf) | [MOON_MANUSCRIPT](../../docs/WORKFLOW_REFERENCE.md#workflow-moon_manuscript) |
| [S16A](../current_panels.md#figs16a) | [PDF](FigureS16/FigureS16A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S16B](../current_panels.md#figs16b) | [PDF](FigureS16/FigureS16B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S16C](../current_panels.md#figs16c) | [PDF](FigureS16/FigureS16C.pdf) | [MOON_MANUSCRIPT](../../docs/WORKFLOW_REFERENCE.md#workflow-moon_manuscript) |
| [S17A](../current_panels.md#figs17a) | [PDF](FigureS17/FigureS17A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S17B](../current_panels.md#figs17b) | [PDF](FigureS17/FigureS17B.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S17C](../current_panels.md#figs17c) | [PDF](FigureS17/FigureS17C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S17D](../current_panels.md#figs17d) | [PDF](FigureS17/FigureS17D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S17E](../current_panels.md#figs17e) | [PDF](FigureS17/FigureS17E.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S18A](../current_panels.md#figs18a) | [PDF](FigureS18/FigureS18A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S18B](../current_panels.md#figs18b) | [PDF](FigureS18/FigureS18B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S18C](../current_panels.md#figs18c) | [PDF](FigureS18/FigureS18C.pdf) | [10](../../docs/WORKFLOW_REFERENCE.md#workflow-10) |
| [S18D](../current_panels.md#figs18d) | [PDF](FigureS18/FigureS18D.pdf) | [10](../../docs/WORKFLOW_REFERENCE.md#workflow-10) |
| [S19A](../current_panels.md#figs19a) | [PDF](FigureS19/FigureS19A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S19B](../current_panels.md#figs19b) | [PDF](FigureS19/FigureS19B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S19C](../current_panels.md#figs19c) | [PDF](FigureS19/FigureS19C.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S19D](../current_panels.md#figs19d) | [PDF](FigureS19/FigureS19D.pdf) | [29](../../docs/WORKFLOW_REFERENCE.md#workflow-29) |
| [S19E](../current_panels.md#figs19e) | [PDF](FigureS19/FigureS19E.pdf) | [29](../../docs/WORKFLOW_REFERENCE.md#workflow-29) |
| [S20A](../current_panels.md#figs20a) | [PDF](FigureS20/FigureS20A.pdf) | [23](../../docs/WORKFLOW_REFERENCE.md#workflow-23) |
| [S20B](../current_panels.md#figs20b) | [PDF](FigureS20/FigureS20B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S21A](../current_panels.md#figs21a) | [PDF](FigureS21/FigureS21A.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S21B](../current_panels.md#figs21b) | [PDF](FigureS21/FigureS21B.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S21C](../current_panels.md#figs21c) | [PDF](FigureS21/FigureS21C.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S22A](../current_panels.md#figs22a) | [PDF](FigureS22/FigureS22A.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S22B](../current_panels.md#figs22b) | [PDF](FigureS22/FigureS22B.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S22C](../current_panels.md#figs22c) | [PDF](FigureS22/FigureS22C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S22D](../current_panels.md#figs22d) | [PDF](FigureS22/FigureS22D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S22E](../current_panels.md#figs22e) | [PDF](FigureS22/FigureS22E.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S23A](../current_panels.md#figs23a) | [PDF](FigureS23/FigureS23A.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S23B](../current_panels.md#figs23b) | [PDF](FigureS23/FigureS23B.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S23C](../current_panels.md#figs23c) | [PDF](FigureS23/FigureS23C.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S23D](../current_panels.md#figs23d) | [PDF](FigureS23/FigureS23D.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S23E](../current_panels.md#figs23e) | [PDF](FigureS23/FigureS23E.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S24A](../current_panels.md#figs24a) | [PDF](FigureS24/FigureS24A.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S24B](../current_panels.md#figs24b) | [PDF](FigureS24/FigureS24B.pdf) | [10](../../docs/WORKFLOW_REFERENCE.md#workflow-10) |
| [S24C](../current_panels.md#figs24c) | [PDF](FigureS24/FigureS24C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S24D](../current_panels.md#figs24d) | [PDF](FigureS24/FigureS24D.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S25A](../current_panels.md#figs25a) | [PDF](FigureS25/FigureS25A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S25B](../current_panels.md#figs25b) | [PDF](FigureS25/FigureS25B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S25C](../current_panels.md#figs25c) | [PDF](FigureS25/FigureS25C.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [S25D](../current_panels.md#figs25d) | [PDF](FigureS25/FigureS25D.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [S25E](../current_panels.md#figs25e) | [PDF](FigureS25/FigureS25E.pdf) | [16](../../docs/WORKFLOW_REFERENCE.md#workflow-16) |
| [S25F](../current_panels.md#figs25f) | [PDF](FigureS25/FigureS25F.pdf) | [16](../../docs/WORKFLOW_REFERENCE.md#workflow-16) |
| [S26A](../current_panels.md#figs26a) | [PDF](FigureS26/FigureS26A.pdf) | [00d](../../docs/WORKFLOW_REFERENCE.md#workflow-00d) |
| [S26B](../current_panels.md#figs26b) | [PDF](FigureS26/FigureS26B.pdf) | [00d](../../docs/WORKFLOW_REFERENCE.md#workflow-00d) |
| [S26C](../current_panels.md#figs26c) | [PDF](FigureS26/FigureS26C.pdf) | [00d](../../docs/WORKFLOW_REFERENCE.md#workflow-00d) |
| [S26D](../current_panels.md#figs26d) | [PDF](FigureS26/FigureS26D.pdf) | [00d](../../docs/WORKFLOW_REFERENCE.md#workflow-00d) |
