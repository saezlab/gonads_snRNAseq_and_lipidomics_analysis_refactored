# Current figure panels

These individual panels are ready for manual figure assembly and final polishing.
The [manuscript index](../current_panels.md) links panels to analyses. The local catalog at
`results/runs/manuscript_catalog.json` links plotted data and any matching assembled proofs.

The script named in the Workflow column is the canonical producer: re-running it reproduces
the file here exactly, page size included, and a change to a panel is made there and nowhere
else. For Figures 1B, 1C and 1D that is `saved_manuscript_panels`
(`scripts/reports/saved_panels_lipids.R`). `scripts/figures/figure_1.R` holds an earlier
source block for the same three panels and drew them at other page sizes until the saved
route took over their layouts; it is kept for reference only, and the
page sizes here are the ones `FCGL_Fig1.ai` links at 100%.

The lines, frames and heading that run between panels are three artboard-sized pages,
`Figure1/Figure1_connectors.pdf`, `Figure3/Figure3_connectors.pdf` and `Figure4/Figure4_connectors.pdf`, drawn by
`scripts/reports/figure_connectors.R` ([checksums](connector_manifest.csv)). Each is linked at
100% with its top left corner on the artboard's, below the panels.

`scripts/reports/assemble_main_figures.py` puts the panels, the connector pages and the
artwork's own panel letters back on the artboard of `FCGL_Fig1.ai` ... `FCGL_Fig6.ai`, every panel at
100%, from the geometry measured in [main_figure_layout.csv](main_figure_layout.csv).

[Panel file checksums](panel_manifest.csv) · [Full supplementary figures](full_supp_figures/README.md) · [Full main figures](full_main_figures/README.md) · [Panels that left the main figures](orphaned_panels/README.md)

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
| [1K](../current_panels.md#fig1k) | [PDF](Figure1/Figure1K.pdf) | [sphingolipid_chain_length_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-sphingolipid_chain_length_panels) |
| [2A](../current_panels.md#fig2a) | [PDF](Figure2/Figure2A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [2B](../current_panels.md#fig2b) | [PDF](Figure2/Figure2B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [2C](../current_panels.md#fig2c) | [PDF](Figure2/Figure2C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [2D](../current_panels.md#fig2d) | [PDF](Figure2/Figure2D.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [2E](../current_panels.md#fig2e) | [PDF](Figure2/Figure2E.pdf) | [10](../../docs/WORKFLOW_REFERENCE.md#workflow-10) |
| [2F](../current_panels.md#fig2f) | [PDF](Figure2/Figure2F.pdf) | [26](../../docs/WORKFLOW_REFERENCE.md#workflow-26) |
| [2G](../current_panels.md#fig2g) | [PDF](Figure2/Figure2G.pdf) | [enzyme_knockdown_arm_grid](../../docs/WORKFLOW_REFERENCE.md#workflow-enzyme_knockdown_arm_grid) |
| [2H](../current_panels.md#fig2h) | [PDF](Figure2/Figure2H.pdf) | [enzyme_knockdown_arm_grid](../../docs/WORKFLOW_REFERENCE.md#workflow-enzyme_knockdown_arm_grid) |
| [3A](../current_panels.md#fig3a) | [PDF](Figure3/Figure3A.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [3B](../current_panels.md#fig3b) | [PDF](Figure3/Figure3B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [3C](../current_panels.md#fig3c) | [PDF](Figure3/Figure3C.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [3D](../current_panels.md#fig3d) | [PDF](Figure3/Figure3D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [3E](../current_panels.md#fig3e) | [PDF](Figure3/Figure3E.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [3F](../current_panels.md#fig3f) | [PDF](Figure3/Figure3F.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [3G](../current_panels.md#fig3g) | [PDF](Figure3/Figure3G.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [3H](../current_panels.md#fig3h) | [PDF](Figure3/Figure3H.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [3I](../current_panels.md#fig3i) | [PDF](Figure3/Figure3I.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [3J](../current_panels.md#fig3j) | [PDF](Figure3/Figure3J.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [3K](../current_panels.md#fig3k) | [PDF](Figure3/Figure3K.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [4A](../current_panels.md#fig4a) | [PDF](Figure4/Figure4A.pdf) | [10](../../docs/WORKFLOW_REFERENCE.md#workflow-10) |
| [4B](../current_panels.md#fig4b) | [PDF](Figure4/Figure4B.pdf) | [10](../../docs/WORKFLOW_REFERENCE.md#workflow-10) |
| [4C](../current_panels.md#fig4c) | [PDF](Figure4/Figure4C.pdf) | [10](../../docs/WORKFLOW_REFERENCE.md#workflow-10) |
| [4D](../current_panels.md#fig4d) | [PDF](Figure4/Figure4D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [4E](../current_panels.md#fig4e) | [PDF](Figure4/Figure4E.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [4F](../current_panels.md#fig4f) | [PDF](Figure4/Figure4F.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [4G](../current_panels.md#fig4g) | [PDF](Figure4/Figure4G.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [4H](../current_panels.md#fig4h) | [PDF](Figure4/Figure4H.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [4I](../current_panels.md#fig4i) | [PDF](Figure4/Figure4I.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [4J](../current_panels.md#fig4j) | [PDF](Figure4/Figure4J.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [4K](../current_panels.md#fig4k) | [PDF](Figure4/Figure4K.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [5A](../current_panels.md#fig5a) | [PDF](Figure5/Figure5A.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [5B](../current_panels.md#fig5b) | [PDF](Figure5/Figure5B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [5C](../current_panels.md#fig5c) | [PDF](Figure5/Figure5C.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [5D](../current_panels.md#fig5d) | [PDF](Figure5/Figure5D.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [5E](../current_panels.md#fig5e) | [PDF](Figure5/Figure5E.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [5F](../current_panels.md#fig5f) | [PDF](Figure5/Figure5F.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [6A](../current_panels.md#fig6a) | [PDF](Figure6/Figure6A.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [6B](../current_panels.md#fig6b) | [PDF](Figure6/Figure6B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [6C](../current_panels.md#fig6c) | [PDF](Figure6/Figure6C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [6D](../current_panels.md#fig6d) | [PDF](Figure6/Figure6D.pdf) | [6BE_revised](../../docs/WORKFLOW_REFERENCE.md#workflow-6be_revised) |
| [6E](../current_panels.md#fig6e) | [PDF](Figure6/Figure6E.pdf) | [6BE_revised](../../docs/WORKFLOW_REFERENCE.md#workflow-6be_revised) |
| [6F](../current_panels.md#fig6f) | [PDF](Figure6/Figure6F.pdf) | [cf453_gene_lipid_by_diet](../../docs/WORKFLOW_REFERENCE.md#workflow-cf453_gene_lipid_by_diet) |
| [6G](../current_panels.md#fig6g) | [PDF](Figure6/Figure6G.pdf) | [cf453_gene_lipid_by_diet](../../docs/WORKFLOW_REFERENCE.md#workflow-cf453_gene_lipid_by_diet) |
| [6H](../current_panels.md#fig6h) | [PDF](Figure6/Figure6H.pdf) | [cf453_gene_lipid_by_diet](../../docs/WORKFLOW_REFERENCE.md#workflow-cf453_gene_lipid_by_diet) |
| [6I](../current_panels.md#fig6i) | [PDF](Figure6/Figure6I.pdf) | [cf453_gene_lipid_by_diet](../../docs/WORKFLOW_REFERENCE.md#workflow-cf453_gene_lipid_by_diet) |
| [S1A](../current_panels.md#figs1a) | [PDF](FigureS1/FigureS1A.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S1B](../current_panels.md#figs1b) | [PDF](FigureS1/FigureS1B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S1C](../current_panels.md#figs1c) | [PDF](FigureS1/FigureS1C.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S1D](../current_panels.md#figs1d) | [PDF](FigureS1/FigureS1D.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S1E](../current_panels.md#figs1e) | [PDF](FigureS1/FigureS1E.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S1F](../current_panels.md#figs1f) | [PDF](FigureS1/FigureS1F.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S1G](../current_panels.md#figs1g) | [PDF](FigureS1/FigureS1G.pdf) | [18](../../docs/WORKFLOW_REFERENCE.md#workflow-18) |
| [S1H](../current_panels.md#figs1h) | [PDF](FigureS1/FigureS1H.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S1I](../current_panels.md#figs1i) | [PDF](FigureS1/FigureS1I.pdf) | [55](../../docs/WORKFLOW_REFERENCE.md#workflow-55) |
| [S2A](../current_panels.md#figs2a) | [PDF](FigureS2/FigureS2A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S2B](../current_panels.md#figs2b) | [PDF](FigureS2/FigureS2B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S2C](../current_panels.md#figs2c) | [PDF](FigureS2/FigureS2C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S2D](../current_panels.md#figs2d) | [PDF](FigureS2/FigureS2D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S2E](../current_panels.md#figs2e) | [PDF](FigureS2/FigureS2E.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S2F](../current_panels.md#figs2f) | [PDF](FigureS2/FigureS2F.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S3A](../current_panels.md#figs3a) | [PDF](FigureS3/FigureS3A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S3B](../current_panels.md#figs3b) | [PDF](FigureS3/FigureS3B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S3C](../current_panels.md#figs3c) | [PDF](FigureS3/FigureS3C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S3D](../current_panels.md#figs3d) | [PDF](FigureS3/FigureS3D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S3E](../current_panels.md#figs3e) | [PDF](FigureS3/FigureS3E.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S3F](../current_panels.md#figs3f) | [PDF](FigureS3/FigureS3F.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S3G](../current_panels.md#figs3g) | [PDF](FigureS3/FigureS3G.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S3H](../current_panels.md#figs3h) | [PDF](FigureS3/FigureS3H.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S3I](../current_panels.md#figs3i) | [PDF](FigureS3/FigureS3I.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S4A](../current_panels.md#figs4a) | [PDF](FigureS4/FigureS4A.pdf) | [18](../../docs/WORKFLOW_REFERENCE.md#workflow-18) |
| [S4B](../current_panels.md#figs4b) | [PDF](FigureS4/FigureS4B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S4C](../current_panels.md#figs4c) | [PDF](FigureS4/FigureS4C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S4D](../current_panels.md#figs4d) | [PDF](FigureS4/FigureS4D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S4E](../current_panels.md#figs4e) | [PDF](FigureS4/FigureS4E.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S4F](../current_panels.md#figs4f) | [PDF](FigureS4/FigureS4F.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S5A](../current_panels.md#figs5a) | [PDF](FigureS5/FigureS5A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S5B](../current_panels.md#figs5b) | [PDF](FigureS5/FigureS5B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S5C](../current_panels.md#figs5c) | [PDF](FigureS5/FigureS5C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S5D](../current_panels.md#figs5d) | [PDF](FigureS5/FigureS5D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S5E](../current_panels.md#figs5e) | [PDF](FigureS5/FigureS5E.pdf) | [33](../../docs/WORKFLOW_REFERENCE.md#workflow-33) |
| [S5F](../current_panels.md#figs5f) | [PDF](FigureS5/FigureS5F.pdf) | [55](../../docs/WORKFLOW_REFERENCE.md#workflow-55) |
| [S5G](../current_panels.md#figs5g) | [PDF](FigureS5/FigureS5G.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S5H](../current_panels.md#figs5h) | [PDF](FigureS5/FigureS5H.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S5I](../current_panels.md#figs5i) | [PDF](FigureS5/FigureS5I.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S6A](../current_panels.md#figs6a) | [PDF](FigureS6/FigureS6A.pdf) | [25](../../docs/WORKFLOW_REFERENCE.md#workflow-25) |
| [S6B](../current_panels.md#figs6b) | [PDF](FigureS6/FigureS6B.pdf) | [25](../../docs/WORKFLOW_REFERENCE.md#workflow-25) |
| [S6C](../current_panels.md#figs6c) | [PDF](FigureS6/FigureS6C.pdf) | [25](../../docs/WORKFLOW_REFERENCE.md#workflow-25) |
| [S6D](../current_panels.md#figs6d) | [PDF](FigureS6/FigureS6D.pdf) | [25](../../docs/WORKFLOW_REFERENCE.md#workflow-25) |
| [S6E](../current_panels.md#figs6e) | [PDF](FigureS6/FigureS6E.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S6F](../current_panels.md#figs6f) | [PDF](FigureS6/FigureS6F.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S6G](../current_panels.md#figs6g) | [PDF](FigureS6/FigureS6G.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S6H](../current_panels.md#figs6h) | [PDF](FigureS6/FigureS6H.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S7A](../current_panels.md#figs7a) | [PDF](FigureS7/FigureS7A.pdf) | [sphingolipid_chain_length_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-sphingolipid_chain_length_panels) |
| [S7B](../current_panels.md#figs7b) | [PDF](FigureS7/FigureS7B.pdf) | [26](../../docs/WORKFLOW_REFERENCE.md#workflow-26) |
| [S7C](../current_panels.md#figs7c) | [PDF](FigureS7/FigureS7C.pdf) | [55](../../docs/WORKFLOW_REFERENCE.md#workflow-55) |
| [S7D](../current_panels.md#figs7d) | [PDF](FigureS7/FigureS7D.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S7E](../current_panels.md#figs7e) | [PDF](FigureS7/FigureS7E.pdf) | [53](../../docs/WORKFLOW_REFERENCE.md#workflow-53) |
| [S7F](../current_panels.md#figs7f) | [PDF](FigureS7/FigureS7F.pdf) | [53](../../docs/WORKFLOW_REFERENCE.md#workflow-53) |
| [S7G](../current_panels.md#figs7g) | [PDF](FigureS7/FigureS7G.pdf) | [54](../../docs/WORKFLOW_REFERENCE.md#workflow-54) |
| [S8A](../current_panels.md#figs8a) | [PDF](FigureS8/FigureS8A.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S8B](../current_panels.md#figs8b) | [PDF](FigureS8/FigureS8B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S8C](../current_panels.md#figs8c) | [PDF](FigureS8/FigureS8C.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S8D](../current_panels.md#figs8d) | [PDF](FigureS8/FigureS8D.pdf) | [enzyme_knockdown_arm_grid](../../docs/WORKFLOW_REFERENCE.md#workflow-enzyme_knockdown_arm_grid) |
| [S9A](../current_panels.md#figs9a) | [PDF](FigureS9/FigureS9A.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S9B](../current_panels.md#figs9b) | [PDF](FigureS9/FigureS9B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S9C](../current_panels.md#figs9c) | [PDF](FigureS9/FigureS9C.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S9D](../current_panels.md#figs9d) | [PDF](FigureS9/FigureS9D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S9E](../current_panels.md#figs9e) | [PDF](FigureS9/FigureS9E.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S10A](../current_panels.md#figs10a) | [PDF](FigureS10/FigureS10A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S10B](../current_panels.md#figs10b) | [PDF](FigureS10/FigureS10B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S10C](../current_panels.md#figs10c) | [PDF](FigureS10/FigureS10C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S10D](../current_panels.md#figs10d) | [PDF](FigureS10/FigureS10D.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S11A](../current_panels.md#figs11a) | [PDF](FigureS11/FigureS11A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S11B](../current_panels.md#figs11b) | [PDF](FigureS11/FigureS11B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S11C](../current_panels.md#figs11c) | [PDF](FigureS11/FigureS11C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S11D](../current_panels.md#figs11d) | [PDF](FigureS11/FigureS11D.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S11E](../current_panels.md#figs11e) | [PDF](FigureS11/FigureS11E.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S11F](../current_panels.md#figs11f) | [PDF](FigureS11/FigureS11F.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S12A](../current_panels.md#figs12a) | [PDF](FigureS12/FigureS12A.pdf) | [MOON_MANUSCRIPT](../../docs/WORKFLOW_REFERENCE.md#workflow-moon_manuscript) |
| [S12B](../current_panels.md#figs12b) | [PDF](FigureS12/FigureS12B.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S12C](../current_panels.md#figs12c) | [PDF](FigureS12/FigureS12C.pdf) | [MOON_MANUSCRIPT](../../docs/WORKFLOW_REFERENCE.md#workflow-moon_manuscript) |
| [S13A](../current_panels.md#figs13a) | [PDF](FigureS13/FigureS13A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S13B](../current_panels.md#figs13b) | [PDF](FigureS13/FigureS13B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S13C](../current_panels.md#figs13c) | [PDF](FigureS13/FigureS13C.pdf) | [10](../../docs/WORKFLOW_REFERENCE.md#workflow-10) |
| [S13D](../current_panels.md#figs13d) | [PDF](FigureS13/FigureS13D.pdf) | [10](../../docs/WORKFLOW_REFERENCE.md#workflow-10) |
| [S13E](../current_panels.md#figs13e) | [PDF](FigureS13/FigureS13E.pdf) | [10](../../docs/WORKFLOW_REFERENCE.md#workflow-10) |
| [S13F](../current_panels.md#figs13f) | [PDF](FigureS13/FigureS13F.pdf) | [10](../../docs/WORKFLOW_REFERENCE.md#workflow-10) |
| [S13G](../current_panels.md#figs13g) | [PDF](FigureS13/FigureS13G.pdf) | [05](../../docs/WORKFLOW_REFERENCE.md#workflow-05) |
| [S13H](../current_panels.md#figs13h) | [PDF](FigureS13/FigureS13H.pdf) | [23](../../docs/WORKFLOW_REFERENCE.md#workflow-23) |
| [S14A](../current_panels.md#figs14a) | [PDF](FigureS14/FigureS14A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S14B](../current_panels.md#figs14b) | [PDF](FigureS14/FigureS14B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S14C](../current_panels.md#figs14c) | [PDF](FigureS14/FigureS14C.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S14D](../current_panels.md#figs14d) | [PDF](FigureS14/FigureS14D.pdf) | [29](../../docs/WORKFLOW_REFERENCE.md#workflow-29) |
| [S14E](../current_panels.md#figs14e) | [PDF](FigureS14/FigureS14E.pdf) | [23](../../docs/WORKFLOW_REFERENCE.md#workflow-23) |
| [S14F](../current_panels.md#figs14f) | [PDF](FigureS14/FigureS14F.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S14G](../current_panels.md#figs14g) | [PDF](FigureS14/FigureS14G.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S15A](../current_panels.md#figs15a) | [PDF](FigureS15/FigureS15A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S15B](../current_panels.md#figs15b) | [PDF](FigureS15/FigureS15B.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S15C](../current_panels.md#figs15c) | [PDF](FigureS15/FigureS15C.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S15D](../current_panels.md#figs15d) | [PDF](FigureS15/FigureS15D.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S15E](../current_panels.md#figs15e) | [PDF](FigureS15/FigureS15E.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S15F](../current_panels.md#figs15f) | [PDF](FigureS15/FigureS15F.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S15G](../current_panels.md#figs15g) | [PDF](FigureS15/FigureS15G.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S15H](../current_panels.md#figs15h) | [PDF](FigureS15/FigureS15H.pdf) | [05](../../docs/WORKFLOW_REFERENCE.md#workflow-05) |
| [S16A](../current_panels.md#figs16a) | [PDF](FigureS16/FigureS16A.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S16B](../current_panels.md#figs16b) | [PDF](FigureS16/FigureS16B.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S16C](../current_panels.md#figs16c) | [PDF](FigureS16/FigureS16C.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S16D](../current_panels.md#figs16d) | [PDF](FigureS16/FigureS16D.pdf) | [24](../../docs/WORKFLOW_REFERENCE.md#workflow-24) |
| [S17A](../current_panels.md#figs17a) | [PDF](FigureS17/FigureS17A.pdf) | [55](../../docs/WORKFLOW_REFERENCE.md#workflow-55) |
| [S17B](../current_panels.md#figs17b) | [PDF](FigureS17/FigureS17B.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S17C](../current_panels.md#figs17c) | [PDF](FigureS17/FigureS17C.pdf) | [33](../../docs/WORKFLOW_REFERENCE.md#workflow-33) |
| [S17D](../current_panels.md#figs17d) | [PDF](FigureS17/FigureS17D.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S17E](../current_panels.md#figs17e) | [PDF](FigureS17/FigureS17E.pdf) | [07](../../docs/WORKFLOW_REFERENCE.md#workflow-07) |
| [S17F](../current_panels.md#figs17f) | [PDF](FigureS17/FigureS17F.pdf) | [enzyme_panel_zonation](../../docs/WORKFLOW_REFERENCE.md#workflow-enzyme_panel_zonation) |
| [S17G](../current_panels.md#figs17g) | [PDF](FigureS17/FigureS17G.pdf) | [05](../../docs/WORKFLOW_REFERENCE.md#workflow-05) |
| [S17H](../current_panels.md#figs17h) | [PDF](FigureS17/FigureS17H.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S17I](../current_panels.md#figs17i) | [PDF](FigureS17/FigureS17I.pdf) | [05](../../docs/WORKFLOW_REFERENCE.md#workflow-05) |
| [S18A](../current_panels.md#figs18a) | [PDF](FigureS18/FigureS18A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S18B](../current_panels.md#figs18b) | [PDF](FigureS18/FigureS18B.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S18C](../current_panels.md#figs18c) | [PDF](FigureS18/FigureS18C.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S18D](../current_panels.md#figs18d) | [PDF](FigureS18/FigureS18D.pdf) | [00d](../../docs/WORKFLOW_REFERENCE.md#workflow-00d) |
| [S18E](../current_panels.md#figs18e) | [PDF](FigureS18/FigureS18E.pdf) | [00d](../../docs/WORKFLOW_REFERENCE.md#workflow-00d) |
| [S19A](../current_panels.md#figs19a) | [PDF](FigureS19/FigureS19A.pdf) | [51](../../docs/WORKFLOW_REFERENCE.md#workflow-51) |
| [S19B](../current_panels.md#figs19b) | [PDF](FigureS19/FigureS19B.pdf) | [51](../../docs/WORKFLOW_REFERENCE.md#workflow-51) |
| [S19C](../current_panels.md#figs19c) | [PDF](FigureS19/FigureS19C.pdf) | [saved_manuscript_panels](../../docs/WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels) |
| [S19D](../current_panels.md#figs19d) | [PDF](FigureS19/FigureS19D.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [S19E](../current_panels.md#figs19e) | [PDF](FigureS19/FigureS19E.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [S19F](../current_panels.md#figs19f) | [PDF](FigureS19/FigureS19F.pdf) | [16](../../docs/WORKFLOW_REFERENCE.md#workflow-16) |
| [S19G](../current_panels.md#figs19g) | [PDF](FigureS19/FigureS19G.pdf) | [16](../../docs/WORKFLOW_REFERENCE.md#workflow-16) |
| [S19H](../current_panels.md#figs19h) | [PDF](FigureS19/FigureS19H.pdf) | [cf453_fcg_networks](../../docs/WORKFLOW_REFERENCE.md#workflow-cf453_fcg_networks) |
| [S19I](../current_panels.md#figs19i) | [PDF](FigureS19/FigureS19I.pdf) | [cf453_fcg_networks](../../docs/WORKFLOW_REFERENCE.md#workflow-cf453_fcg_networks) |
| [S19J](../current_panels.md#figs19j) | [PDF](FigureS19/FigureS19J.pdf) | [cf453_fcg_networks](../../docs/WORKFLOW_REFERENCE.md#workflow-cf453_fcg_networks) |
| [S19K](../current_panels.md#figs19k) | [PDF](FigureS19/FigureS19K.pdf) | [cf453_fcg_networks](../../docs/WORKFLOW_REFERENCE.md#workflow-cf453_fcg_networks) |
| [S19L](../current_panels.md#figs19l) | [PDF](FigureS19/FigureS19L.pdf) | [cf453_fcg_networks](../../docs/WORKFLOW_REFERENCE.md#workflow-cf453_fcg_networks) |
| [S19M](../current_panels.md#figs19m) | [PDF](FigureS19/FigureS19M.pdf) | [cf453_fcg_networks](../../docs/WORKFLOW_REFERENCE.md#workflow-cf453_fcg_networks) |
| [S19N](../current_panels.md#figs19n) | [PDF](FigureS19/FigureS19N.pdf) | [cf453_fcg_networks](../../docs/WORKFLOW_REFERENCE.md#workflow-cf453_fcg_networks) |
| [S19O](../current_panels.md#figs19o) | [PDF](FigureS19/FigureS19O.pdf) | [cf453_fcg_networks](../../docs/WORKFLOW_REFERENCE.md#workflow-cf453_fcg_networks) |
| [S19P](../current_panels.md#figs19p) | [PDF](FigureS19/FigureS19P.pdf) | [cf453_fcg_networks](../../docs/WORKFLOW_REFERENCE.md#workflow-cf453_fcg_networks) |
| [S20A](../current_panels.md#figs20a) | [PDF](FigureS20/FigureS20A.pdf) | [19](../../docs/WORKFLOW_REFERENCE.md#workflow-19) |
| [S20B](../current_panels.md#figs20b) | [PDF](FigureS20/FigureS20B.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [S20C](../current_panels.md#figs20c) | [PDF](FigureS20/FigureS20C.pdf) | [6BE_revised](../../docs/WORKFLOW_REFERENCE.md#workflow-6be_revised) |
| [S20D](../current_panels.md#figs20d) | [PDF](FigureS20/FigureS20D.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [S20E](../current_panels.md#figs20e) | [PDF](FigureS20/FigureS20E.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [S20F](../current_panels.md#figs20f) | [PDF](FigureS20/FigureS20F.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [S20G](../current_panels.md#figs20g) | [PDF](FigureS20/FigureS20G.pdf) | [15](../../docs/WORKFLOW_REFERENCE.md#workflow-15) |
| [S21A](../current_panels.md#figs21a) | [PDF](FigureS21/FigureS21A.pdf) | [59](../../docs/WORKFLOW_REFERENCE.md#workflow-59) |
| [S21B](../current_panels.md#figs21b) | [PDF](FigureS21/FigureS21B.pdf) | [59](../../docs/WORKFLOW_REFERENCE.md#workflow-59) |
| [S21C](../current_panels.md#figs21c) | [PDF](FigureS21/FigureS21C.pdf) | [59](../../docs/WORKFLOW_REFERENCE.md#workflow-59) |
