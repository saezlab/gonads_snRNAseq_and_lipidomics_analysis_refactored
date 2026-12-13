# csb177 Cyp2e1/Cyp2f2 RNA FISH: section metadata

Inputs of [Workflow 23](../../../docs/workflow_plans/23_gdx_rna_fish_zonation.md).

| File | Content |
| --- | --- |
| `csb177_fish_samples.csv` | 17 mice: group (`f_s_v` female sham, `m_s_v` male sham, `m_g_v` male GDX), pump status, sex, surgery and treatment, extracted from the csb177 sci-RNA-seq metadata workbook |
| `acquisition.tsv` | One row per scanned slide (18): full-resolution series, size, pixel size (µm), channel names and exposures, read from the slide metadata |
| `excluded_scans.csv` | The 24 November 2026 scan of CSB177_41, replaced by its 4 December rescan |

The raw slides are 18 Olympus VS200 `.vsi` scans (10×, 0.65 µm per pixel; 8.8 GB)
on the DKFZ analysis share at
`/omics/odcf/analysis/OE0538_projects/DO-0012/imaging/dkfz/20261204_gdx_fish/`.
They are not distributed with this repository. Only the FITC (Cyp2e1) and Cy3
(Cyp2f2) channels were transferred, so there is no nuclear stain. Vessel
morphology agrees with the channel assignment: FITC surrounds central veins and
Cy3 surrounds portal tracts.
