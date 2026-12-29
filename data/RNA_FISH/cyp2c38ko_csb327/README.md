# csb327 Cyp2e1/Cyp2f2 RNA FISH: male Cyp2c38 hetKO versus wild type

Inputs of [Workflow 23](../../../docs/workflow_plans/23_gdx_rna_fish_zonation.md), `--cohort=cyp2c38ko`.

| File | Content |
| --- | --- |
| `csb327_fish_samples.csv` | 12 male mice, 6 wild type (`m_wt`) and 6 hetKO (`m_hetko`); genotypes from `data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv`. `pump_status` is `none`: no mouse was operated |
| `acquisition.tsv` | One row per slide: full-resolution series, size, pixel size (µm), FITC and Cy3 exposures, and the plane index of each probe (`plane0`, `plane1`) |
| `excluded_scans.csv` | Header only: no scan is excluded |

The raw slides are 12 Olympus VS200 `.vsi` scans (10×, 0.65 µm per pixel; 2.5 GB) of 17 December 2026 at
`/omics/odcf/analysis/OE0538_projects/DO-0012/imaging/dkfz/20261217_cyp2c38ko_fish/`. They are not distributed
with this repository. Channels are DAPI, FITC (Cyp2e1) and Cy3 (Cyp2f2), so the probes are planes 1 and 2, not 0 and 1
as in the csb177 scans.

**Exposure is confounded with genotype.** Cy3 (Cyp2f2) exposure is 0.445 s for every wild-type section and 0.726 s for
every hetKO section, so Cyp2f2 intensity cannot be compared between genotypes. FITC (Cyp2e1) is 1.0 s throughout.
