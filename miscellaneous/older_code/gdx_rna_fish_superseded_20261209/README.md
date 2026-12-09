# Superseded GDX RNA FISH analyses (7–8 December 2026)

These scripts are the two earlier readouts of the csb177 Cyp2e1/Cyp2f2 RNA FISH
sections that [Workflow 23](../../../docs/workflow_plans/23_gdx_rna_fish_zonation.md)
replaced. They are kept so that the replaced results can be interpreted. They are
not current entry points, and their outputs are not part of the published results.

Both readouts depend on staining intensity. Cyp2f2 expression is lower in male
GDX livers, and the male GDX sections have about half the Cyp2f2 staining contrast
of the shams, so an intensity-dependent readout cannot separate less periportal
tissue from lower Cyp2f2 expression. Workflow 23's locally standardised
segmentation is invariant to gain and offset and was adopted instead.

| Readout | Scripts | Result at the time | Why it was replaced |
| --- | --- | --- | --- |
| Otsu threshold area | `fish_zone_area.py`, `fish_zone_area_summary.py` | Cyp2f2-positive area 8.1 points lower in GDX, p = 0.002 | Thresholded area tracks staining contrast across slides (r = 0.86) |
| Lobular profiles | `fish_lobular_profile.py`, `fish_lobular_profile_summary.py`, `fish_lobular_invariance.py` | Smaller Cyp2f2 domain in GDX, 16% versus 22%, p = 0.002 | Invariant to gain and offset, but the profile shape still follows Cyp2f2 expression level |

`run_all.sh` is the original orchestrator. It ran the current segmentation by
default and these two analyses with `--all`. Its paths refer to the original
`fcgl_paper/gdx_fish/` folder, outside this repository. The numbers above are
from that folder's results, which remain on the DKFZ analysis share; the folder
was moved, unchanged, to `fcgl_paper/archive_20261209/gdx_fish/` on 2026-12-09. The files
here are byte-identical copies; the [import ledger](../../../docs/provenance/gdx_rna_fish_import_20261209.csv)
lists their SHA-256.
