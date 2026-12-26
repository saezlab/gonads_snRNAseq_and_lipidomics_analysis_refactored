# Cers6 by gonadal sex inside each hepatocyte zone (Figure S22G)

Written by `scripts/reports/enzyme_zone_by_sex.R`. Method:
[workflow 05 plan](../../../../docs/workflow_plans/05_zonation_analysis.md#figure-s22g-cers6-by-gonadal-sex-inside-each-zone).

| File | Content |
| --- | --- |
| `tables/enzyme_zone_by_sex_contrasts.csv` | The saved Workflow 05 contrasts of Table S24 for *Cers6*, *Sgms1*, *Scd1*, *Elovl6* and *Elovl1*: sex inside each zone (testes minus ovaries), zonation inside each gonadal sex (periportal minus pericentral) and their interaction. Unit: one SD of the scaled expression. `adj.P.Val` is the BH value of Table S24, over all genes of that contrast |
| `tables/enzyme_zone_by_sex_expression.csv` | The points of Figure S22G: scaled expression of the pericentral and of the periportal profile of each of the 43 FCG mice (21 with ovaries, 22 with testes) |
| `input_sha256.csv` | The three inputs and their SHA-256 |

Nothing is refitted. The script checks on every run that the group means of the points reproduce the
saved contrasts.
