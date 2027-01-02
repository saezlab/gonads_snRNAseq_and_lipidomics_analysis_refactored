# Figure 1J per-class tests: two numbers in commit c58f782 are wrong

Commit `c58f782` ("Figure 1J tests each lipid class, and says what the test
finds") added the per-class tests drawn on Figure 1J. The table it produced,
`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/figure_script_source_data/Figure1J_class_tests.csv`,
is correct. Two numbers **in that commit's message** are not. A commit message
cannot be amended once the commit exists, so the correction is recorded here.

| | commit message says | the table says |
| --- | --- | --- |
| SM concordance, BH-adjusted | q = 0.37 | **q = 0.2461** |
| classes significantly post-menopausal | "Eight of the fourteen" | **seven** |

The first was the nominal p multiplied by the fourteen classes (0.0266 x 14 =
0.372), not the Benjamini-Hochberg step-down the script actually applies.
The second counted HexCer twice: HexCer is significant on the menopause axis
(q = 0.0436) but its median is **negative**, so it is the one *pre*-menopausal
class, not one of the post-menopausal ones. Eight classes are significant on
that axis; seven of them are post-menopausal.

The seven are Cer, SM, DG, LPE, PE, TG and PI. Neither correction changes a
conclusion: no class is significantly concordant either way, no class is both
female-biased and pre-menopausal, and SM and PI still carry the dagger for
being both female-biased (q = 0.0031 and 0.0047) and post-menopausal
(q = 0.0088 and 0.0034).

The corrected figures are the ones printed in the Figure 1J entry of
`docs/manuscript_index.json` and `results/current_panels.md`, and they are what
any manuscript or letter text should quote. Both are recomputable from the
table alone; `scripts/reports/cohort_panels_plasma.R` writes it.

Later the same day the dagger was dropped from the panel at James's request, so
these tests are no longer drawn. The table keeps them, with the columns renamed
to `concordant`, `female_and_pre` and `female_and_post`, and gains the share of
species on each side of zero that the panel's shading is based on.
