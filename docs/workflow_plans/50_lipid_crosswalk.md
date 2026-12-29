# Workflow 50 · Matching lipids between experiments

The FCG livers are the reference. [Workflow 50](../../scripts/workflows/50_lipid_crosswalk.py)
decides which lipid of each other experiment is the same compound as which FCG
lipid, and writes `../misc/data/metabolomics/lipid_crosswalk.csv`:

```sh
python3 -I scripts/workflows/50_lipid_crosswalk.py --output=results/runs/lipid_crosswalk [--promote]
```

It needs pandas and statsmodels. Run [Workflow 49](49_lipid_feature_dedup.md)
first.

## Rule

1. **Retention-time shift.** Per experiment and ion mode, a LOWESS curve is
   fitted to the retention-time differences of ions that carry the same name
   and adduct in both runs. The median remaining difference of each lipid
   class with at least five such ions is also removed.
2. **Match.** Two ions of the same mode are the same compound when they have
   the same molecular formula and lie within 0.10 min after that correction.
   Each FCG lipid is matched at most once per experiment.
3. **Name.** A matched lipid takes its FCG name. The name in its own
   experiment stays in the `lipid` column.

Lipids that share an FCG name but are a different peak are not matched, and
carry an `@experiment` suffix so that no join by name can pair them. The 0 to
11 lipids per experiment whose retention time cannot be compared keep the name
match and are flagged `name_untestable`.

## Why not names alone

MS-DIAL assigns acyl chains per run, so one peak can have two names and one
name can sit on two peaks. The sex difference in the livers of five other
cohorts was compared with that in the FCG livers:

| Kind of match | n | Spearman rho with FCG |
| --- | --- | --- |
| Same name, same peak | 3,084 | 0.66 |
| Different name, same peak (added by this rule) | 469 | 0.50 |
| Same name, different peak (removed by this rule) | 144 | 0.06 |

Pairs drawn at random within a lipid class give 0.03 to 0.11.

## Is the oldest run a fair reference?

The other runs elute a median 0.13 to 0.76 min later than the FCG run. After
correction the median difference is zero, and 5 to 15% of ions with the same
name, held out of the fit, remain more than 0.10 min apart. The later liver
runs do no better as a reference (6.6 to 8.1% on average, FCG 8.2%). The
correction is weaker below 4 min, where 14 to 20% remain apart.

Most FCG lipids that are missing from the cultured hepatocytes were not
annotated there at all, mainly lipids of low abundance in liver. They are
untested in those experiments, which is not evidence against an association.

## Known limits

- In CSB336 the FCG name PA(16:0_18:2) is given to a peak that MS-DIAL calls
  PA 16:1_18:1 in that run. The phosphatidic acid correction rests on five
  anchors, so the acyl chains of that peak are tentative.
- 20:3 phospholipids of the 2025 hepatocyte cultures elute about 0.3 min later
  than in liver and are not matched; PS(16:0_20:3) and PI(38:3) are examples.
