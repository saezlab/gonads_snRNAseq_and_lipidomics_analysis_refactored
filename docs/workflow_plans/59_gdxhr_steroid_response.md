# Workflow 59 · Did the female gonadectomy null come from a weak liver or a weak perturbation?

Gonadectomy moves the male hepatocyte sex programme a long way and the female one hardly at
all. Two readings are possible: the female **liver** responds weakly, or the female
**perturbation** is weak. The plasma steroids decide between them, because they measure the
perturbation directly. [Workflow 59](../../scripts/workflows/59_gdxhr_steroid_response.R)
is also what the reviewer responses on activational hormone action (points 1.7, 7, 8, 1.5 and
1.14) have so far lacked: evidence that the intended hormone exposure was achieved, so that a
null replacement arm cannot be dismissed as a failed pump.

## Method

- **Input.** `data/metabolomics/plasma_steroids_lcms/gdxhr_steroids_area_ratio.csv`
  (Workflow 58). **Area ratios, never concentrations** — that run carries no external
  calibration.
- **Which mice.** The repository's own two rules, from `gdx_hormone_fit()` in
  `scripts/reports/cohort_panels_gdx.R`, so that no third convention is created. **Rule A**,
  the 38 mice that still had a pump, for the four replacement contrasts. **Rule B**, all 22
  vehicle mice, for sham-versus-gonadectomy and sham male versus sham female, because no
  hormone was intended for a vehicle mouse. Every output row carries `rule` and `n_mice`.
  `gs_assert_exclusion()` enforces the excluded set (csb177_19, _26, _29, _31, _35, _37, all
  male) and both rules' arm sizes, and the exclusion is read from the **recorded pump status
  and never from a hormone value** — the test proves it by permuting every hormone value and
  checking that membership does not move.
- **Censoring.** 11 of 44 estradiol and 5 of 44 testosterone values are `n.d.`, and they fall
  exactly where they hurt: 2 of 6 sham and 2 of 5 ovariectomised females. Left-censoring with
  **per-animal limits** (`DL_area / IS_area_i`), handled by
  `survreg(Surv(lo, hi, type = "interval2") ~ 0 + arm, dist = "gaussian")` on log2 area ratio.
  The estimand is a geometric mean, which is also why it is stable where a four-animal median
  is not. `--half-limit` and `--all-animals` are the sensitivities.
- **Response axes, external to this cohort.** Top 250 up and down by
  `Testes vs Ovaries_tval_Hepatocytes` (Table S3) on GDXHR hepatocyte pseudobulk logCPM, and
  top 100 each way by `Testes vs Ovaries_tval` (Table S1) on the Workflow 49 GDXHR lipid
  matrix (635 of 1,129 lipids carry an FCG weight). Rule A reads `gdx_hormone_cell_types`,
  rule B `gdx_cell_types` — the three pumpless vehicle males are not in the eight-group
  object, exactly as in `gdx_vehicle_gene_fit()`. Scaled by the cohort's own intact shams:
  0 = mean(f_s_v), 1 = mean(m_s_v). The bootstrap resamples animals within arm, so the
  correlation between the response and the span it is divided by is in the interval.
- **The decisive comparison.** Male sensitivity = male response / male perturbation, in span
  units per log2 unit lost. Times the measured female perturbation, that is the response
  ovariectomy *should* have produced at male sensitivity. The gap against the observed female
  response is what separates a weak liver from a weak perturbation.

## Results

Run 2 January 2027, seed 20270102, 20,000 bootstrap draws.

**Perturbation, rule B (22 vehicle mice), fold change with 95% CI**

| contrast | testosterone | estradiol |
| --- | --- | --- |
| male gonadectomy vs sham | **0.033x [0.009, 0.112], p = 4.1e-07** (a 30.1-fold fall, 95% CI 8.1 to 112) | 0.73x [0.27, 1.95], p = 0.53 |
| female gonadectomy vs sham | 1.45x [0.38, 5.5], p = 0.58 | **0.58x [0.21, 1.61], p = 0.30** (a 1.71-fold fall) |
| sham male vs sham female | **25.5x [7.2, 90.8], p = 5.5e-07** | **1.20x [0.47, 3.07], p = 0.70** |

The last cell is the one to read twice: **intact males and intact females do not differ
measurably in plasma estradiol in this assay**, so the ovariectomy contrast may be bounded by
the instrument rather than by biology.

**Pump validation, rule A (38 pump-retaining mice), against the vehicle arm of the same sex**

| pump | its own hormone | the other hormone |
| --- | --- | --- |
| female GDX + T | testosterone **4.8x [1.10, 21.1], p = 0.037** | estradiol 1.39x [0.50, 3.9], p = 0.53 |
| female GDX + E | estradiol **13.0x [4.74, 35.3], p = 5.7e-07** | testosterone 1.17x [0.27, 5.1], p = 0.83 |
| male GDX + T | testosterone **13.6x [2.44, 75.6], p = 0.0029** | estradiol 0.60x [0.19, 1.9], p = 0.38 |
| male GDX + E (n = 3) | estradiol **10.6x [3.17, 35.5], p = 1.3e-04** | testosterone 0.25x [0.03, 2.0], p = 0.19 |

Every pump raised its own hormone and left the other where it was.

**Response and scaling, rule B, in fractions of the sham-female-to-sham-male span**

| | hepatocyte expression | liver lipidome |
| --- | --- | --- |
| castration | **0.706 [0.587, 0.821]**, p = 1.5e-05 | **0.920 [0.650, 1.234]**, p = 0.0096 |
| ovariectomy | **0.093 [−0.006, 0.177]**, p = 0.12 | −0.031 [−0.539, 0.322], p = 0.89 |
| male sensitivity, span per log2 lost | 0.144 [0.099, 0.239] | 0.187 [0.116, 0.332] |
| predicted female response at male sensitivity | **0.111 [−0.103, 0.370]** | 0.145 [−0.136, 0.507] |
| observed − predicted | **−0.018 [−0.296, 0.213], p = 0.88** | −0.176 [−0.825, 0.288], p = 0.47 |

The female hepatic response is **not smaller than expected per unit of hormone withdrawn**;
it was given far less to respond to. The minimum detectable effect rules out the obvious
objection: the female comparison resolves **17.6%** of the span at 80% power against the male
comparison's 27.2%, so the female null is the better-powered test, not the weaker one. On
lipids both are poor (69.6% and 91.5%) and no lipid conclusion should rest on them.

**Arm-level corroboration, rule A, across all eight arms** (weighted by arm size): the
hepatic score tracks log2 testosterone — expression +0.434 score units per doubling
[0.055, 0.814], p = 0.032 (12.9% of the expression span, against the 14.4% sensitivity
computed a different way); lipids +0.262 [0.110, 0.414], p = 0.0069 — and not log2 estradiol
(p = 0.71 and p = 0.96). Eight points and arms differing in more than one way, so this is
corroboration, not a test.

**Sensitivities.** `--all-animals` (44): castration 30.1x becomes a weaker estimate in the
rule-A arms and the testosterone pump 13.6x becomes 7.5x, because the pumpless animals dilute
their arms; the rule-B female numbers do not move. `--half-limit`: ovariectomy 1.71x becomes
1.81x and the female E pump 13.0x becomes 17.1x; nothing else moves, because the arms that
carry the other conclusions have no censoring.

## Vulnerabilities

- **The test is weak in one direction.** The prediction interval spans −10% to +37% of the
  span, so it contains both the male sensitivity and zero. It shows the female null is
  **consistent** with a weak perturbation; it cannot exclude that murine ovarian estradiol
  contributes little to the hepatic sex phenotype, which is instead set by androgen and
  growth-hormone pulsatility. Do not write (a) as if it excluded (b).
- **The assay floor.** With intact males and females indistinguishable on estradiol, the
  1.71-fold ovariectomy contrast may be the instrument's resolution rather than biology.
- **The cross-hormone assumption.** Comparing the sexes in "span per log2 unit lost" assumes
  one log2 unit of testosterone and one of estradiol are comparable perturbations. They are
  almost certainly not. It is a scaling argument, not a potency claim.
- **Never write the GDX estradiol dose null as evidence that estradiol does not matter.** Its
  bound admits up to 50.9% of the ovaries-to-testes span.
- **Organisational effects are out of reach.** Gonadectomy at 6 weeks says nothing about what
  was laid down before 6 weeks or during puberty.
- **Testosterone is pulsatile.** The intact shams span a hundredfold within one arm
  (1.77e-04 to 1.88e-02), so a single terminal bleed is a poor estimate of exposure. That
  bears on every graded hormone analysis, here and in FCG.
- **The male estradiol arm is three animals.** Anything resting on it must say so.
- **DHT is flat across all eight arms including the testosterone-pump arms**, so that channel
  is almost certainly a non-specific peak. It is drawn in the box-plot panel for honesty and
  must not be interpreted. Open: query the facility, or drop the channel?

## Outputs

`results/runs/workflow59_gdxhr_steroid_response/tables/` (promoted to
`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gdxhr_steroid_response/`):
eleven tables plus `input_provenance.csv` and `session_info.txt`. Candidate panels, not yet
placed in a figure: `results/figure_panels/_candidates/gdxhr_plasma_steroids_by_arm.pdf`,
`gdxhr_hormone_perturbation.pdf`, `gdxhr_response_vs_perturbation.pdf`.
