# Statistical analysis plan, version 1.1: English summary with dated change log

**Manuscript:** Opposing maternal metabolic pathways and birth weight in extremely preterm infants

**Status of this document.** The analysis plan was written in Chinese, dated 29 September 2026, and frozen before any of the analyses reported in the manuscript were run (v1.0). It was revised once on the same day after the analysis code had been executed and the first results were seen (v1.1), and amended once before submission (v1.2, 7 December 2026). The revision log at the end of this document records every change, its trigger and its effect on the reported results. No hypothesis, primary contrast or significance threshold was changed at any point.

This is a structured English summary prepared so that reviewers can read the pre-specified elements without a translation. It reproduces every element that the manuscript describes as pre-specified. The full Chinese-language plan, including the data dictionaries and the script inventory, is available from the corresponding author.

---

## 1. Design and analysis sets

A secondary analysis of one site's return from the Chinese Neonatal Network (CHNN) registry, site 072, with external comparisons. Entry required gestational age below 32 weeks or birth weight below 1,500 g. Two submission batches were merged after a batch-effect check. Twins were counted as individual infants, and this was pre-specified rather than decided after inspection.

Analysis sets, in the order used:

1. Four-group comparison: all 384 infants, with infants whose maternal exposure fields were missing or recorded as unknown counted as unexposed so that the full denominator is preserved.
2. Simultaneous model: 373 infants; eleven infants were excluded for missing covariates. The nine infants of unknown exposure status were counted as unexposed in the four-group comparison.
3. MIMIC-III external comparison: 7,992 neonatal admissions, of which 4,948 have a recorded birth weight, 149 of them exposed.
4. MIMIC-IV external comparison (added in v1.2): 13,729 neonatal intensive-care admissions, 13,112 with a birth-weight DRG band, 546 exposed.

## 2. Hypotheses, in the order tested

**H1 (primary).** Maternal diabetes and hypertensive disease of pregnancy act on birth weight as independent pathways in opposite directions. The test is the pathway contrast (hypertension minus diabetes) from a single model containing both exposures. This contrast is estimated in the whole analysed cohort and does not depend on the size of the co-exposed group. This was fixed as the primary hypothesis before analysis, in preference to any comparison involving the co-exposed group.

**H2 (secondary).** The effect of maternal diabetes on birth weight is smaller in the most immature infants. Four formulations were pre-specified (section 4.4); the standardised contrast across cohorts was fixed as primary, and the other three are reported alongside it whatever their result.

**H3 (secondary).** The diabetes pathway reproduces in an external database in the same direction. Two-sample Mendelian randomisation of liability to gestational diabetes is used for direction only, not for magnitude.

Secondary and exploratory analyses were addition-scale comparison, a diabetes by hypertension product term, gestational-age stratification, E-values, and the sample size that would be required to exclude cancellation.

## 3. Exposure and outcome definitions

Exposures were taken from structured maternal variables in the registry, not from infant diagnosis codes: `Diabetics` (n = 60, pre-gestational and gestational diabetes as recorded by the contributing site) and `HypertensionPreclampsia` (n = 75); 19 mothers carried both. Exposures are binary; no glycaemic or blood-pressure severity measure was available, and this was stated as a limitation before analysis.

The outcome was birth weight in grams, measured at birth. Covariates were sex, gestational age in weeks and submission batch.

In MIMIC-III the exposure was ICD-9 775.0 (infant of a diabetic mother). A sensitivity analysis widened this to 648.0x and 648.8x and produced no additional exposed infants, which established that the maternal codes are not recorded on the neonatal record at all.

In MIMIC-IV the exposure was ICD-9 775.0 or ICD-10 P70.0/P70.1, and the outcome was the APR-DRG birth-weight band.

## 4. Statistical methods

### 4.1 Four-group comparison

Group means with standard deviations; differences from the reference group with 95% confidence intervals; standardised mean differences against the reference group.

### 4.2 Simultaneous model

Both exposures entered together with batch, sex and gestational age. The pathway contrast was tested by a Wald test using the covariance of the two coefficients. A product term for diabetes by hypertension was pre-specified as a secondary analysis.

### 4.3 Additivity and cancellation

The observed co-exposed difference was compared with the sum of the two single-exposure differences. A departure was to be reported with its standard error and tested, and the interpretation was pre-specified as "compatible with cancellation" rather than "cancellation", because the co-exposed group is small. The sample size required to detect the observed departure at 80% power, two-sided 5%, was pre-specified as an analysis rather than added afterwards.

### 4.4 Effect modification by gestational age

Four formulations were fixed in advance and all four are reported:

1. standardised contrast across cohorts (pre-specified primary);
2. standardised contrast within MIMIC-III;
3. binary regression interaction, birth weight on exposure by preterm indicator;
4. continuous regression interaction, birth weight on exposure by gestational age in weeks.

The plan anticipated that these could disagree, because regression interaction terms assume a homogeneous variance. It also fixed in advance that if the gradient across strata were non-monotone, a non-significant meta-regression slope was an expected result and must not be used to deny a difference between strata.

### 4.5 Two-sample Mendelian randomisation

Genetic liability to gestational diabetes (FinnGen `GEST_DIABETES`) at four consecutive releases (R5, R9, R10, R11), against maternal-effect birth weight from the EGG consortium, which is z-scored, so estimates are in standard deviations of birth weight per log-OR of liability. Instruments at P < 5 x 10^-8, harmonised by rsID, distance-pruned at 1 Mb, LD-pruned at r2 < 0.001 in the 1000 Genomes Phase 3 European panel. Inverse-variance weighting as the pre-specified estimator, with weighted median and MR-Egger as pleiotropy-robust checks, and an outlier-robust specification as a post hoc sensitivity. All four releases were to be reported rather than one chosen, because instrument availability determines the estimate. The same instruments were applied to the fetal-genotype file as a directional diagnostic.

### 4.6 MIMIC-III external comparison

Complete-case analysis, multiple imputation (M = 20, chained equations, variables: exposure, sex, admission year, gestational-age band, hypoglycaemia, respiratory distress syndrome, intraventricular haemorrhage, necrotising enterocolitis, bronchopulmonary dysplasia, asphyxia, birth weight; Rubin's rules) and inverse-probability weighting on the full 7,992 (logistic model for having a recorded weight; weights 1/propensity score). The plan was revised (v1.1) to make all three primary reports rather than treating imputation and weighting as sensitivity analyses, because the complete-case estimate proved to be inflated by 31.6%.

### 4.7 MIMIC-IV external comparison (added v1.2)

Complete-case and weighted logistic regression for a birth weight below 2,000 g, adjusted for preterm coding and calendar year, with a proportional-odds sensitivity across bands.

### 4.8 Sensitivity analyses (added v1.2)

Exclusion of the nine infants of unknown exposure status from the four-group comparison; standard errors clustered on the mother, allowing for twins counted as individual infants; removal of the two instruments that are themselves birth-weight loci.

## 5. Missing data

Missingness in the CHNN return was handled as described in section 1 and was pre-specified to be reported rather than imputed. Missingness in MIMIC-III was analysed as a substantive feature of the database rather than as a nuisance, and the plan fixed in advance that the direction of the residual bias would be reported if the missingness proved to depend on the outcome.

## 6. Power

Power for the primary contrast and for the co-exposed comparison was calculated before analysis from the observed standard deviations, and the minimum detectable effect at 80% power is reported for every estimate that carries a claim.

## 7. Change log

### 7.1 Version 1.0 to 1.1, 29 September 2026

Seven amendments, all recorded in the original plan. None of them altered a hypothesis, a primary contrast or a significance threshold. In summary: the two submission batches were confirmed to be poolable and pooled; the exclusion of the other available databases was documented with the counts that established it; the requirement to report the standardised and regression-based interaction formulations side by side was made explicit; the non-monotonicity caveat was written in; the four-estimator reporting for MIMIC-III was upgraded from sensitivity to primary; two limitations (non-monotone gradient, exposure not upgradable to a continuous measure) were added.

### 7.2 Version 1.1 to 1.2, 7 December 2026 (before submission)

| Date | Change | Reason | Effect on results |
|---|---|---|---|
| 2026-12-07 | Removed the multivariable Mendelian randomisation (MVMR) analysis and all of its output from the genetic layer, from the Methods, the Results and the supplementary tables | The analysis set the cross-liability association to zero and fitted no intercept, so its coefficients were identical to the single-variable inverse-variance estimate while its standard errors were inflated three- to four-fold by the residual variance. It could not answer the conditional question it appeared to answer, and reporting it as MVMR would have been a methodological misuse | None. No MVMR estimate entered any primary result, table or abstract |
| 2026-12-07 | Added a second external comparison in MIMIC-IV, using the APR-DRG birth-weight band as an ordinal outcome | The diabetes pathway had one external database; a second, in a different coding era and with a different recording mechanism, was available and tests the direction of the association | None on the primary results. Reported separately, with the banded outcome explicitly stated to be incomparable in size with the gram-scale estimates |
| 2026-12-07 | Added two sensitivity analyses: exclusion of the nine infants of unknown exposure status, and standard errors clustered on the mother (349 clusters, 24 twin pairs) | Twins were counted as individual infants and non-independence was not previously tested | Four-group differences changed by 2 g or less; the pathway contrast interval moved from -512.1 to -302.9 to -513.3 to -301.7; the product term P = 0.031 to 0.026. No conclusion changed |
| 2026-12-07 | Stated how the nine infants of unknown exposure status are handled: counted as unexposed in the four-group comparison; the simultaneous model (n = 373) excluded eleven infants for missing covariates | The original plan did not specify it | Reference group 268 including them, 259 excluding them; results unchanged |

### 7.3 What was not changed

The primary hypothesis, the pathway contrast as the primary test, the standardised formulation as the primary effect-modification analysis, all significance thresholds, and the rule that all four FinnGen releases are reported are unchanged from version 1.0. No analysis was added in response to an unfavourable result; the two additions above add a database and two sensitivity checks, and the one removal deletes an analysis that could not deliver what it claimed.
