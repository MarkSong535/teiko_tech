# Immune Cell Analysis for Loblaw Bio

This report covers the five-population PBMC panel in `cell-count.csv` and one question: does baseline immune composition predict miraclib response?

It mostly does not. Relative frequencies at baseline separate responders from non-responders no better than chance. The one baseline signal that holds up is total measured cell yield: responders have more measured cells per sample. The CD4 T-cell result is significant under one analysis and not under another, so it is a lead rather than a finding.

## Findings for Barry Zuckerkorn

- **Baseline relative frequencies do not separate the groups.** Testing the five-population composition as a whole gave p = 0.631, and a baseline model built on composition alone reached a pooled held-out AUROC of 0.510.
- **Total measured cells are the strongest baseline signal.** Adjusted for project, age, and sex, responders had about 3,627 more measured cells per sample (95% CI 2,701 to 4,553). Total count on its own reached a pooled AUROC of 0.662 across the two held-out projects. The same direction appeared in all 12 project, condition, and treatment groups with recorded responses, so it is not specific to the melanoma PBMC miraclib cohort.
- **The CD4 T-cell result depends on the analysis.** The subject-level rank test that the pipeline runs gave Holm-adjusted p = 0.062. A comparison of adjusted mean frequencies across all visits, run as a sensitivity analysis, gave +0.65 percentage points in responders (95% CI +0.22 to +1.09, Holm-adjusted p = 0.018). The baseline-only difference was +0.18 points with an interval that crosses zero, and the across-visit estimate includes follow-up measurements.
- **Three baseline ratios showed nothing.** CD4/CD8, NK/CD8, and monocytes over measured lymphocytes all had absolute rank-biserial effects below 0.06 and Holm-adjusted p of 0.634 or higher.

## Data audit and cohort

The database contains all 10,500 unique samples and all 52,500 original population counts, and the stored counts match the CSV by sample and by population. All 3,500 subjects have exactly one sample at each recorded visit: 0, 7, and 14. Every population count is positive, sample totals fall between 84,247 and 122,788, and the five percentages sum to 100% within floating point precision. The 1,422 samples with a blank response belong to 474 healthy untreated subjects; every treated subject has a recorded response.

**Cohort.** Of 885 melanoma subjects treated with miraclib, 229 contributed whole-blood samples from `prj2`. Restricting to PBMC leaves 656 subjects, 1,968 samples across the three visits, and 656 at baseline. In this dataset `prj1` and `prj3` supplied only PBMC and `prj2` supplied only whole blood, so project and sample type cannot be separated in any comparison that involves `prj2`. That is why `prj2` is excluded from the main analysis. Recorded treatments were miraclib, phauximab, and none; there were no quintazide records.

| Project | Baseline samples and subjects | Responders | Non-responders | Female | Male | Response rate (95% Wilson CI) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| prj1 | 384 | 195 | 189 | 182 | 202 | 50.8% (45.8% to 55.7%) |
| prj3 | 272 | 136 | 136 | 130 | 142 | 50.0% (44.1% to 55.9%) |
| **Total** | **656** | **331** | **325** | **312** | **344** | **50.5%** |

The response groups are well matched. Mean baseline age was 64.5 in responders and 63.9 in non-responders. The groups were 44.4% and 50.8% female, which is enough of a difference to adjust for and not enough to explain the effects reported below.

## Relative frequencies and changes over time

**The pipeline test.** For each population, the pipeline compares one arithmetic mean percentage per subject across the three visits using a two-sided Mann-Whitney U test, with Holm correction across the five populations. All five populations land above the adjusted 0.05 threshold. The closest is CD4 T cells, where median subject-level frequencies were 30.21% in responders and 29.82% in non-responders (raw p = 0.0124, adjusted p = 0.0621).

**Adjusted differences.** These regressions estimate the size of the differences rather than only ranking them. Effects are responder minus non-responder, in percentage points, with one observation per subject, adjusted for project, baseline age, and sex. Confidence intervals use HC3 heteroskedasticity-robust standard errors and are pointwise. The last column corrects for five tests of the three-visit averages.

| Population | Baseline mean, responders | Baseline mean, non-responders | Adjusted baseline difference (95% CI) | Adjusted three-visit mean difference (95% CI) | Three-visit Holm p |
| --- | ---: | ---: | ---: | ---: | ---: |
| B cell | 10.09% | 9.77% | +0.28 (−0.21 to +0.77) | −0.23 (−0.51 to +0.05) | 0.448 |
| CD8 T cell | 24.82% | 25.00% | −0.19 (−0.92 to +0.53) | −0.06 (−0.48 to +0.35) | 0.920 |
| CD4 T cell | 29.98% | 29.83% | +0.18 (−0.58 to +0.94) | **+0.65 (+0.22 to +1.09)** | **0.018** |
| NK cell | 15.22% | 15.17% | +0.06 (−0.54 to +0.67) | −0.22 (−0.55 to +0.11) | 0.570 |
| Monocyte | 19.90% | 20.22% | −0.32 (−0.99 to +0.34) | −0.14 (−0.52 to +0.23) | 0.920 |

Three things about that CD4 row. It is consistent across projects, +0.60 points in `prj1` and +0.73 in `prj3`. It does not depend on covariate adjustment: an unadjusted Welch test of the same means gives raw p = 0.0045, against p = 0.0036 after adjustment. The rank test and the mean test disagree because they weight differences in the distributions differently, and the mean-based estimate comes from a sensitivity analysis, so it should be labelled exploratory.

**Visit-specific contrasts.** The CD4 gap is largest at visit 7 (+1.04 points, 95% CI +0.25 to +1.83, Holm p = 0.150 across 15 population-by-visit tests) and is +0.75 points at visit 14 (95% CI −0.03 to +1.52). No visit-specific comparison survives correction.

**Paired changes.** Each participant's own baseline percentage was subtracted from their own follow-up percentage. No difference in change survives Holm correction across ten tests. The smallest adjusted p was 0.206, for B-cell frequency at visit 14 (−0.84 points, 95% CI −1.55 to −0.13, pointwise). Responders and non-responders do not appear to move differently over the 14 days.

**Whole-composition sensitivity.** The five proportions carry four independent dimensions, because they sum to one. A joint four-degree-of-freedom Wald test on isometric log-ratio coordinates with the same covariates gave raw p of 0.631 at baseline, 0.0616 at visit 7, 0.0406 at visit 14, 0.217 and 0.0977 for the two changes from baseline, and 0.0128 for the three-visit mean of the coordinates. None of the six joint tests survives Holm correction; the smallest adjusted p was 0.0769.

## Baseline relationships among immune cell populations

This section looks at how the populations relate to one another, rather than how much of each is present.

The analysis used one baseline PBMC count profile per subject across `prj1` and `prj3`, and all 656 profiles contributed to the ten population pairs. The pairwise export reports Spearman ρ for measured counts and percentages, plus the standard deviation σ of the natural log of each count ratio, overall and split by response. The log ratio cancels any common multiplier within a sample, so a smaller σ means a more consistent ratio across subjects. Positive counts are used for each pair. [Lovell et al., *PLOS Computational Biology*](https://doi.org/10.1371/journal.pcbi.1004075)

- **CD4 and CD8 T cells have the most stable ratio overall**, with log-ratio σ 0.307 against a range of 0.307 to 0.455 across all ten pairs. Spearman ρ is −0.238 for measured counts and −0.397 for percentages, and the shared percentage denominator amplifies that inverse pattern. A negative correlation is not evidence that one population suppresses the other.
- **All ten log ratios are more variable in responders.** For CD4/CD8, σ is 0.326 in responders and 0.286 in non-responders. These summaries pool the projects and describe cross-subject variation only.

The three exploratory ratios below describe the balance between the CD4 and CD8 T-cell compartments, NK cells relative to CD8 T cells, and monocytes relative to the four measured lymphocyte populations combined. Each row is a two-sided Mann-Whitney U test, with Holm correction across the three ratios. Positive rank-biserial effects mean higher ratios in responders. These pooled tests are unadjusted for project, age, and sex.

| Baseline ratio | Responder median | Non-responder median | Rank-biserial effect | Holm p |
| --- | ---: | ---: | ---: | ---: |
| CD4 / CD8 T cells | 1.228 | 1.199 | +0.024 | 1.000 |
| NK / CD8 T cells | 0.605 | 0.613 | +0.005 | 1.000 |
| Monocytes / measured lymphocytes | 0.244 | 0.254 | −0.056 | 0.634 |

These are broad PBMC counts that measure relative abundance. There are no markers for activation, exhaustion, or antigen specificity, and the CSV has no tumor tissue or tumor burden measurements. In a separate melanoma study of pembrolizumab, the reported association involved a specific activated CD8 T-cell phenotype measured against tumor burden, which is the level of detail a mechanism would need. [Huang et al., *Nature*](https://doi.org/10.1038/nature22079)

## Total measured cell counts

At baseline, responders averaged 101,780 measured cells (median 100,689) and non-responders averaged 98,130 (median 97,796). The adjusted difference of 3,627 cells is about 3.7% of the non-responder baseline mean. Estimated separately by project, the age- and sex-adjusted differences are +3,283 for `prj1` (95% CI +2,087 to +4,480) and +4,103 for `prj3` (95% CI +2,619 to +5,586).

| Comparison | Adjusted difference in measured cells | 95% CI | Holm p |
| --- | ---: | ---: | ---: |
| Baseline | +3,627 | +2,701 to +4,553 | 2.70 × 10⁻¹³ |
| Visit 7 | +3,224 | +2,311 to +4,138 | 3.67 × 10⁻¹¹ |
| Visit 14 | +3,247 | +2,329 to +4,165 | 3.67 × 10⁻¹¹ |
| Change from baseline to visit 7 | −402 | −1,703 to +898 | 1.000 |
| Change from baseline to visit 14 | −379 | −1,690 to +931 | 1.000 |

The difference is present at every visit and does not change over time. Responders start higher and stay higher by a similar amount.

All five baseline population counts have positive adjusted point estimates, from +413 monocytes to +1,265 CD4 T cells. In the five-test absolute-count family, CD4 T cells (Holm p = 0.015) and B cells (+642, Holm p = 0.045) clear the adjusted threshold. Absolute differences of this size are compatible with the small percentage differences, because the denominator is larger in responders.

**Does it generalize?** As a specificity check, 3,026 treated subjects with recorded responses were split into 12 project, condition, and treatment groups. Age- and sex-adjusted baseline differences are positive in all 12, from +2,337 to +5,287 cells, and all 12 survive correction within this exploratory family (largest Holm p = 0.0027). The pattern holds under phauximab as well as miraclib, in carcinoma as well as melanoma, and in the whole-blood project.

**What it could still mean.** Repeated total-count measurements from the same subject in the target cohort are only weakly correlated (pairwise Pearson r = 0.027 to 0.082), and the CSV carries no specimen volume, acquisition target, handling, or batch fields. Total measured cells could reflect biology, sample yield, or processing, and the available fields cannot separate those explanations. The weak within-subject correlation does argue against total count being a stable property of the participant.

## Baseline prediction with each project held out

Each model was fit on baseline subjects from one target-cohort project and scored on the other, then the projects were swapped. Predictors were standardized using training data only. Logistic models used a fixed L2 penalty of strength 1 on the summed negative log-likelihood, with the intercept left unpenalized. Relative frequencies were encoded as four Helmert isometric log-ratio coordinates. The reference model assigned the training project's response prevalence to every subject in the held-out project. No visit 7 or 14 values entered any model.

| Baseline predictors | AUROC in prj1 | AUROC in prj3 | Pooled held-out AUROC (95% CI) | Pooled Brier score |
| --- | ---: | ---: | ---: | ---: |
| Training prevalence | 0.500 | 0.500 | 0.496 | 0.2500 |
| Age and sex | 0.548 | 0.528 | 0.529 (0.485 to 0.573) | 0.2495 |
| Relative composition | 0.506 | 0.509 | 0.510 (0.467 to 0.556) | 0.2516 |
| Age, sex, and composition | 0.524 | 0.519 | 0.522 (0.479 to 0.568) | 0.2516 |
| **Total count** | **0.650** | **0.680** | **0.662 (0.621 to 0.702)** | **0.2297** |
| Age, sex, composition, and total count | 0.634 | 0.669 | 0.648 (0.606 to 0.690) | 0.2327 |

Total count beats age and sex by +0.133 pooled AUROC (paired 95% CI +0.072 to +0.193). Adding demographics and composition on top of total count changes AUROC by −0.014 (95% CI −0.031 to +0.004), which is no gain. Lower Brier scores mean smaller mean squared probability error. The prevalence reference produces slightly different constant scores in the two projects, which is why its pooled AUROC reads 0.496 while each project reads 0.500.

Intervals use 4,000 paired subject bootstrap draws stratified by held-out project and response, with a fixed seed of 24019. They cover uncertainty in the held-out subjects given the fitted scores. Performance in a project that has not been seen before is unknown.

These results are associations with recorded response, not causal effects. The file supplies neither response definitions and timing nor a design that supports estimating the comparative effect of treatment. The strongest baseline signal is a measured-count association shared across cohorts, with modest discrimination in the two PBMC projects available here.

## Source and reproduction

The analysis used the repository's `cell-count.csv` (SHA-256 `011373475d37417d4131d4a06efeb58df89c4adc76451a5efa48a535ed293c82`).

Run `make setup` and then `make pipeline` to regenerate the database, summary table, subject-level rank tests, boxplots, baseline cohort counts, baseline population associations, and baseline immune-cell ratio tests.

| Artifact | Link |
| --- | --- |
| Response comparison | [outputs/response_comparison.csv](outputs/response_comparison.csv) |
| Boxplots | [outputs/response_boxplots.html](outputs/response_boxplots.html) |
| Baseline associations | [outputs/baseline_population_associations.csv](outputs/baseline_population_associations.csv) |
| Baseline ratios | [outputs/baseline_response_ratios.csv](outputs/baseline_response_ratios.csv) |

The covariate-adjusted regressions, joint log-ratio tests, total-count comparisons, and held-out prediction models were run separately from the pipeline, using the same SQLite `sample_summary` view joined to sample and subject metadata, with one row per subject at each visit after pivoting the five populations. The regression contrast is the coefficient for `response = yes` in a model with an intercept, response, centered age, sex, and a project indicator; within-project fits drop the project indicator. Holm adjustments apply within each stated family of tests.
