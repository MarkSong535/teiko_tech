# Immune Cell Analysis for Loblaw Bio

One question about the five-population PBMC panel in `cell-count.csv`: does baseline immune composition predict miraclib response? Mostly no. Relative frequencies at baseline separate the groups no better than chance. Total measured cell yield is the signal that holds: responders have more measured cells per sample, and averaging the three draws per subject raises held-out discrimination to 0.759 once the two on-treatment draws are included. CD4 T-cell percentages differ across visits in one analysis and not another, so that result stays exploratory.

## Findings for Barry Zuckerkorn

- **Total measured cells are the strongest baseline signal.** Adjusted for project, age, and sex, responders had about 3,627 more measured cells per sample (95% CI 2,701 to 4,553). Total count alone reached a pooled held-out AUROC of 0.662, and the same direction appeared in all 12 project, condition, and treatment groups with recorded responses.
- **Three draws from the same subject sharpen that signal.** Averaging the total measured cells across visits 0, 7, and 14 raised held-out AUROC from 0.662 to 0.759 (paired gain +0.096, 95% CI +0.061 to +0.135). The follow-up draws were taken during treatment, so that version of the predictor belongs to monitoring rather than selection at entry.
- **Relative frequencies do not separate the groups.** The joint baseline composition test gave p = 0.631, and composition alone reached a pooled held-out AUROC of 0.510. Three baseline ratios, CD4/CD8, NK/CD8, and monocytes over measured lymphocytes, all had absolute rank-biserial effects below 0.06 and Holm-adjusted p of 0.634 or higher.
- **CD4 T-cell percentages were slightly higher in responders when averaged across visits.** The exploratory mean difference was +0.65 percentage points (95% CI +0.22 to +1.09, Holm-adjusted p = 0.036 across ten comparisons). Baseline alone was +0.18 points (95% CI −0.58 to +0.94), and the subject-level rank test gave Holm-adjusted p = 0.062. The across-visit estimate includes follow-up measurements.
- **Quintazide does not appear in the data.** The 3,500 subjects record miraclib (1,565), phauximab (1,461), or no treatment (474); a quintazide search returns nothing. That comparison cannot be made from this file.

## Data audit and cohort

The database holds all 10,500 samples and 52,500 counts, matching `cell-count.csv` by sample and cell type. All 3,500 subjects have one sample at each of visits 0, 7, and 14. Counts are positive, totals run 84,247 to 122,788, and percentages sum to 100% within floating point precision. The 1,422 blank-response samples belong to 474 healthy untreated subjects; every treated subject has a recorded response.

Of 885 melanoma subjects treated with miraclib, 229 contributed whole-blood samples from `prj2`. Restricting to PBMC leaves 656 subjects: 1,968 samples, 656 at baseline. `prj1` and `prj3` supplied only PBMC and `prj2` only whole blood, so project and sample type cannot be separated, and `prj2` is excluded from the main analysis. Recorded treatments were miraclib, phauximab, and none; no quintazide.

| Project | Baseline samples and subjects | Responders | Non-responders | Female | Male | Response rate (95% Wilson CI) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| prj1 | 384 | 195 | 189 | 182 | 202 | 50.8% (45.8% to 55.7%) |
| prj3 | 272 | 136 | 136 | 130 | 142 | 50.0% (44.1% to 55.9%) |
| **Total** | **656** | **331** | **325** | **312** | **344** | **50.5%** |

The groups are well matched: mean baseline age 64.5 versus 63.9, and 44.4% versus 50.8% female, which is adjusted for below.

## Total measured cell yield is the signal that holds

Baseline means were 101,780 measured cells in responders (median 100,689) and 98,130 in non-responders (median 97,796). The adjusted difference of 3,627 is about 3.7% of the non-responder mean. By project, the age- and sex-adjusted differences are +3,283 in `prj1` (95% CI +2,087 to +4,480) and +4,103 in `prj3` (95% CI +2,619 to +5,586).

| Comparison | Adjusted difference in measured cells | 95% CI | Holm p |
| --- | ---: | ---: | ---: |
| Baseline | +3,627 | +2,701 to +4,553 | 2.70 × 10⁻¹³ |
| Visit 7 | +3,224 | +2,311 to +4,138 | 3.67 × 10⁻¹¹ |
| Visit 14 | +3,247 | +2,329 to +4,165 | 3.67 × 10⁻¹¹ |
| Change from baseline to visit 7 | −402 | −1,703 to +898 | 1.000 |
| Change from baseline to visit 14 | −379 | −1,690 to +931 | 1.000 |

Higher counts appear at every visit, and both change-from-baseline intervals span zero.

All five cell-type counts have positive adjusted estimates, from +413 monocytes to +1,265 CD4 T cells. CD4 (Holm p = 0.015) and B cells (+642, Holm p = 0.045) clear the five-test absolute-count threshold. Absolute differences of this size are compatible with the small percentage differences because the denominator is larger in responders.

**Generalization.** Splitting 3,026 treated subjects with recorded responses into 12 project, condition, and treatment groups, all 12 adjusted baseline differences are positive, from +2,337 to +5,287 cells, and all survive correction (largest Holm p = 0.0027). The pattern holds under phauximab and miraclib, in carcinoma and melanoma, and in the whole-blood project.

**Data quality.** Repeat draws from the same subject barely track each other: pairwise Pearson r between visits runs 0.027 to 0.082, and after the arm mean at each visit is removed every intraclass correlation estimate is 0.000. For the measured total, the subject-level SD is estimated at 0 cells with a one-sided 95% upper bound of 882 cells, against 5,972 cells of spread between two draws from the same subject. The CSV has no specimen volume, acquisition target, handling, or batch fields, so biology, sample yield, and processing cannot be separated; the within-subject evidence argues against total count being a stable property of the participant.

## Baseline prediction with each project held out

Models train on baseline subjects from one PBMC project and score the other, then swap. Predictors are standardized on training data only; logistic fits use an L2 penalty of strength 1 with an unpenalized intercept; composition enters as four Helmert isometric log-ratio coordinates; the reference assigns the training project's prevalence.

| Baseline predictors | AUROC in prj1 | AUROC in prj3 | Pooled held-out AUROC (95% CI) | Pooled Brier score |
| --- | ---: | ---: | ---: | ---: |
| Training prevalence | 0.500 | 0.500 | 0.496 | 0.2500 |
| Age and sex | 0.548 | 0.528 | 0.529 (0.485 to 0.572) | 0.2495 |
| Relative composition | 0.506 | 0.509 | 0.510 (0.466 to 0.554) | 0.2516 |
| Age, sex, and composition | 0.524 | 0.519 | 0.522 (0.479 to 0.568) | 0.2516 |
| **Total count** | **0.650** | **0.680** | **0.662 (0.620 to 0.702)** | **0.2297** |
| Age, sex, composition, and total count | 0.634 | 0.669 | 0.648 (0.607 to 0.689) | 0.2327 |
| CD4 share | 0.492 | 0.472 | 0.485 (0.443 to 0.528) | 0.2503 |

Total count beats age and sex by +0.133 pooled AUROC (paired 95% CI +0.076 to +0.192). Adding demographics and composition to total count changes AUROC by −0.014 (95% CI −0.031 to +0.003). The prevalence reference produces slightly different constant scores per project, hence a pooled 0.496 against 0.500 within each. Composition adds nothing beyond the total: 0.510 held out, against a reference of 0.496. Intervals use 4,000 paired bootstrap draws stratified by held-out project and response, seed 24019, and cover uncertainty in the held-out subjects only. [Prediction results](outputs/baseline_prediction.csv) · [Paired contrasts](outputs/prediction_contrasts.csv)

## Three draws from the same subject

Every subject in the response cohort has one sample at each of visits 0, 7, and 14, so the same people can be followed across the treatment period instead of only compared at entry.

**Averaging draws is the part that helps.** Holding projects out exactly as above, the same total-count predictor scores much better when it averages more draws of the same subject.

| Total-count predictor | Latest draw | Pooled held-out AUROC | 95% CI | Gain over visit 0 |
| --- | ---: | ---: | ---: | ---: |
| Total count at visit 0 | 0 | 0.662 | 0.620 to 0.702 | reference |
| Total count at visit 14 | 14 | 0.647 | 0.606 to 0.686 | −0.016 (−0.073 to +0.045) |
| Mean of visits 0 and 7 | 7 | 0.712 | 0.671 to 0.750 | **+0.050 (+0.019 to +0.083)** |
| Mean of visits 0, 7, and 14 | 14 | **0.759** | 0.723 to 0.794 | **+0.096 (+0.061 to +0.135)** |
| Change from visit 0 to 14 | 14 | 0.482 | 0.438 to 0.525 | −0.180 (−0.230 to −0.130) |

A logistic model fitted on the two raw draws scores 0.713 against 0.712 for their plain average, so the improvement comes from averaging out measurement spread rather than from information that accumulates over time. Because visits 7 and 14 fall during treatment, a predictor that uses them is a monitoring tool, not an enrollment screen. The gain also comes from the same two projects that chose this predictor set, so it still needs a fresh cohort. [Replicate prediction](outputs/replicate_prediction.csv)

**Nothing moves over the treatment period.** Slopes across visits 0 to 14 adjust for project, age, and sex and use standard errors clustered by subject, with Holm correction over the five populations and the measured total in each family. None of the twelve tests clears the adjusted threshold. The closest are a CD4 T-cell rise of +0.63 percentage points per 14 days across both arms (95% CI +0.08 to +1.17, raw p = 0.024, adjusted p = 0.143) and a B-cell fall of 0.86 points per 14 days specific to responders (95% CI −1.56 to −0.15, raw p = 0.017, adjusted p = 0.101). Follow-up draws were taken after dosing, so a slope mixes the treatment period with the baseline difference. [Visit trends](outputs/visit_trends.csv)

## Relative frequencies: nothing at baseline, CD4 across visits stays exploratory

**Rank test.** The pipeline compares one mean percentage per subject across visits (two-sided Mann-Whitney U, Holm across the five cell types). No cell type clears the adjusted 0.05 threshold. CD4 T cells come closest: medians of 30.21% in responders and 29.82% in non-responders (raw p = 0.0124, adjusted p = 0.0621).

**Joint composition.** The four-degree-of-freedom Wald test on isometric log-ratio coordinates gave raw p of 0.631 at baseline, 0.0616 at visit 7, 0.0406 at visit 14, 0.217 and 0.0977 for the two changes from baseline, and 0.0128 for the three-visit mean. None survives Holm correction; the smallest adjusted p was 0.0769.

**Adjusted differences.** Exploratory regressions estimate responder minus non-responder differences in percentage points, one observation per subject, adjusted for project, age, and sex, with pointwise HC3 intervals and Holm correction over all ten comparisons.

| Population | Baseline mean, responders | Baseline mean, non-responders | Adjusted baseline difference (95% CI) | Adjusted three-visit mean difference (95% CI) | Three-visit Holm p |
| --- | ---: | ---: | ---: | ---: | ---: |
| B cell | 10.09% | 9.77% | +0.28 (−0.21 to +0.77) | −0.23 (−0.51 to +0.05) | 1.000 |
| CD8 T cell | 24.82% | 25.00% | −0.19 (−0.92 to +0.53) | −0.06 (−0.48 to +0.35) | 1.000 |
| CD4 T cell | 29.98% | 29.83% | +0.18 (−0.58 to +0.94) | **+0.65 (+0.22 to +1.09)** | **0.036** |
| NK cell | 15.22% | 15.17% | +0.06 (−0.54 to +0.67) | −0.22 (−0.55 to +0.11) | 1.000 |
| Monocyte | 19.90% | 20.22% | −0.32 (−0.99 to +0.34) | −0.14 (−0.52 to +0.23) | 1.000 |

**The CD4 across-visit result, stress-tested.** The estimate was +0.60 points in `prj1` and +0.73 in `prj3`. Welch's test of the same subject averages gave raw p = 0.0045; the covariate-adjusted comparison gave raw p = 0.0036. In 50,000 residual permutations blocked by project and sex, the across-visit difference had Holm-adjusted p = 0.040 across ten percentage comparisons. Visit by visit, CD4 is largest at visit 7 (+1.04 points, 95% CI +0.25 to +1.83, Holm p = 0.150 across 15 population-by-visit tests) and +0.75 points at visit 14 (95% CI −0.03 to +1.52). Subtracting each participant's own baseline from their own follow-up, no change differs between the groups across ten tests; the smallest adjusted p was 0.206, for B cells at visit 14 (−0.84 points, 95% CI −1.55 to −0.13, pointwise). The estimate includes follow-up measurements and survives some corrections but not others, so it stays exploratory. [Frequency sensitivity](outputs/frequency_sensitivity.csv) · [Permutation checks](outputs/permutation_checks.csv)

## Baseline relationships among cell populations

One baseline count profile per subject; all 656 contribute to the ten pairs. The export gives Spearman ρ and the σ of each log count ratio; the log ratio cancels any common multiplier within a sample, so a smaller σ means a steadier ratio. [Lovell et al., *PLOS Computational Biology*](https://doi.org/10.1371/journal.pcbi.1004075)

- CD4 and CD8 T cells hold the most stable ratio (log-ratio σ 0.307 against a range of 0.307 to 0.455 across the ten pairs). Spearman ρ is −0.238 for counts and −0.397 for percentages; the shared percentage denominator amplifies the inverse pattern, and a correlation is not evidence that one population suppresses the other.
- All ten log ratios are more variable in responders. For CD4/CD8, σ is 0.326 versus 0.286. These summaries pool the projects and describe cross-subject variation only.

The three ratios below compare the CD4 and CD8 compartments, NK cells against CD8 T cells, and monocytes against the four measured lymphocyte populations combined. Two-sided Mann-Whitney U tests, Holm across the three ratios; positive rank-biserial effects mean higher ratios in responders; unadjusted for project, age, and sex.

| Baseline ratio | Responder median | Non-responder median | Rank-biserial effect | Holm p |
| --- | ---: | ---: | ---: | ---: |
| CD4 / CD8 T cells | 1.228 | 1.199 | +0.024 | 1.000 |
| NK / CD8 T cells | 0.605 | 0.613 | +0.005 | 1.000 |
| Monocytes / measured lymphocytes | 0.244 | 0.254 | −0.056 | 0.634 |

## Limitations

- The panel measures relative abundance of five populations. There are no markers for activation, exhaustion, or antigen specificity, and no tumor tissue or tumor burden measurements. A pembrolizumab melanoma study tied response to a specific activated CD8 T-cell phenotype measured against tumor burden; that is the resolution a mechanism would need. [Huang et al., *Nature*](https://doi.org/10.1038/nature22079)
- Every reported effect is an association with recorded response. The file gives no response definitions, timing, or comparative design, so no effect here should be read as causal.
- Project and sample type cannot be separated in the PBMC analysis, and the prediction intervals cover the held-out subjects only; performance in an unseen project is unknown. Total count additionally cannot be separated from sample yield or processing.

## What would settle it

- Re-measure total count in a fresh miraclib cohort with the response defined before measurement, and take two or three baseline draws per participant so the averaging gain can be tested before treatment rather than during it.
- Add specimen volume, acquisition cell target, handling, and batch fields so total count can be normalized and separated from yield.
- Profile activation and exhaustion markers alongside tumor burden if the goal is mechanism rather than a triage signal.
- Pre-register the across-visit CD4 comparison before collecting new data; it currently survives Holm correction at p = 0.036 in one analysis and fails related ones.

## Methods and reproduction

Source: the repository's `cell-count.csv`, SHA-256 `011373475d37417d4131d4a06efeb58df89c4adc76451a5efa48a535ed293c82`. Run `make setup` then `make pipeline` to regenerate the database, report, tables, and boxplots. Adjusted differences are the `response = yes` coefficient in a model with an intercept, response, centered age, sex, and project indicators; within-project fits drop the project term, and univariate adjusted comparisons use HC3 standard errors with Student's t inference. Visit slopes use the same covariates with standard errors clustered by subject; consistency estimates subtract the arm mean at each visit, and the upper bound on subject-level SD is one-sided at 95% from the F distribution. Each CSV names its test family; seeds are fixed. [Generated report](outputs/report.md)

| Artifact | Link |
| --- | --- |
| Response comparison | [outputs/response_comparison.csv](outputs/response_comparison.csv) |
| Adjusted percentage comparisons | [outputs/adjusted_frequency_comparison.csv](outputs/adjusted_frequency_comparison.csv) |
| Boxplots | [outputs/response_boxplots.html](outputs/response_boxplots.html) |
| Baseline associations | [outputs/baseline_population_associations.csv](outputs/baseline_population_associations.csv) |
| Baseline ratios | [outputs/baseline_response_ratios.csv](outputs/baseline_response_ratios.csv) |
| Total-count comparisons | [outputs/total_count_comparison.csv](outputs/total_count_comparison.csv) |
| Visit trends | [outputs/visit_trends.csv](outputs/visit_trends.csv) |
| Visit consistency | [outputs/visit_consistency.csv](outputs/visit_consistency.csv) |
| Repeated-draw prediction | [outputs/replicate_prediction.csv](outputs/replicate_prediction.csv) |
