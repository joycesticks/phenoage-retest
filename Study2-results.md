# Does a high PhenoAge score tend to fall?

**Study 2 · Patrick Joyce, ResearchHub · Analysis on 14 December 2026 UTC**

[Full report (PDF)](Study2-report.pdf) · [Aggregate results (JSON)](study2.json) · [Preregistration](https://www.researchhub.com/proposal/34060/does-a-high-phenoage-score-tend-to-fall) · [Disclosure](https://www.researchhub.com/proposal/34060/does-a-high-phenoage-score-tend-to-fall/updates#comment-90727) · [Verification](Study2-validation.txt)

Among the 181 adults whose first blood test put their PhenoAge at least five years above their actual age, the average score fell by **0.70 years** at the second test. When we started over with the 190 people whose second test met that rule, the earlier score was **2.00 years** lower on average.

Both estimates went in the predicted direction. The forward interval includes zero. The data are consistent with anything from a small average increase to a drop of about 1.6 years in the forward direction.

## Primary estimates

Each group includes everyone meeting the starting rule, even when their score rose. A positive number means a lower reading at the other visit. All intervals in this report are pointwise 95% intervals.

| Direction | Selection | People | Mean drop in score years | Interval |
| --- | --- | ---: | ---: | ---: |
| Forward | High at visit 1 | 181 | 0.70 | −0.24 to 1.58 |
| Reverse | High at visit 2 | 190 | 2.00 | 1.09 to 2.94 |
| Forward minus reverse | Paired contrast | 181 / 190 | −1.30 | −3.05 to 0.36 |

The reverse group was selected again from all 1,062 pairs. The groups share 136 people. The difference interval includes zero, so the direction of the difference is uncertain. This does not establish equivalence.

## How often did scores fall by at least five years?

**34 of the 42 people who scored at least five years lower on retest started high.** That was 34 of 181 (18.78%) in the high group and 8 of 881 (0.91%) among the other participants. This was a prespecified secondary analysis. The threshold for entering a group compares a score with actual age. The threshold for a drop compares two scores.

| Direction | Starting group | Median drop in years (95% interval) | Any drop (95% interval) | Drop ≥5 years (95% interval) |
| --- | --- | ---: | ---: | ---: |
| Forward | High | 0.83 (0.01 to 1.49) | 104/181 · 57.46% (50.17 to 64.43) | 34/181 · 18.78% (13.77 to 25.10) |
| Forward | Other | −0.32 (−0.54 to −0.19) | 382/881 · 43.36% (40.12 to 46.65) | 8/881 · 0.91% (0.46 to 1.78) |
| Reverse | High | 1.65 (0.94 to 2.15) | 131/190 · 68.95% (62.05 to 75.10) | 39/190 · 20.53% (15.39 to 26.83) |
| Reverse | Other | 0.08 (−0.11 to 0.25) | 445/872 · 51.03% (47.72 to 54.34) | 17/872 · 1.95% (1.22 to 3.10) |

| Difference in five-year drop rates | High minus other, percentage points | Paired bootstrap | Newcombe method 10 |
| --- | ---: | ---: | ---: |
| Forward | 17.88 | 12.35 to 23.81 | 12.78 to 24.21 |
| Reverse | 18.58 | 13.03 to 24.48 | 13.32 to 24.92 |

The high group had a higher five-year drop rate in both directions. The forward counts reconcile with the 42 drops reported in [Study 1](https://github.com/joycesticks/phenoage-retest/blob/06113f286804ac2cce65b4880940f2ad4a347778/Study1-results.md). The 39 and 17 reverse drops correspond to the 56 increases in the original visit order.

## How much of the initial gap persisted?

Mean PhenoAge minus chronological age, in years, retaining the original visit order.

| Selected group | Visit 1 (95% interval) | Visit 2 (95% interval) |
| --- | ---: | ---: |
| High at visit 1 | 11.46 (10.42 to 12.60) | 10.77 (9.43 to 12.24) |
| High at visit 2 | 10.01 (8.87 to 11.24) | 12.01 (10.81 to 13.30) |

Of those who started high at visit 1, 136 of 181 still met the cutoff at visit 2. A lower score can leave someone well above the threshold.

| High at | People | Mean visit 1 minus visit 2, years (95% interval) |
| --- | ---: | ---: |
| Both visits | 136 | −0.52 (−1.65 to 0.53) |
| Visit 1 only | 45 | 4.39 (3.63 to 5.18) |
| Visit 2 only | 54 | −5.72 (−7.22 to −4.42) |
| Neither visit | 827 | −0.19 (−0.35 to −0.04) |

For this table alone the sign always refers to visit 1 minus visit 2. For people high twice, the drops in opposite directions cancel when added together. The 99 people high once each contribute a positive drop in their selected direction. This means both primary averages cannot be negative. The sizes and uncertainty of the estimates matter more than seeing two positive signs.

## Prespecified sensitivity analyses

Each row changes the named rule and reselects both groups. Mean drops and differences are in years with 95% intervals. The main analysis holds age fixed and uses the age-plus-five cutoff.

| Analysis | All pairs | Selected forward / reverse | Forward | Reverse | Forward minus reverse |
| --- | ---: | ---: | ---: | ---: | ---: |
| Main | 1,062 | 181 / 190 | 0.70 (−0.24 to 1.58) | 2.00 (1.09 to 2.94) | −1.30 (−3.05 to 0.36) |
| 01a · Fasted ≥8 hours twice | 622 | 98 / 100 | 1.36 (0.64 to 2.11) | 1.25 (0.25 to 2.34) | 0.11 (−1.42 to 1.63) |
| 01b · 01a plus matching sessions | 622 | 98 / 100 | 1.36 (0.64 to 2.11) | 1.25 (0.25 to 2.34) | 0.11 (−1.42 to 1.63) |
| 02 · CRP ≤1 mg/dL twice | 919 | 129 / 133 | 0.30 (−0.81 to 1.28) | 2.32 (1.26 to 3.52) | −2.01 (−4.15 to −0.15) |
| 03a · All complete pairs, including unknown intervals | 1,809 | 312 / 320 | 1.12 (0.44 to 1.77) | 1.44 (0.74 to 2.12) | −0.32 (−1.58 to 0.97) |
| 03b · All known intervals (0–52 days) | 1,174 | 201 / 207 | 0.59 (−0.30 to 1.44) | 2.08 (1.19 to 3.00) | −1.49 (−3.16 to 0.12) |
| 03c · Only unknown intervals | 635 | 111 / 113 | 2.07 (1.07 to 3.13) | 0.26 (−0.88 to 1.33) | 1.81 (−0.13 to 3.89) |
| 04 · Advance age at visit 2 | 1,062 | 181 / 190 | 0.65 (−0.28 to 1.54) | 2.04 (1.13 to 2.98) | −1.39 (−3.14 to 0.28) |
| 05 · Recode CRP floor to 0.15 mg/dL | 1,062 | 170 / 184 | 0.65 (−0.34 to 1.59) | 2.09 (1.16 to 3.06) | −1.44 (−3.27 to 0.29) |
| 06a · 3 years above age | 1,062 | 267 / 298 | 0.20 (−0.52 to 0.88) | 1.53 (0.91 to 2.19) | −1.33 (−2.63 to −0.08) |
| 06b · 7 years above age | 1,062 | 122 / 126 | 0.99 (−0.23 to 2.11) | 3.20 (1.96 to 4.51) | −2.22 (−4.48 to −0.07) |

Both estimated drops were positive in every check. Their sizes varied. All 622 people who fasted at both visits also matched on session. Restricting to them cannot establish a fasting effect. In 03a, 1,174 pairs had known intervals and 635 had unknown intervals. In 04, chronological age advanced by the interval in days divided by 365.25. In 05, only values coded at 0.21 mg/dL were replaced. The difference intervals exclude zero in checks 02, 06a and 06b. We made no adjustment for multiple comparisons.

## Sample and interpretation

We reused the unweighted NHANES III sample in [Study 1](https://www.researchhub.com/proposal/34059/short-term-changes-in-blood-based-phenoage). Of 16,486 adults aged 20 to under 90, 2,153 had a linked repeat exam. Of these, 845 had an unknown interval, 54 were retested too soon and 70 too late. Of the 1,184 tested 7–30 days apart, 122 lacked at least one required marker, leaving 1,062 pairs. The median interval was 16 days. See [Study 1](Study1-results.md) for missingness and the selection comparison.

We combined the nine blood markers with age at visit 1 at both examinations. We used clinical PhenoAge and the difference from actual age. Selecting an unusually high result can make the next result look better through regression to the mean. Real short-term changes, lab variation or changes in testing conditions could also contribute. Reversing visits does not isolate any one cause. The groups overlap, and the same survey participants were used in both studies. These findings cannot measure a treatment effect, show that anyone reversed aging or give a population rate for current testing services.

## Where this fits

- [Liang and colleagues](https://doi.org/10.5281/zenodo.23911386) examined PhenoAge retest variability in NHANES and [retention in the highest fifth of age-adjusted scores](https://github.com/heise3/BIOAGE-REL-01/blob/main/core/code/b_analysis.R).
- [An earlier NHANES III analysis](https://github.com/baptiste040/NHANES-AGE_CLOCK/blob/844b4211f3afa36f463ce277c30c9239283d7439/reports/checkup_standard/suivi/Q2_REGRESSION_MOYENNE.md) found a 0.74-year average decline in the highest fifth of the starting age gap on a different blood-based clock.
- [Tang and colleagues](https://academic.oup.com/biomedgerontology/article/81/11/glag221/8785077) studied age-adjusted PhenoAge acceleration over five years and found convergence consistent with regression to the mean.
- [Preston and colleagues](https://doi.org/10.1038/s41433-022-02349-z) selected extreme groups in both time directions in vision research. [Goldenholz and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC5722663/) reapplied eligibility criteria to reversed seizure diaries.

This study adds estimates for a fixed five-year gap, a short retest interval and selection in both directions. Earlier work was identified after registration and before these estimates were calculated.

## Methods and disclosures

- The [filed protocol](Study2-protocol.pdf) and [frozen code](https://github.com/joycesticks/phenoage-retest/tree/f4409117b80456e8c3f5b461b9b6ffd011b1e7e3) specify the score, missing-value rules and calculations. The [runbook](RUNBOOK.md) describes execution. The [input manifest](study1-inputs.json) is shared with Study 1.
- We sorted by integer participant ID. Each analysis used 10,000 paired resamples, a fresh NumPy PCG64 generator seeded with 20261213 and linear percentile endpoints. Each draw used the same sampled people in both directions. All 47 bootstrap intervals used all 10,000 valid draws. No interval met the small-group warning or omission rule. Rates use Wilson intervals. Rate differences also use Newcombe method 10 for disjoint groups within each direction. Neither score method uses continuity correction. Intervals assume independent participants and do not correct for selection or household clustering.
- The [Study 1 publication commit](https://github.com/joycesticks/phenoage-retest/blob/06113f286804ac2cce65b4880940f2ad4a347778/Study1-results.md) was timestamped 2026-12-14T04:27:55Z. The [Study 2 disclosure](https://www.researchhub.com/proposal/34060/does-a-high-phenoage-score-tend-to-fall/updates#comment-90727) was posted at 2026-12-14T06:09:06.516638Z. Analysis ran from 2026-12-14T06:09:40Z to 2026-12-14T06:09:42Z. It used the original tagged code without deviations. A second implementation checked the results and a repeat run reproduced all estimates. See [verification](Study2-validation.txt) and [checksums](Study2-SHA256SUMS.txt).
- Patrick Joyce is the sole author and a co-founder and executive of ResearchHub, the registration platform. The study was self-funded, with no new direct costs. ChatGPT assisted with design, programming, analysis, verification, literature review and writing. This is an author report of a preregistered secondary analysis of public, de-identified data. All reported data are aggregate.
