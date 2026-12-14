# Short-term changes in blood-based PhenoAge

**Study 1 results · Patrick Joyce, ResearchHub · 14 December 2026 UTC**

[Full report (PDF)](Study1-report.pdf) · [Aggregate estimates (JSON)](study1.json) · [Preregistration](https://www.researchhub.com/proposal/34059/short-term-changes-in-blood-based-phenoage) · [Frozen code](https://github.com/joycesticks/phenoage-retest/releases/tag/v1.0.0-predata)

**42 of 1,062 adults (3.95%, 95% CI 2.94–5.30%) scored at least five years lower on their second blood test.** Another 56 (5.27%, 95% CI 4.08–6.79%) scored at least five years higher. The tests were 7–30 days apart, with a median of 16 days.

Among the 622 adults who fasted at least eight hours before both tests, 24 had a decline of at least five years (3.86%, 95% CI 2.61–5.68%). This group is part of the overall sample. The similar rates cannot establish whether fasting affects the score.

## How to read the change

Clinical PhenoAge combines age with nine blood test results. We held chronological age at the first visit constant in both calculations. A negative change means a lower score at visit 2. The five-year cutoff was prespecified for ease of interpretation and has no assumed clinical significance.

The median change was +0.25 years. The middle 95% of observed changes extended from −6.20 to +7.71 years. Changes of this size over a few weeks do not establish that a person aged or rejuvenated by the corresponding number of years. The study did not evaluate a treatment.

![Histogram of changes in score years across 1,062 paired exams. The distribution is concentrated around zero with changes in both directions.](study1.svg)

Each threshold uses all 1,062 adults. The counts include values exactly at the cutoff. The rows overlap. Proportions below include two-sided 95% Wilson intervals.

| Change of at least | Lower on retest | Higher on retest |
| --- | ---: | ---: |
| 1 year | 319/1,062 (30.04%, 27.36 to 32.86%) | 391/1,062 (36.82%, 33.97 to 39.76%) |
| 3 years | 125/1,062 (11.77%, 9.97 to 13.85%) | 151/1,062 (14.22%, 12.25 to 16.45%) |
| 5 years | 42/1,062 (3.95%, 2.94 to 5.30%) | 56/1,062 (5.27%, 4.08 to 6.79%) |
| 10 years | 7/1,062 (0.66%, 0.32 to 1.35%) | 14/1,062 (1.32%, 0.79 to 2.20%) |

An additional 444 adults had a decrease of less than five years. A total of 576 scores rose, and none were unchanged at full precision.

### Distribution of visit 2 minus visit 1

| Statistic | Years (95% bootstrap interval) |
| --- | ---: |
| Mean | 0.32 (0.10 to 0.55) |
| Sample SD | 3.69 (3.19 to 4.22) |
| Median | 0.25 (0.09 to 0.38) |
| 2.5th percentile | −6.20 (−6.81 to −5.27) |
| 97.5th percentile | 7.71 (6.32 to 9.10) |
| 95th percentile of absolute change | 6.80 (6.05 to 7.70) |

## Fasting, exam timing and other checks

Every eligible pair had matching exam-session codes. Fasting duration was missing for 23 adults and an additional 417 did not reach eight hours at both visits.

| Sample or scoring rule | Drops of at least five years |
| --- | ---: |
| Main analysis | 42/1,062 (3.95%, 2.94 to 5.30%) |
| Fasted ≥8 hours at both visits | 24/622 (3.86%, 2.61 to 5.68%) |
| Matching sessions | 42/1,062 (3.95%, 2.94 to 5.30%) |
| Fasted and matching sessions | 24/622 (3.86%, 2.61 to 5.68%) |
| CRP ≤1 mg/dL at both visits | 27/919 (2.94%, 2.03 to 4.24%) |
| All complete pairs, including unknown intervals | 83/1,809 (4.59%, 3.72 to 5.65%) |
| Unknown intervals only | 38/635 (5.98%, 4.39 to 8.11%) |
| Advance age by elapsed days / 365.25 | 42/1,062 (3.95%, 2.94 to 5.30%) |
| Replace only the CRP code 0.21 with 0.15 mg/dL | 43/1,062 (4.05%, 3.02 to 5.41%) |

The unknown-interval group is included in the all-intervals analysis. Each other check changes only the stated rule. Fasting time measures hours since consuming food or a drink other than water. Glucose contributions below are changes in score years.

| Hours at visit 1 → visit 2 | Five-year drops | Mean glucose contribution (95% CI) |
| --- | ---: | ---: |
| &lt;8 → &lt;8 | 12/280 (4.29%, 2.47 to 7.34%) | 0.32 (−0.10 to 0.80) |
| &lt;8 → ≥8 | 4/52 (7.69%, 3.03 to 18.17%) | −0.17 (−0.63 to 0.32) |
| ≥8 → &lt;8 | 1/85 (1.18%, 0.21 to 6.37%) | 0.53 (−0.08 to 1.32) |
| ≥8 → ≥8 | 24/622 (3.86%, 2.61 to 5.68%) | 0.10 (−0.03 to 0.23) |

## Contributions of the nine blood markers

For the 42 adults whose scores fell by at least five years, the mean change was −7.70 score years. Serum glucose made the largest mean signed contribution (−2.84 years), followed by red cell distribution width (−1.21 years). The formula lets us add up the marker contributions. It cannot tell us why the markers changed.

The table shows mean signed contributions in score years with 95% bootstrap intervals. The [report, page 3](Study1-report.pdf) also gives the mean absolute contributions. Signed means sum to the mean score change before rounding.

| Marker | All 1,062 adults | 42 adults with declines ≥5 years |
| --- | ---: | ---: |
| Albumin | 0.11 (0.06 to 0.17) | −0.39 (−0.71 to −0.09) |
| Creatinine | 0.04 (−0.02 to 0.10) | −0.50 (−0.87 to −0.13) |
| Serum glucose | 0.17 (0.02 to 0.33) | −2.84 (−4.44 to −1.60) |
| CRP | −0.02 (−0.05 to 0.02) | −0.51 (−0.84 to −0.23) |
| Lymphocytes | −0.02 (−0.07 to 0.02) | −0.98 (−1.33 to −0.63) |
| Mean cell volume | 0.02 (0.00 to 0.04) | −0.07 (−0.16 to 0.02) |
| Red cell distribution width | 0.05 (−0.03 to 0.14) | −1.21 (−1.90 to −0.57) |
| Alkaline phosphatase | 0.00 (−0.01 to 0.01) | −0.20 (−0.36 to −0.07) |
| White blood cells | −0.04 (−0.09 to 0.01) | −0.99 (−1.40 to −0.61) |

At both visits, 570 adults (53.67%) had C-reactive protein (CRP) coded as 0.21 mg/dL because the assay could not report concentrations below 0.30 mg/dL. Their recorded CRP contribution was zero. A more sensitive assay might reveal changes that either amplify or offset other marker contributions.

## Sample and limitations

The NHANES III laboratory files cover 1988–1994. Of 16,486 adults aged 20 to under 90 at their first exam, 2,153 had linked repeat exams. Of these, 845 had unknown intervals, 54 had intervals under seven days and 70 had intervals over 30 days. Of 1,184 within the window, 122 lacked at least one marker, leaving 1,062 complete pairs. [Page 4 of the report](Study1-report.pdf) documents missingness and compares included adults with the other age-eligible adults.

The retest group was nonrandom, and NHANES III contributed to PhenoAge development. The unweighted estimates describe this historical sample. They cannot establish rates for the US population or customers of current testing services. The data cannot separate temporary biological changes, measurement error and testing conditions.

## Reproducibility and disclosures

- The [tagged analysis](https://github.com/joycesticks/phenoage-retest/tree/f4409117b80456e8c3f5b461b9b6ffd011b1e7e3) passed the [synthetic tests](TESTS.txt) before participant access. The [dated addendum](https://www.researchhub.com/proposal/34060/does-a-high-phenoage-score-tend-to-fall/updates) records the freeze.
- The [execution guide](RUNBOOK.md) and [input manifest](study1-inputs.json) identify the code, original CDC sources, retrieval times and file hashes. The [results checksums](Study1-SHA256SUMS.txt) cover the report and the accompanying outputs. No individual records are included.
- The [aggregate output](study1.json) preserves unrounded estimates and valid draw counts. Bootstrap intervals used 10,000 paired resamples with linear quantiles. All intervals are pointwise and assume independent participants. They cannot correct for selection bias or household clustering.
- A [separate computation](study1-validation.txt) using the same records verified the main counts, sensitivity checks, thresholds, distribution statistics and marker means. Rerunning the frozen analysis reproduced the results. No analytic rule changed. The PDF records the data retrieval sequence and execution environment.
- The separate [Study 2 preregistration](https://www.researchhub.com/proposal/34060/does-a-high-phenoage-score-tend-to-fall) covers selection by starting score and reversal of visits. Neither comparison was performed on participant data for this report.
- Patrick Joyce is a co-founder and executive of ResearchHub, the registration platform. ChatGPT assisted with study design, programming, verification and reporting. This is an author report of a preregistered secondary analysis.
