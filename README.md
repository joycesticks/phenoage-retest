# Short-term changes in clinical PhenoAge

How often does a blood-based PhenoAge score fall by at least five years when adults repeat the same tests 7–30 days later?

**Study 1 results · 14 December 2026 UTC**  
Among 1,062 adults in NHANES III, 42 scored at least five years lower on retest (3.95%, 95% CI 2.94–5.30%) and 56 scored at least five years higher (5.27%). The median time between tests was 16 days.

[Read the results](Study1-results.md) · [Full report (PDF)](Study1-report.pdf) · [Aggregate results (JSON)](study1.json) · [Reproduction instructions](RUNBOOK.md)

**Study 2 results · Analysis on 14 December 2026 UTC**  
When the starting score was at least five years above actual age, the average drop was 0.70 years forward (95% interval −0.24 to 1.58) and 2.00 years backward (1.09 to 2.94) after selecting again. The forward estimate includes the possibility of no average drop. In the prespecified secondary comparison, 34 of 181 people with high first scores and 8 of 881 others scored at least five years lower on retest.

[Read Study 2](Study2-results.md) · [Full report (PDF)](Study2-report.pdf) · [Aggregate results (JSON)](study2.json) · [Verification](Study2-validation.txt)

This repository accompanies two linked studies of paired NHANES III laboratory examinations. The primary outcome describes changes in a score. It cannot establish rejuvenation or the effect of a treatment.

## Study status

| Study | Question | Registration | Status |
| --- | --- | --- | --- |
| 1 · Retest benchmark | What fraction of all eligible adults have a second score at least five years lower? | [ResearchHub proposal 34059](https://www.researchhub.com/proposal/34059/short-term-changes-in-blood-based-phenoage) | [Results published](Study1-results.md) |
| 2 · Reversing the visits | When a score is at least five years above chronological age, how much lower or higher is the other score? The starting group is selected again after reversing visit order. | [ResearchHub proposal 34060](https://www.researchhub.com/proposal/34060/does-a-high-phenoage-score-tend-to-fall) | [Results published](Study2-results.md) |

The two studies use the same participants. Study 2 is a follow-up in the same sample. The protocol for each study governs its analysis.

## Order of work

1. Preserve both dated registrations, link them to one another, and pass the prespecified synthetic checks before downloading participant records.
2. Record the source URLs, retrieval dates and SHA-256 hashes of the raw files and layouts. Document software versions and all cohort exclusions.
3. Release the Study 1 code, synthetic tests and aggregate report. Record the report URL and publication date.
4. Disclose prior knowledge from Study 1 before starting the Study 2 comparisons. Release the second analysis separately.

The [pre-data code release](https://github.com/joycesticks/phenoage-retest/releases/tag/v1.0.0-predata) preserves the tested analysis code and the filed Study 2 protocol. The [Study 1 input manifest](study1-inputs.json) records retrieval times and source file checksums.

## Data handling

The source is the [NCHS NHANES III archive](https://wwwn.cdc.gov/nchs/nhanes/nhanes3/datafiles.aspx), laboratory releases 1A (LAB) and 3A (LABSE). Follow the [NCHS data use agreement](https://www.cdc.gov/nchs/policy/data-user-agreement.html).

Keep source records, participant identifiers, linked rows and intermediate data outside the public repository. Review every file for individual-level information before committing. Public outputs include code, synthetic examples, aggregate summaries and documentation of any deviations.
