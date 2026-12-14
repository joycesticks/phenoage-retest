# Short-term changes in clinical PhenoAge

How often does a blood-based PhenoAge score fall by at least five years when adults repeat the same tests 7–30 days later?

This repository accompanies two linked studies of paired NHANES III laboratory examinations. The primary outcome describes changes in a score. It cannot establish rejuvenation or the effect of a treatment.

## Study status

| Study | Question | Registration |
| --- | --- | --- |
| 1 · Retest benchmark | What fraction of all eligible adults have a second score at least five years lower? | [ResearchHub proposal 34059](https://www.researchhub.com/proposal/34059/short-term-changes-in-blood-based-phenoage) |
| 2 · Reversing the visits | When a score is at least five years above chronological age, how much lower or higher is the other score? The starting group is selected again after reversing visit order. | Pending |

The two studies use the same participants. Study 2 is a follow-up in the same sample. The protocol for each study governs its analysis.

## Order of work

1. Preserve both dated registrations, link them to one another, and pass the prespecified synthetic checks before downloading participant records.
2. Record the source URLs, retrieval dates and SHA-256 hashes of the raw files and layouts. Document software versions and all cohort exclusions.
3. Release the Study 1 code, synthetic tests and aggregate report. Record the report URL and publication date.
4. Disclose prior knowledge from Study 1 before starting the Study 2 comparisons. Release the second analysis separately.

## Data handling

The source is the [NCHS NHANES III archive](https://wwwn.cdc.gov/nchs/nhanes/nhanes3/datafiles.aspx), laboratory releases 1A (LAB) and 3A (LABSE). Follow the [NCHS data use agreement](https://www.cdc.gov/nchs/policy/data-user-agreement.html).

Keep source records, participant identifiers, linked rows and intermediate data outside the public repository. Review every file for individual-level information before committing. Public outputs will include code, synthetic examples, aggregate summaries and documentation of any deviations.

This initial repository contains project documentation and file exclusions. Analysis code and results are pending.
