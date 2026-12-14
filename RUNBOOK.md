# Reproducing the paired PhenoAge analyses

[Study 1 · Short-term changes in blood-based PhenoAge](https://www.researchhub.com/proposal/34059/short-term-changes-in-blood-based-phenoage)  
[Study 2 · Does a high PhenoAge score tend to fall?](https://www.researchhub.com/proposal/34060/does-a-high-phenoage-score-tend-to-fall)  
[Filed Study 2 protocol](Study2-protocol.pdf) · [Checksums](SHA256SUMS.txt) · [Synthetic checks](TESTS.txt)

ResearchHub displayed December 13, 2026 for both proposals in the America/Chicago session. Study 2 submission and confirmation were observed between 2026-12-14T03:43:09.738Z and 2026-12-14T03:43:14.721Z. This window records browser observations. The displayed dates give no precise server posting time.

## Before data access

Use CPython 3.12.16 and NumPy 2.3.5. The full reference environment is pinned in requirements.txt. The recorded test installation also contained pandas 2.2.3 and lacked SciPy. Neither is used. The script uses a fixed normal quantile for Wilson intervals. See TESTS.txt for the exact execution environment.

Run from the tagged source directory with assertions enabled.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 reference_checks.py
python3 test_pipeline.py
~~~

The first script independently checks the example calculations. The second uses the same parser, estimators and reporting rules as the analyses. Both use invented data. The cohort module reads the fixed-width public files. The estimates module implements uncorrected Wilson, Newcombe method 10 and paired percentile intervals. Group membership in a bootstrap row uses the fixed observed criteria for each sampled occurrence, including repetitions. Each cohort restarts the generator. A missing estimate or omitted interval is encoded as null.

Preserve the signed-off protocol, both registration records, the public tag and commit ID, the checksums and the log in the GitHub release and the Study 2 update before downloading records. Use the [NCHS public releases](https://wwwn.cdc.gov/nchs/nhanes/nhanes3/datafiles.aspx) for statistical purposes only under the [data use agreement](https://www.cdc.gov/nchs/policy/data-user-agreement.html). Never identify anyone or put participant files in the repository.

## Private execution

In a sibling folder named private, keep lab.sas and labse.sas in layouts/ and lab.dat and labse.dat in records/. Use the unmodified files from NCHS releases 1A and 3A. Record the UTC retrieval time of each file in private/times.json as a JSON object keyed by the four lowercase filenames. Use YYYY-MM-DDTHH:MM:SSZ. Retain those files locally. The manifest command records URLs, sizes and SHA-256 digests without parsing records.

~~~sh
python3 run.py manifest ../private --times ../private/times.json
python3 run.py study1 ../private
~~~

The runner checks the frozen files and synthetic tests, rechecks the input hashes, validates the SAS offsets and aggregate interval frequencies, and stops on unexpected values. An existing output is protected against overwriting. Keep inputs.json with the original files. Inspect run/study1.json and run/study1.svg privately. The JSON includes exclusions, distributions, sensitivity estimates and marker contributions. Direction is visit 2 minus visit 1. Bootstrap denominators are given as lists to accommodate contrasts. Category percentages use available observations. Overall declines include exactly five years. Plot bins are left-inclusive and the exact cutoffs use unrounded scores.

## After public release of Study 1

Record its URL and release time. Publish the Study 2 access disclosure described on page 5 of the filed protocol, including any exposure to change by starting score, decisions and deviations. Only then run the following command with both real public URLs set.

~~~sh
python3 run.py study2 ../private --report "$STUDY1_REPORT_URL" --disclosure "$DISCLOSURE_URL"
~~~

This command requires the first aggregate report and reconciles its cohort flow, denominator and event count. Its URL arguments document the release and disclosure. The investigator must verify their contents. The second study defines positive values as drops in the selected direction. Four-cell means always use visit 1 minus visit 2. The sensitivity outputs are keyed by the codes in the protocol.

For validation failures, stop and document the issue and what was known. Preserve earlier outputs and date versioned corrections. Identify any post-access analytic changes as exploratory. Publish aggregate results separately, regardless of direction. Keep participant data private.

ChatGPT assisted with protocol preparation, code, tests and documentation. Patrick Joyce is the study lead and a co-founder and executive of ResearchHub. The full disclosures appear in the protocol.
