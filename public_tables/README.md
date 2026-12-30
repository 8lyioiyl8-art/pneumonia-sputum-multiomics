# Checking the twelve worksheets

Use Python 3.11 or above and openpyxl. In the code root, run the following against the workbooks listed in release.tsv without resaving them.

    python -B public_tables/verify_tables.py PATH_TO_RELEASED_WORKBOOKS

The verifier checks the four file digests, worksheet columns, row counts and selected numerical invariants. The release.tsv dictionary identifies the inputs and the meaning of each worksheet. The other source indexes describe the production analyses and artwork. Figure 4c retains the approved cases and displayed precision. Figure S6a is restricted to species estimates. Use the original workbook files that match the SHA-256 digests in release.tsv.

## Matching the workbooks

The directory passed to the command must contain these original public files directly.

- S37_S42_Events_and_associations.xlsx
- S37_S42_Examples_and_estimates.xlsx
- V5_S35-S42.xlsx
- V6_Additional_results.xlsx

Check the files from the corresponding study supplement, without opening and saving them in a spreadsheet editor. Notes and formatting can change the digest of an entire workbook even if its data are identical. If a check fails, obtain matching originals and check the software version. Do not edit release.tsv. Running verify.py alone checks the code distribution only.

The command above checks the four workbooks and the twelve worksheets named in release.tsv. For the complete supplement, including the table index, use the command below with the original Tables directory and its Reported subdirectory.

    python -B public_tables/verify_tables.py --complete PATH_TO_TABLES

The complete check verifies the SHA-256 digests of nine workbooks and 32 TSV files listed in supplement.sha256, then runs the twelve worksheet checks. Neither command recomputes the S26 or S39c corrections or refits study models.

## With separate approval only

Inside the authorized environment, copy worksheet_inputs.tsv and summaries.py into an empty working directory containing the four **controlled** workbooks under the listed names. Never combine the public and controlled files in the same folder. Run the following there without Python optimization flags.

    python -B summaries.py

The script writes summaries2.json for review in that directory. The values arrays correspond to the release worksheets in order, including headers. The illustration uses the already displayed labels and precision. Verify every output against the corresponding approved workbook before any release. Never use the labels to join independent tables. No linkage key is provided.

S36a uses S36b. S38a uses the four within-admission models in S38b. S35_Sequences reads S35_Margin_rules and S40_Pairs reads S40_Retained_species. S37_Patient_counts uses the focal-pair eligibility summary and restricted observations. The other worksheets use the corresponding source records. These steps reproduce the release summaries from the approved results. Refitting the models requires the underlying measurements, linkage, masks and covariates. See RUNBOOK.md for the input classes and study environment. The data-access procedure and third-party rights remain separate from any software licence.
