# Analysis and visualization code for longitudinal sputum multi-omics in pneumonia

**Version 1.0.2.** This release matches the public workbooks with revised notes for Tables S26, S39c and S35. The revised files are V3, V5, V6 and Table_index.xlsx. No analysis code, plotting code or reported values changed. Use the workbook files as supplied with the study. The software archive contains no workbook or participant data.

**Version 1.0.1.** This version corrected how pathway coverage is calculated for paired specimens. At each visit, the proportion assigned to species uses the total abundance of that pathway at the same visit. The analysis then takes the smaller of the two proportions. Figure S6a displays species estimates only, retaining the original multiple-testing correction across the full set of tests. The v1.0.1 archive retains its original workbook manifest. For the updated supplementary files, use the manifest supplied with v1.0.2.

**Software author**  LIU Yang

This repository contains selected analysis, visualization and verification scripts for the study *Changes in the deep-cough sputum microbiota during pneumonia accompany a redistribution of species contributions to metabolic pathways and dynamic changes in the metabolome*.

The study paired metagenomic sequencing with untargeted metabolomics on 340 deep-cough sputum specimens from 110 patients with pneumonia across 121 admissions. Sampling was scheduled at three time points per admission (R1, R2 and R3). The number of eligible patients, admissions and specimens depends on the comparison. Throat swabs, clinical records and admission-day plasma proteomics provide additional context.

## Start without study data

Use Python 3.11 or later. From the directory containing `verify.py`, run the following commands. They use only the Python standard library.

```sh
python -B verify.py
python -B verify.py --figure G04 --table S37
python -B verify.py --figure G05 --table S38
python -B verify.py --figure G31 --table S42
```

The first command checks the [file digests](SHA256SUMS), validates source paths in the indexes and compiles Python files in memory. The other commands also print the selected figure and table records. The last line of a successful check starts with `OK` and reports file and index counts. The verifier does not run the research scripts, test the R or shell runtimes, refit models or render artwork.

An optional [example](examples/distance.py) uses two artificial distributions of species contributions. Run `python -B examples/distance.py` with assertions enabled. Switching from (0.75, 0.25) to (0.25, 0.75) gives a total variation distance of 0.5. The same calculation appears in the [matched comparisons](src/P23_S8_20261223_R1/P23_S8_matched_R1.py). This distance describes how contributions are distributed across species.

## Follow the evidence

| Question | Where to start | What to check |
| --- | --- | --- |
| How does the dominant species change during an admission? | Figure 1 (`G01`), Tables S35–S36, [visit comparisons](src/P23_S8_20261223_R1/P23_S8_checks_R1.py) | All three visits are needed to identify a transient replacement followed by a return to dominance. Count admissions separately from patients. |
| How do species contribute to a pathway as the community changes? | Figures 3–4 (`G03`, `G04`), Tables S24, S36–S37 and S40, [events](src/P23_SV_20261225_R1/events.py) and [directions of replacement](src/P23_SV_20261225_R1/bridge.py) | Distinguish the dominant species in the community from the leading contributor to a pathway. A change in rank and a redistribution across all contributors measure different aspects of the same comparison. |
| How do microbial changes relate to the measured sputum metabolome? | Figures 2 and 5 (`G02`, `G05`), Tables S14–S17, S26–S27 and S38–S39, [profile distances](src/P23_S8_20261223_R1/P23_S8_overall_R1.py) and [feature associations](src/P23_S7_20261223_R1/assoc.py) | For each admission, the paired analysis compares the R2–R3 distance with the R1–R2 distance. An association between these contrasts concerns the magnitude of change. For individual features, the [test summaries](src/P23_SV_20261225_R1/last.py) distinguish admission means from deviations within an admission. |
| How were clinical and host measurements related to these profiles? | Figure 6 (`G06`), Figure S20 continued (`G31`) and Table S42, [shared observations](src/P23_SV_20261225_R1/ending.py) | The reference to Figure 6f in earlier code corresponds to Figure S20 continued. Several combinations can share a molecular association or the same patients. |

### Worked example · Figure 4 and Table S37

1. Look up `G04` for the [Figure 4 plotting program](src/P23_R27_20261226_R1/Fig4.py) and its other source files. The [figure index](index/figures.tsv) lists the related tables. Later artwork preparation, translation and proofing are in [src/art](src/art/).
2. Look up `S37` for the [admission-level comparisons](src/P23_S8_20261223_R1/P23_S8_audit_R1.py), `events.py` and `bridge.py`. For adjacent samples, the study defined similar total relative pathway abundance by a ratio of 0.80–1.25. `A03_cross` compares changes in the leading contributor with changes in the full distribution. `A05_summary` applies different eligibility rules.
3. In `bridge.py`, `A12_direction` counts pathways with changes in both directions and identifies those supported by different patients. `A10_roundtrip` checks returns within the same admission for the focal species pair. Table S36 compares intervals with and without a change in the dominant species in the same patient. That comparison uses pathways evaluable in both intervals without the 0.80–1.25 restriction.

These analyses describe genetic potential. They do not measure metabolic flux or establish functional compensation.

## Check the accompanying worksheets

Run the commands from the unzipped code directory. Install openpyxl in your Python environment if needed. No other project files or internal manifests are required. The software self-check and the workbook check are separate. The latter stops before reading worksheet data if any required file is missing or has a different digest. Never edit the manifest to force a match.

To check the complete public supplement, retain the original Tables directory and its Reported subdirectory. Run this command from the software root with Python 3.11 or later and openpyxl.

```sh
python -B public_tables/verify_tables.py --complete "/path/to/Tables"
```

This checks 41 original files against public_tables/supplement.sha256 and runs the 12 worksheet checks below. SHA-256 verifies file identity only. Do not resave the workbooks or replace the manifests.

Readers with the four matching supplementary workbooks and `openpyxl` can check 12 worksheets independently of the individual records. Place the original, unmodified reader copies in one directory. Replace the path below with that directory.

```sh
python -B public_tables/verify_tables.py "/path/to/workbooks"
```

[release.tsv](public_tables/release.tsv) lists the exact workbook names, SHA-256 values, fields and row counts. The verifier checks these and selected reported values, including the three anonymized examples in S37j at the precision shown in Figure 4c. Resaving a workbook can change its digest. Keep the controlled workbooks separate, as the two sets use the same filenames. The [worksheet guide](public_tables/README.md) describes the separate procedure for authorized users.

## Navigate the source archive

| Index | Coverage |
| --- | --- |
| [figures.tsv](index/figures.tsv) | 38 assets including the graphical abstract, Figures 1–6, Figures S1–S25 and six continuations. |
| [tables.tsv](index/tables.tsv) | Table 1 (lookup key `1`) and Tables S1–S42. A table can draw on several scripts and annotations. |
| [methods.tsv](index/methods.tsv) | Four method references with source line numbers. |
| [sources.tsv](index/sources.tsv) | 266 source paths, with adaptations, file sizes and checksums. Some paths share identical code. |
| [trace.tsv](index/trace.tsv) | 82 historical entries. The evidence ranges from a job reference to a recorded exit status. |

## Reproducing the analyses with approved inputs

Start with the [runbook](RUNBOOK.md). The source tree preserves separate server jobs and historical variants. Follow each stage's input requirements and scheduler checks. Running every script in filename order will mix different versions.

- **Inputs.** Reanalysis starts from frozen quantitative matrices, sample mappings, eligibility masks and covariates. Figure production also needs approved extracts, label maps and graphics resources. The vendor's original preprocessing and model training are outside this archive.
- **Environment.** The archived analysis environment used Python 3.11.5 and R 4.1.3. [Core requirements](requirements-core.txt) record the NumPy, pandas and SciPy versions for one analysis environment. [Additional packages](requirements-extras.txt) are an unpinned inventory. Consult the runbook for R dependencies, fonts and stage-specific settings.
- **Provenance.** Some copies use path and batch aliases, obtain private rules or case labels from the environment, or have normalized line endings. The checksums refer to the distributed files. The adapted tree has not been rerun end to end. [Independent checks](src/recheck/) document separate verification work on the frozen inputs.

## Data access, license and citation

The accompanying workbooks, clinical records, full coded observations, linkage keys, assay matrices and third-party resources are excluded from this software archive. Access to individual-level records requires approval under the study's ethics and data-use conditions. The identity linkage key is withheld. Consult the study's data availability statement for access arrangements.

The original software in this repository is available under the [MIT License](LICENSE.md). Copyright (c) 2026 LIU Yang. Data, manuscript text, figure images, fonts and third-party materials retain their own terms.

See [CITATION.cff](CITATION.cff) for software citation metadata. For work based on an unreleased revision, include the commit identifier. Cite the software version used for the analysis and cite the study separately when referring to its findings.
