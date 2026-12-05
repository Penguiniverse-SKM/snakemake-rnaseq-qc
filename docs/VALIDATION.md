# Validation

This file records how the finished workflow was tested and what was observed.
Everything here was run on one machine: macOS 27.2, Apple Silicon (8 performance cores and 4 efficiency cores), 24 GB of memory, Snakemake 9.27.2, with the tool versions in `tool_versions.tsv`. Sections 1 to 5 were run on 2026-12-04, and sections 6 and 7 on 2026-12-05.

All job counts include the final target rule `all`. Times are wall-clock times of the whole `./smk` command.

## 1. Method

**Separate outputs.** The scenarios were run with an extra configuration file, `validation/config.validation.yaml`, which changes only the sample table, the output folder, the log folder and the name of the reference. Because the reference name differs, the HISAT2 index and all annotation files are built again from scratch. The main `results/` folder is not touched.

**Copies of the input.** The FASTQ files were copied to `validation/work/data/fastq/`. The scenario that changes a FASTQ file changes the copy.

**Prediction first.** For each scenario the number of jobs was predicted before running. The count planned by a dry run and the count actually completed were both recorded.

**File-level comparison.** Before and after each scenario, `validation/snapshot.py` recorded the SHA-256 and modification time of every output file. Each file is then classified as unchanged (same content and same time, so no job wrote it), rewritten (same content, newer time), changed, added or removed.

**Where the job counts come from.** One sample needs 9 jobs: FastQC twice, alignment, sort, index, featureCounts, two RSeQC jobs and RNA-SeQC. A change in any sample triggers 7 jobs that combine all samples: `count_matrix`, `rseqc_infer_experiment_summary`, `rnaseqc_notes`, `multiqc_custom_content`, `multiqc`, `multiqc_check` and `all`.

## 2. Scenarios V1 to V5

| # | Purpose | Condition | Expected jobs | Planned by dry run | Completed | Time |
|---|---|---|---|---|---|---|
| V1 | The whole workflow runs | Empty output folder, 6 samples, 4 cores | 67 | 67 | 67 | 16.9 s |
| V2 | Nothing is re-run needlessly | Straight after V1, no change | 0 | 0 | 0 | 0.5 s |
| V3 | Scope of adding a sample | Seventh sample added to the sample table | 16 | 16 | 16 | 5.7 s |
| V4 | Scope of an input change | FASTQ pair of one sample replaced | 16 | 16 | 16 | 5.4 s |
| V5 | Scope of a settings change | `-B` added to featureCounts (7 samples) | 11 | 11 | 11 | 3.0 s |

No result differed from the expectation.

**V1.** The count matrix (124 genes by 6 samples) was byte-identical to the one from the main run. So were the per-sample featureCounts tables, the RNA-SeQC metrics, both kinds of RSeQC output, the collapsed GTF and the BED12 file. None of the 28 checks of the MultiQC report failed.

**V2.** All 240 files were unchanged in content and in modification time.

**V3.** The added sample was SRR6357073 (GSM2879621, Rap1-AID without induction, replicate 1) from the same study. The files of the six existing samples (29 each, 174 in total) and the 15 reference files were unchanged in content and time. The 29 files of the new sample were added. The count matrix went from 6 to 7 columns, and the 744 cells of the existing columns were identical. The measured strandedness of the new sample was `reverse` (0.831).

**V4.** The FASTQ pair of WT_REP1 was replaced by its first 40,000 read pairs. Only WT_REP1 was re-run (9 jobs). The files of the other six samples and the reference files were unchanged. FastQC and HISAT2 both reported 40,000 for the replaced sample. In the count matrix only the WT_REP1 column changed (total 40,071 to 32,022, in 75 genes). Snakemake gave the reason `Updated input files`.

**V5.** The jobs were featureCounts for all 7 samples, `count_matrix`, `multiqc`, `multiqc_check` and `all`. The BAM and index files (14), FastQC files (42), RSeQC files (42) and RNA-SeQC files (56) were unchanged. Snakemake gave the reason `Params have changed`.

Being re-run and producing a different value are separate things. featureCounts was re-run for every sample, but only 385 of the 868 cells changed. No cell increased. Each sample's total fell by 4,338 to 4,960. The fragments that were no longer counted were those with only one mapped read, which `-B` excludes.

The added sample is used only to test the workflow. It is not used for any comparison between conditions.

## 3. Scenario V6: number of cores

Each run started from an empty output folder and an empty reference folder and executed all 67 jobs for 6 samples. Only `--cores` changed. Each setting was run twice.

| Cores | Run 1 | Run 2 | Mean | Speedup over 1 core | Parallel efficiency |
|---|---|---|---|---|---|
| 1 | 47.8 s | 48.2 s | 48.0 s | 1.00 | 100% |
| 2 | 29.9 s | 29.4 s | 29.6 s | 1.62 | 81% |
| 4 | 17.0 s | 16.7 s | 16.9 s | 2.85 | 71% |
| 8 | 10.0 s | 10.0 s | 10.0 s | 4.80 | 60% |

- In all 8 runs the 67 jobs completed and the count matrix was byte-identical to the main result.
- Each job is configured for 2 threads. With `--cores 1`, Snakemake lowers this to 1.
- The dataset is very small. Jobs are short, and starting the programs (Java, Python, Rosetta 2) takes a large share of the time. These numbers do not predict run time or parallel efficiency on real data.

## 4. Effect on the original data

- The 188 files of the main project (input data, reference files, configuration and all of `results/`) had the same SHA-256 before and after the validation.
- The 14 original test data files still matched the manifest.
- After the validation, the main workflow still reported `Nothing to be done`.

## 5. Checks made during development

| Check | Result |
|---|---|
| featureCounts once on all six BAM files, compared with per-sample runs merged by the workflow | All 744 cells identical. The summary categories were also identical for every sample. Repeated in section 7, where the comparison is saved as a table |
| Strandedness measured by RSeQC | `reverse` in all six samples (0.836 to 0.890). Unchanged with or without the HISAT2 strand option |
| RNA-SeQC mapping quality threshold | With the default 255, the high quality rate was 0. With 60 it was 0.875 to 0.888 |
| RNA-SeQC defaults | The documented defaults (`--offset 150`, `--gene-length 600`) differ from the values used when the options are omitted (0 and 200). Found by passing the options one at a time and confirmed in the source code |
| GTF to BED12 | All 124 transcripts agree with the GTF. The 114 coding regions start with ATG and end with a stop codon |
| Collapsed GTF | The regions removed were predicted beforehand (2 regions, 4 genes, 612 bases) and matched the result. All 124 genes agree with an independent recalculation |
| MultiQC without network access | The report was generated with network access blocked, with the same result |
| Stale files | A file left in a results folder but not listed as an input did not enter the MultiQC report |
| Environment update | Installing MultiQC into `.venv-qc` left 23 earlier output files byte-identical |
| Unit tests | 42 tests pass |

## 6. Installation from an empty folder (2026-12-05)

**Purpose.** To check that the README is sufficient: that a copy of this repository, with nothing installed in it, reaches the same result by following the README only.

**Method.** The repository files were copied to a new folder. The code blocks of the README were extracted from the file by a script and executed unchanged, in order, in a shell with a minimal `PATH` (`/usr/bin:/bin:/usr/sbin:/sbin`). uv, Python, both virtual environments, Subread, RNA-SeQC and the test data were downloaded again into that folder. Caches and temporary files were kept inside the folder.

**Not covered.** Step 1 of the installation (`brew install`) was not executed, because FastQC, HISAT2 and SAMtools were already installed and existing software was not to be changed. The same machine was used, so this is not a test on a second computer.

**Result.** Every executed block finished without error, and no change to the README was needed afterwards. The checks are listed in `validation/results/install_rehearsal.tsv`. In summary:

| Check | Result |
|---|---|
| Checksums of the three downloaded archives | OK |
| Packages installed from the lock files | 52 and 70, identical to the lock files. `pip check` reported no broken requirements |
| Test data | 14 files fetched and verified |
| Dry run, then run | 67 jobs planned, 67 completed (22 s on 4 cores) |
| Count matrix | Matches `validation/expected.sha256` |
| Unit tests | 42 pass |
| MultiQC report checks | 26 OK, 2 information only, none failed |
| Second dry run | Nothing to be done |
| Jobs per rule and rule graph | Identical to the recorded ones (`job_counts.tsv` for V1, `docs/dag/rulegraph.mmd`) |
| Figures drawn again with `docs/figures/make_figures.py` | Both PNG files byte-identical to the ones in this repository. The PDF files differ only in their creation date |

**What was identical to the earlier run, and what was not.** Of the 195 output and input files, 142 were byte-identical to those of the earlier run in another folder. The other 53 were examined:

| Files | Why the bytes differ | Content |
|---|---|---|
| BAM files and their indexes | The header records the command line, which contains absolute paths | Alignment records identical in all 6 samples |
| Per-sample featureCounts tables | The first line records the command line | Gene IDs and counts identical in all 6 samples |
| FastQC reports (HTML and zip) | The report contains the date | `fastqc_data.txt` identical in all 12 files |
| RSeQC `.geneBodyCoverage.r` | Contains the absolute path of a plot file. The file is not used | The coverage values (`.geneBodyCoverage.txt`) are identical |
| MultiQC report and its log, JSON and source list | Run time, absolute paths in the source list, and the notes text (below) | The general statistics table and the per-tool tables are identical |
| RNA-SeQC notes | Translated (below) | Same numbers |

So byte-identity is a suitable test for the count matrix and the other derived tables, but not for files that embed a path or a date.

**Language of the generated notes.** In the runs of sections 1 to 5, the RNA-SeQC notes written by `rnaseqc_notes` were in Japanese. For this release they were translated to English. Only the text changed. This was checked by running both versions of the script on the same inputs in six cases (the real results, an unstranded setting, reads flagged as duplicates, an annotation with an rRNA gene, metrics that are NaN for a known reason, and inputs that fail the checks): the table `rnaseqc_evaluation_scope.tsv` was byte-identical in every case, each note had the same structure and the same numbers, and both versions stopped in the same cases. The change affects four rules (`rnaseqc_notes`, `multiqc_custom_content`, `multiqc`, `multiqc_check`). The rule graph, the job counts and the count matrix are unchanged, so the results of sections 2 to 5 apply to this version. This was then confirmed by running all scenarios again (section 7).

**Existing environment.** A record taken before and after showed no change in the installed Homebrew packages, in the relevant folders of the home directory, in the shell configuration files, in an existing Conda installation, or in the 385 files of the earlier project folder.

## 7. Recheck with the release version (2026-12-05)

**Purpose.** Sections 2 to 5 were run before the generated notes were translated (section 6). To make sure that they hold for the version that is released, all scenarios and the joint-counting comparison were run again with exactly the files of this repository.

**Method.** `validation/run_recheck.py` runs V1 to V6 and the joint-counting comparison in one go and writes tables to a new folder. It was run in the folder used for section 6. The added sample was copied from the earlier download and checked against `validation/data_manifest.tsv`. Nothing was downloaded. The earlier tables in `validation/results/` were not changed. The new tables are in `validation/results/recheck_v1.0.0/`.

**Result.** All 31 comparisons with the first validation gave the same result (`comparison_with_first_validation.tsv`).

| Scenario | Jobs, first validation | Jobs, recheck | Time, first validation | Time, recheck |
|---|---|---|---|---|
| V1 | 67 | 67 | 16.9 s | 17.2 s |
| V2 | 0 | 0 | 0.5 s | 0.4 s |
| V3 | 16 | 16 | 5.7 s | 5.2 s |
| V4 | 16 | 16 | 5.4 s | 5.3 s |
| V5 | 11 | 11 | 3.0 s | 3.1 s |

- **Jobs per rule.** Identical for every scenario.
- **Per-file comparison.** The status of every file before and after each scenario (unchanged, rewritten, changed, added) was the same as in the first validation: 240 files for V2, 269 files for V3, V4 and V5.
- **Count matrix.** The SHA-256 after V1, V2, V3, V4 and V5 equals the one from the first validation at the same stage (`checksums.tsv`). The observations of section 2 about which cells changed therefore hold unchanged.
- **QC values.** After V5, the MultiQC tables (general statistics, FastQC, HISAT2, featureCounts, RNA-SeQC, RSeQC), the strandedness summary, the RNA-SeQC evaluation table, the report check table, and the per-sample RNA-SeQC, RSeQC, HISAT2 and featureCounts result files (7 samples each) were byte-identical to those of the first validation.

**V6.** The times below are a separate measurement. The times of section 3 are the ones first reported, and they are not replaced.

| Cores | Run 1 | Run 2 | Mean | Speedup over 1 core | Parallel efficiency |
|---|---|---|---|---|---|
| 1 | 49.1 s | 48.8 s | 49.0 s | 1.00 | 100% |
| 2 | 30.9 s | 30.8 s | 30.9 s | 1.59 | 79% |
| 4 | 16.9 s | 17.1 s | 17.0 s | 2.88 | 72% |
| 8 | 10.2 s | 9.8 s | 10.0 s | 4.90 | 61% |

In all 8 runs the 67 jobs completed and the count matrix matched `validation/expected.sha256`. The mean times differ from those of section 3 by at most 1.2 s.

**Joint counting.** featureCounts was run once on the six BAM files of the main run and compared with the count matrix built from the per-sample runs: 744 of 744 cells were identical, the gene order was identical, and all 14 summary categories agreed for every sample (`joint_vs_per_sample_counts.tsv`). This repeats the first row of section 5, which until now was recorded only as a statement.

**Note on the procedure.** The recheck was run twice. In the first run the script recorded the state of result files but not of log files, so its per-file tables covered fewer files than those of the first validation and could not be compared directly. On the files common to both, there was no difference. The script was changed to record the same set of files, and the recheck was repeated from the start. The tables in this repository are from the second run. Job counts and count matrices were the same in both runs.

**Existing environment.** As in section 6, a record taken before and after showed no change outside the folder used for the recheck.

## 8. Files

| File | Content |
|---|---|
| `validation/config.validation.yaml` | Settings for the separate output folder |
| `validation/config.v5_featurecounts_B.yaml` | The settings change for V5 |
| `validation/samples.6.tsv`, `validation/samples.7.tsv` | Sample tables with 6 and 7 samples |
| `validation/data_manifest.tsv` | Source and SHA-256 of the added sample |
| `validation/snapshot.py` | Records and compares file checksums and times |
| `validation/summarize_dryruns.py` | Extracts planned job counts from dry-run output |
| `validation/results/runs.tsv` | Planned and completed jobs and times for V1 to V5 |
| `validation/results/job_counts.tsv` | Planned jobs per rule for V1 to V5 |
| `validation/results/V2.compare.tsv` to `V5.compare.tsv` | Per-file comparison for each scenario |
| `validation/results/V6_cores.tsv` | The 8 runs of V6 |
| `validation/results/install_rehearsal.tsv` | Checks of the installation from an empty folder |
| `validation/run_recheck.py` | Runs V1 to V6 and the joint-counting comparison and writes tables to a new folder |
| `validation/results/recheck_v1.0.0/` | Tables of the recheck with the release version (section 7) |
| `validation/expected.sha256` | Expected checksum of the count matrix of the main run |

The raw dry-run output and run logs are not in the repository, because they contain absolute paths of the test machine. The job counts taken from them are in `job_counts.tsv`.

## 9. Commands

```bash
# V1 and V2
./smk --cores 4 --configfile validation/config.validation.yaml

# V3 and V4
./smk --cores 4 --configfile validation/config.validation.yaml --config samples=validation/samples.7.tsv

# V5
./smk --cores 4 --configfile validation/config.validation.yaml validation/config.v5_featurecounts_B.yaml \
      --config samples=validation/samples.7.tsv
```

Before V1, copy the 12 FASTQ files from `data/test/fastq/` to `validation/work/data/fastq/`. Before V3, download the two files listed in `validation/data_manifest.tsv`, check their SHA-256 and copy them to the same folder. Before V4, replace the two WT_REP1 files in that folder (`SRR6357070_1.fastq.gz` and `SRR6357070_2.fastq.gz`) with their first 40,000 reads.

`validation/run_recheck.py` performs all of these steps, V6 and the joint-counting comparison in one run:

```bash
env -i HOME="$HOME" PATH=/usr/bin:/bin .venv/bin/python validation/run_recheck.py validation/results/<new folder>
```

The figures are drawn by `docs/figures/make_figures.py` from `docs/dag/rulegraph.mmd` and the tables of the first validation in `validation/results/`.
