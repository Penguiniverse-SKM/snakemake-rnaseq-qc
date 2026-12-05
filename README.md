# snakemake-rnaseq-qc: a Conda-free RNA-seq workflow with Snakemake

A small, reproducible RNA-seq workflow written in [Snakemake](https://snakemake.github.io/).
It takes paired-end FASTQ files to a raw gene count matrix and a MultiQC report, and it does so without Conda.

> **Status.** Version 1.0.0. Tested on **one machine only: macOS 27.2 on Apple Silicon (arm64)**.
> It has not been run on Linux, on Intel Macs or on Windows. See [Limitations](#10-limitations).

## 1. Overview

- **What it does.** FastQC, HISAT2, SAMtools, featureCounts, a raw count matrix, RSeQC, RNA-SeQC 2 and MultiQC, as 21 Snakemake rules.
- **What it is for.** It is a worked example of a reproducible workflow: pinned versions, explicit analysis settings, automatic checks of intermediate files, and re-execution of only the steps affected by a change. The repository records how each of these was tested.
- **What it is not.** It is not a biological analysis. The bundled configuration runs on a reduced public yeast dataset (chromosome I, 50,000 read pairs per sample). The numbers it produces show that the workflow runs. They say nothing about data quality or biology.
- **Design premise.** The workflow is meant for environments where Conda-based distributions (Anaconda, Miniconda, Miniforge, Mamba) cannot be used, where administrator rights are not available, and where existing software must not be modified.

"Conda-free" has a specific meaning here:

| Part | How it is installed | Conda | Homebrew |
|---|---|---|---|
| Python, Snakemake, RSeQC, MultiQC | A standalone CPython build, the standard `venv` module and `pip`, all inside the project folder | not used | not used |
| Subread (featureCounts), RNA-SeQC 2 | Official prebuilt binaries, unpacked inside the project folder | not used | not used |
| FastQC, HISAT2, SAMtools | **Homebrew** packages already present on the test machine | not used | **used** |

So the workflow does not depend on Conda in any form, including Snakemake's Conda integration, and the launcher refuses to start if Conda is visible in the environment. It does depend on Homebrew for three tools.

## 2. Workflow

![Workflow structure](docs/figures/fig1_workflow.png)

*Figure 1. Structure of the workflow. The 21 rules are grouped into 12 boxes. Arrows are derived from the rule graph that Snakemake reports (`docs/dag/rulegraph.mmd`), not drawn by hand. An orange dot marks a QC output that MultiQC collects.*

| Step | Rules | Tool and tested version | Main output |
|---|---|---|---|
| Raw read QC | `fastqc` | FastQC 0.12.1 | `results/qc/fastqc/` |
| Annotation check | `validate_gtf` | own script | validated GTF, `results/reference/gtf_validation_report.tsv` |
| Genome index | `hisat2_build` | HISAT2 2.2.1 | `resources/<reference>/hisat2/` |
| Alignment | `hisat2_align` | HISAT2 2.2.1, SAMtools 1.24 | `results/qc/hisat2/<sample>.hisat2.summary.txt` |
| Sort and index | `samtools_sort`, `samtools_index` | SAMtools 1.24 | `results/align/<sample>.bam`, `.bam.bai` |
| Gene counting | `featurecounts` | Subread 2.1.1 | `results/counts/featurecounts/` |
| Count matrix | `count_matrix` | own script | `results/counts/count_matrix.tsv` |
| GTF to BED12 | `gtf_to_bed12` | own script | BED12 for RSeQC |
| Collapsed GTF | `prepare_collapse_gtf`, `collapse_gtf`, `collapse_gtf_report` | GTEx `collapse_annotation.py` plus own scripts | collapsed GTF for RNA-SeQC, `results/reference/collapsed_gtf_report.tsv` |
| Strandedness and gene-body QC | `rseqc_infer_experiment`, `rseqc_infer_experiment_summary`, `rseqc_genebody_coverage` | RSeQC 5.0.6 | `results/qc/rseqc/` |
| RNA-seq metrics | `rnaseqc`, `rnaseqc_notes` | RNA-SeQC 2.4.2 | `results/qc/rnaseqc/` |
| Report | `multiqc_custom_content`, `multiqc`, `multiqc_check` | MultiQC 1.35 | `results/multiqc/multiqc_report.html`, `multiqc_check.tsv` |

The raw count matrix comes from featureCounts only. RNA-SeQC also reports per-gene counts, but they are kept as supporting QC output and never replace the count matrix.

Library strandedness is one value in `config/config.yaml` (`none`, `forward` or `reverse`). The HISAT2, featureCounts, RNA-SeQC and collapsed-GTF settings are all derived from it. RSeQC measures strandedness from the data and the result is recorded next to the configured value, but the configuration is never changed automatically.

The full rule graph and job graph are in [`docs/dag/`](docs/dag/README.md). Design decisions and their reasons are in [`docs/DESIGN.md`](docs/DESIGN.md).

## 3. Requirements

Tested configuration:

| Item | Tested with |
|---|---|
| OS and CPU | macOS 27.2, Apple Silicon (arm64) |
| Compiler | Xcode command line tools (needed once, to build the `pyBigWig` dependency of RSeQC) |
| Rosetta 2 | Installed. The official RNA-SeQC 2.4.2 macOS binary is an Intel (x86_64) build. `/usr/bin/pgrep -q oahd && echo installed` shows whether Rosetta 2 is present |
| Homebrew | Installed under `/opt/homebrew` |
| Java | OpenJDK 27 from Homebrew (a dependency of the FastQC package) |
| Disk space | About 2 GB (`.venv-qc` alone is about 1.1 GB) |

The exact versions, sources and checksums of everything used are in [`tool_versions.tsv`](tool_versions.tsv), [`requirements.lock.txt`](requirements.lock.txt) (52 packages) and [`requirements-qc.lock.txt`](requirements-qc.lock.txt) (70 packages).

**Using other versions.** The expected results in this repository were produced with the versions above. Homebrew installs the current version of a package and does not make it easy to install an older one, so your FastQC, HISAT2 and SAMtools may be newer. The workflow may still run, but alignments, counts and QC values can differ, and the checksum comparison in [section 7](#7-checking-your-run) may then fail for reasons that have nothing to do with a mistake on your side. If you use other versions, record them and compare the count matrix by value instead of by checksum.

## 4. Installation

Run every command from the root of the repository. Nothing is written outside the project folder except by Homebrew in step 1. No shell configuration file is changed.

Commands start with `env -i ...` so that they run in a clean environment and do not pick up Conda paths or variables from your shell. Caches and temporary files are directed into `tools/` inside the project folder.

### Step 1. FastQC, HISAT2 and SAMtools (Homebrew)

```bash
brew install --dry-run fastqc samtools brewsci/bio/hisat2   # shows what would be installed or upgraded
brew install fastqc samtools brewsci/bio/hisat2
```

Installing a Homebrew package can upgrade other packages that it depends on. Read the dry-run output first if other software on your machine depends on Homebrew libraries.

On the test machine these three packages were already installed, so the `brew install` command above was not itself part of the testing. Check your versions with `brew list --versions fastqc hisat2 samtools` and compare them with the table in section 2.

The tool paths are listed in [`config/tools.macos.yaml`](config/tools.macos.yaml). They assume the Apple Silicon Homebrew prefix `/opt/homebrew`. Edit the file if your tools are elsewhere. The workflow checks at start-up that every path exists, is executable and does not point into a Conda installation.

### Step 2. Python 3.12 inside the project

[uv](https://github.com/astral-sh/uv) is used for one thing only: fetching a standalone CPython build into the project folder.

```bash
mkdir -p tools/downloads tools/uv tools/tmp

curl -L -o tools/downloads/uv-aarch64-apple-darwin.tar.gz \
  https://github.com/astral-sh/uv/releases/download/0.13.12/uv-aarch64-apple-darwin.tar.gz
echo "d905e1a64548255c3ed1235fc933e5f7d0d5b7351d2b458c715d47577fe1412c  tools/downloads/uv-aarch64-apple-darwin.tar.gz" | shasum -a 256 -c
tar -xzf tools/downloads/uv-aarch64-apple-darwin.tar.gz -C tools/uv --strip-components=1

env -i HOME="$HOME" PATH=/usr/bin:/bin TMPDIR="$PWD/tools/tmp" \
  UV_PYTHON_INSTALL_DIR="$PWD/tools/python" UV_CACHE_DIR="$PWD/tools/uv-cache" \
  UV_PYTHON_INSTALL_BIN=0 UV_NO_CONFIG=1 \
  tools/uv/uv python install 3.12.16 --managed-python
```

Stop if `shasum` does not print `OK`.

### Step 3. Two virtual environments

`.venv` holds Snakemake. `.venv-qc` holds RSeQC, MultiQC and the packages that the GTEx script needs.

```bash
PY="tools/python/cpython-3.12.16-macos-aarch64-none/bin/python3.12"

env -i HOME="$HOME" PATH=/usr/bin:/bin "$PY" -m venv .venv
env -i HOME="$HOME" PATH="$PWD/.venv/bin:/usr/bin:/bin" TMPDIR="$PWD/tools/tmp" \
  PIP_CACHE_DIR="$PWD/tools/pip-cache" PIP_CONFIG_FILE=/dev/null \
  .venv/bin/python -m pip install -r requirements.lock.txt

env -i HOME="$HOME" PATH=/usr/bin:/bin "$PY" -m venv .venv-qc
env -i HOME="$HOME" PATH="$PWD/.venv-qc/bin:/usr/bin:/bin" TMPDIR="$PWD/tools/tmp" \
  PIP_CACHE_DIR="$PWD/tools/pip-cache" PIP_CONFIG_FILE=/dev/null \
  .venv-qc/bin/python -m pip install -r requirements-qc.lock.txt
```

`pyBigWig` is built from source during the second install. It needs a C compiler and the zlib and libcurl headers, which the Xcode command line tools provide.

The virtual environments store absolute paths. If you move or rename the project folder, delete `.venv` and `.venv-qc` and repeat this step.

### Step 4. Subread (featureCounts)

```bash
curl -L -o tools/downloads/subread-2.1.1-macOS-arm64.tar.gz \
  https://sourceforge.net/projects/subread/files/subread-2.1.1/subread-2.1.1-macOS-arm64.tar.gz/download
echo "58f4d9a08d88334871fd89a1a87df1fc5560fe6ebad2e4527514cd7f8e3bf49a  tools/downloads/subread-2.1.1-macOS-arm64.tar.gz" | shasum -a 256 -c
tar -xzf tools/downloads/subread-2.1.1-macOS-arm64.tar.gz -C tools
tools/subread-2.1.1-macOS-arm64/bin/featureCounts -v
```

The checksum is the one published on the Subread download page.

### Step 5. RNA-SeQC 2

```bash
curl -L -o tools/downloads/rnaseqc.v2.4.2.macos.gz \
  https://github.com/getzlab/rnaseqc/releases/download/v2.4.2/rnaseqc.v2.4.2.macos.gz
echo "ed9b98b27634c9d58ceb39f3e9e8bb8c4036de7c572f26479f5b0d9d25f4f561  tools/downloads/rnaseqc.v2.4.2.macos.gz" | shasum -a 256 -c
mkdir -p tools/rnaseqc-2.4.2
gunzip -c tools/downloads/rnaseqc.v2.4.2.macos.gz > tools/rnaseqc-2.4.2/rnaseqc
chmod +x tools/rnaseqc-2.4.2/rnaseqc
tools/rnaseqc-2.4.2/rnaseqc --version
```

The RNA-SeQC project does not publish a checksum for this file. The value above was computed from the file downloaded for this project, so it shows that you received the same file, not that the file is the one its authors built.

## 5. Test data

The test data are not stored in this repository. A script downloads them and checks every file against a recorded SHA-256.

```bash
env -i HOME="$HOME" PATH=/usr/bin:/bin .venv/bin/python setup/fetch_test_data.py
```

This fetches 14 files (about 27 MB): 12 FASTQ files for 6 samples, one genome FASTA and one GTF. The script stops without saving a file if a checksum does not match. Add `--check-only` to verify files that are already present. The script prints `OK`, `MISSING` or `MISMATCH` for each file. Its closing message is in Japanese.

| Item | Value |
|---|---|
| Source repository | [nf-core/test-datasets](https://github.com/nf-core/test-datasets), `rnaseq` branch |
| Pinned commit | `9dd6d014f560e182047992834a8d267214fbccd1` (every URL in `config/test_data_manifest.tsv` contains it) |
| Licence of the source repository | MIT, "Copyright (c) 2018 nf-core" (the `LICENSE` file at the pinned commit) |
| Original study | Wu ACK, Patel H, Chia M, Moretto F, Frith D, Snijders AP, van Werven FJ. Repression of Divergent Noncoding Transcription by a Sequence-Specific Transcription Factor. *Mol Cell.* 2018;72(6):942-954.e7. doi:[10.1016/j.molcel.2018.10.018](https://doi.org/10.1016/j.molcel.2018.10.018). PMID 30576656 |
| Accessions | GEO GSE110004, the accession given in the article. The RNA-seq samples used here are also listed under GEO GSE107813 (BioProject PRJNA421472, SRA SRP126328) |
| Organism and library | *Saccharomyces cerevisiae*, 101 bp paired-end, strand-specific. The workflow is configured with `reverse`, and RSeQC measured `reverse` |
| Samples used | Wild type, replicates 1 to 3 (SRR6357070 to SRR6357072), and Rap1 depletion for 2 hours, replicates 1 to 3 (SRR6357079 to SRR6357081) |
| Reduction | Done by nf-core: reads classified by Kraken2 were sampled down to 50,000 read pairs per sample with seqtk (seed 100). This is not a random sample of the whole library |
| Reference | Chromosome I only (230,218 bp, 124 genes), from the iGenomes R64-1-1 Ensembl files |

The sequence data come from NCBI. NCBI states that it "places no restrictions on the use or distribution of the data" in its molecular databases, and also that submitters may hold rights in the data they submitted ([NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/)). If you reuse the data, cite the original study and the accession number. GEO also recommends citing the GEO database paper ([GEO: citing and linking](https://www.ncbi.nlm.nih.gov/geo/info/linking.html)).

The R64-1-1 reference genome originates from the Saccharomyces Genome Database (SGD), which releases its data under CC BY 4.0 (Engel et al., *GENETICS* 2025, doi:[10.1093/genetics/iyae185](https://doi.org/10.1093/genetics/iyae185)). The files used here were taken by nf-core from iGenomes, whose pages state no terms of their own. What was and was not established is listed in [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md).

## 6. Running the workflow

Always start Snakemake through the wrapper `./smk`. It runs Snakemake with an empty environment and a minimal `PATH`, so Conda cannot leak in, and it keeps caches and temporary files inside the project folder. All Snakemake options can be passed to it.

```bash
./smk -n            # dry run: lists the planned jobs and runs nothing (67 jobs on a fresh copy)
./smk --cores 4     # run
```

On the test machine the full run took about 17 to 22 seconds on 4 cores.

| Configuration file | Content |
|---|---|
| `config/config.yaml` | Analysis settings: sample table, reference, strandedness, tool parameters |
| `config/samples.tsv` | One row per sample: name, condition, replicate, FASTQ paths, accessions |
| `config/tools.macos.yaml` | Paths of the external tools on macOS |
| `config/multiqc_config.yaml` | MultiQC settings (no version check, no AI features, sample name handling) |

| Main output | Content |
|---|---|
| `results/counts/count_matrix.tsv` | Raw count matrix, 124 genes by 6 samples for the test data |
| `results/multiqc/multiqc_report.html` | QC report for all tools. Open it in a browser |
| `results/multiqc/multiqc_check.tsv` | Result of the automatic checks of the report |
| `results/qc/rseqc/infer_experiment_summary.tsv` | Measured strandedness next to the configured value |
| `results/qc/rnaseqc/rnaseqc_interpretation_notes.md` | Notes on reading the RNA-SeQC metrics, generated from the data |
| `results/reference/*.tsv` | Records of what was checked or changed in the annotation |

To use your own data, edit `config/samples.tsv` and the `reference` and `strandedness` entries of `config/config.yaml`. Only paired-end libraries are supported.

## 7. Checking your run

**Count matrix.** With the tested tool versions and the test data, the count matrix should be byte-identical to the one produced on the test machine:

```bash
shasum -a 256 -c validation/expected.sha256
```

Do not expect every output file to have the same checksum as in another folder or on another machine. BAM headers, the header line of the featureCounts tables, FastQC reports and the MultiQC report record command lines with absolute paths, or dates. In a second run in a different folder on the test machine, these files differed while the alignment records, gene counts and QC values in them were identical.

**Unit tests.** 42 tests cover the scripts that convert annotation files (GTF to BED12, preparation of the GTF, collapsed GTF). They use small artificial inputs and need no test data.

```bash
env -i HOME="$HOME" PATH=/usr/bin:/bin TMPDIR="$PWD/tools/tmp" .venv/bin/python -m unittest discover -s tests
```

**Report checks.** The workflow itself fails if the MultiQC report is not what was intended. `results/multiqc/multiqc_check.tsv` lists 28 checks: sample names agree across tools, only the listed files were read, every section is present, and the report contains no absolute path of the machine. On the test data, 26 are `OK` and 2 are information only.

## 8. Validation results

All results below were obtained on the test machine with the test data. Details, including how each check was done, are in [`docs/VALIDATION.md`](docs/VALIDATION.md).

The numbers in this section are from the first validation (2026-12-04). Every check in it was run again with this release version on 2026-12-05 by `validation/run_recheck.py`. Job counts, the count matrix at every stage and the QC tables were identical to the first validation. The tables of that second run, including its own timings, are in [`validation/results/recheck_v1.0.0/`](validation/results/recheck_v1.0.0/).

**Full run.** All 67 jobs finish and every built-in check passes.

**Per-sample counting gives the same matrix as one joint run.** The workflow runs featureCounts once per sample and then merges the results. A single featureCounts run on all six BAM files gives the same values in all 744 cells (124 genes by 6 samples).

**Only affected steps are re-run.** Each scenario was run in a separate output folder. The number of jobs was predicted beforehand, and file checksums and modification times were compared before and after.

| Scenario | Change | Jobs expected | Jobs run | Time (4 cores) |
|---|---|---|---|---|
| V1 | Full run, 6 samples, empty output folder | 67 | 67 | 16.9 s |
| V2 | Run again with no change | 0 | 0 | 0.5 s |
| V3 | Add a seventh sample | 16 | 16 | 5.7 s |
| V4 | Replace the FASTQ pair of one sample | 16 | 16 | 5.4 s |
| V5 | Add a featureCounts option (`-B`) | 11 | 11 | 3.0 s |

In V3 and V4 the files of the untouched samples and of the reference were unchanged in content and in modification time. In V5 the BAM, FastQC, RSeQC and RNA-SeQC files were unchanged.

**More cores, same result.** The full run was repeated on 1, 2, 4 and 8 cores, twice each. The count matrix was identical in all 8 runs.

| Cores | Mean time | Speedup | Parallel efficiency |
|---|---|---|---|
| 1 | 48.0 s | 1.00 | 100% |
| 2 | 29.6 s | 1.62 | 81% |
| 4 | 16.9 s | 2.85 | 71% |
| 8 | 10.0 s | 4.80 | 60% |

![Partial re-execution and scaling](docs/figures/fig2_reexecution_scaling.png)

*Figure 2. (a) Jobs executed in scenarios V1 to V5. (b) Speedup of the full run on 1 to 8 cores, mean of two runs. Both axes of (b) are logarithmic.*

These times come from a very small dataset. Most of each job is program start-up, so they do not predict run time or scaling on real data.

**Other checks.**

- Measured strandedness was `reverse` in all six samples (fraction 0.836 to 0.890), in agreement with the configuration.
- With RNA-SeQC's default mapping quality threshold of 255, no read counted as high quality. With 60, the value HISAT2 gives to uniquely mapped reads, the high quality rate was 0.875 to 0.888.
- The MultiQC report was generated with network access blocked, and the result was the same.

## 9. Reading the QC values

The test dataset is one yeast chromosome and 50,000 read pairs per sample. Use the QC values to confirm that the workflow ran, not to judge a library.

Some RNA-SeQC metrics are **not measured** in this workflow, although the tables show a number for them. None of these numbers means that quality is good.

| Metric | Shown value | Why it is not informative |
|---|---|---|
| Duplicate Rate of Mapped, Estimated Library Complexity | 0 | The workflow does not mark duplicates, so no read carries the duplicate flag |
| rRNA Rate | 0 | RNA-SeQC counts reads on genes annotated as rRNA. The chromosome I annotation has none |
| End 1 / End 2 Sense Rate | 0 and 1 | Fixed by definition when `--stranded` is given. For the measured value, see the RSeQC result |
| Chimeric Reads, Chimeric Alignment Rate | 0 | RNA-SeQC relies on a STAR tag that HISAT2 does not write, and the reference has one chromosome |
| Intronic Rate | very small | Yeast genes have few introns |

Other points that affect interpretation:

- **Mapping quality threshold.** RNA-SeQC's default of 255 fits STAR. HISAT2 uses 60 for uniquely mapped reads, so the workflow passes `--mapping-quality 60`. Change `rnaseqc.mapping_quality` if you change the aligner.
- **Documented and actual defaults of RNA-SeQC 2.4.2 differ.** The help text and metric definitions give `--offset 150` and `--gene-length 600`, but the source code uses 0 and 200 when the options are omitted. The workflow always passes every value explicitly, using the documented ones, and writes them to the log. Keep this in mind when comparing 3' bias with runs that omitted the options.
- **Few genes behind coverage metrics.** With the default settings, coverage metrics use only genes longer than 1,000 bp, and the 3' bias was computed from 4 genes per sample. `results/qc/rnaseqc/rnaseqc_evaluation_scope.tsv` gives the numbers per sample.
- **FastQC flags.** "Per base sequence content" and "Sequence Duplication Levels" are flagged as failed in all 12 files. The cause was not investigated. The reads were selected and sampled for testing, so these flags should not be read as findings about the original libraries.

The workflow writes notes of this kind, in English, into the MultiQC report (section "Workflow notes") and into `results/qc/rnaseqc/rnaseqc_interpretation_notes.md`. The notes are generated from the data, so they change if, for example, duplicates are marked or the annotation contains rRNA genes.

## 10. Limitations

- **One platform.** Everything was run on a single Apple Silicon Mac. On Linux the workflow stops at start-up, because `config/tools.linux.yaml` does not exist yet. Intel Macs need different tool paths and a different Subread build, and were not tried. Windows is not supported.
- **Reduced test data.** One chromosome and 50,000 read pairs per sample. Run time, memory use and parallel efficiency on real data are unknown.
- **Simple annotation.** In the test annotation every gene has exactly one transcript. The collapsed-GTF step was tested on genes with several transcripts only with small artificial inputs (unit tests), not with a real annotation from another organism.
- **QC metrics that are not measured.** Duplicate rate, library complexity, rRNA rate and chimeric reads (section 9).
- **Homebrew versions are not pinned.** A new installation may get newer FastQC, HISAT2 or SAMtools than the tested ones.
- **Installation steps.** Steps 2 to 5 of section 4, and sections 5 to 7, were re-run from an empty folder on the same test machine on 2026-12-05, by executing the code blocks of this README as written ([`docs/VALIDATION.md`](docs/VALIDATION.md), section 6). Step 1 (`brew install`) was not re-run, and no second machine was used.
- **Scope.** Paired-end libraries only. No read trimming: the `fastp` entry in `config/config.yaml` is a placeholder and has no effect. No duplicate marking, normalisation or differential expression. Genomes that need a large HISAT2 index (over 4 Gbp) are not handled.
- **Language.** Code comments, the workflow's own error messages and some console messages of the helper scripts are in Japanese. The MultiQC report, the generated notes, table headers and column names are in English.
- **No licence audit of dependencies.** See [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md) for what was and was not checked.

## 11. Licence, citation and acknowledgements

**Licence of this repository.** The code and documentation in this repository are released under the BSD 3-Clause License, see [`LICENSE`](LICENSE). Copyright (c) 2026 Penguiniverse. The one exception is the third-party file described next, which keeps its own licence.

**Third-party code in this repository.** `workflow/scripts/external/gtex-pipeline/collapse_annotation.py` is an unmodified file from the GTEx pipeline (Broad Institute, BSD 3-Clause). Its licence text and origin are kept beside it in `LICENSE.txt` and `SOURCE.md`.

**Tools.** No tool binaries are redistributed here. Each tool is downloaded from its own source under its own licence. Several are GPL-licensed (FastQC, HISAT2, Subread, RSeQC, MultiQC). The workflow runs them as separate programs. Versions, sources and licences are listed in [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md). If you publish results, cite the tools you used.

**Citing this workflow.** See [`CITATION.cff`](CITATION.cff). Version 1.0.0 is the version described in the accompanying course report: <https://github.com/Penguiniverse-SKM/snakemake-rnaseq-qc/tree/v1.0.0>. The commit hash of the tagged version is given in the release notes.

**Use of AI tools.** Claude Code was used to assist with workflow implementation, debugging, testing, and technical documentation. ChatGPT was used to support learning, review workflow design and validation strategies, and assist with literature research and report preparation. The project author defined the objectives, reviewed design decisions and validation results, and interpreted the findings.
