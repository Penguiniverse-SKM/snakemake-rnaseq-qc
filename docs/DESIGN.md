# Design notes

This file summarises the design decisions behind the workflow and the reasons for them.
Statements marked "tested" were checked by running the workflow on the test machine (macOS 27.2, Apple Silicon). Statements marked "not tested" are expectations only.

## 1. Constraints

The workflow was designed under these constraints.

- No Conda in any form: no Anaconda, Miniconda, Miniforge, Conda or Mamba, and no use of Snakemake's Conda integration (`--use-conda`, `conda:` in rules).
- No administrator rights, and no container runtime (Docker, Apptainer) as a requirement.
- No change to software that is already installed, and no change to shell configuration files.
- Software must be obtainable under licences that allow the intended use. Licences that were not checked are recorded as not checked.
- Public data or test data only.

## 2. Python environment

**Decision.** Fetch a standalone CPython build into the project folder with uv, then use the standard `venv` module and `pip`. uv is used only to fetch Python.

**Reasons.**

- The system Python on the test machine (3.9) is older than Snakemake 9 requires (3.11 or later).
- Installing Python through Homebrew would have upgraded shared libraries (OpenSSL, SQLite) that other installed software uses. A dry run showed this before anything was installed.
- The python.org installer needs an administrator password.
- The standalone build is self-contained and can be placed in any folder without special rights.

**Keeping everything inside the project.** uv is run with `UV_PYTHON_INSTALL_DIR`, `UV_CACHE_DIR`, `UV_PYTHON_INSTALL_BIN=0` and `UV_NO_CONFIG=1`, and pip with `PIP_CACHE_DIR` and `PIP_CONFIG_FILE=/dev/null`. The uv installer script is not used, because it can edit shell configuration. The archive is downloaded directly and its checksum is compared.

**Tested.** The interpreter links only to system libraries and to files shipped with it. OpenSSL and SQLite are built in. No file was created in the home folder.

**Two environments.** `.venv` holds Snakemake (52 packages). `.venv-qc` holds RSeQC, MultiQC and the packages the GTEx script needs (70 packages). Keeping them apart means a QC tool cannot change the versions Snakemake runs with.

**Known cost.** A virtual environment stores absolute paths, so it must be rebuilt if the project folder is moved.

## 3. Keeping Conda out

A machine can have Conda on its `PATH` for other purposes. A tool called by name alone could then silently be the Conda build. Two measures prevent this.

1. **The wrapper `./smk`.** It starts Snakemake with `env -i`, an empty environment, and a `PATH` of `.venv/bin:/usr/bin:/bin`. It also points caches and temporary files into the project folder.
2. **Checks at start-up**, including dry runs. The workflow stops if `CONDA_*` or `MAMBA_*` variables are set or Conda is on the `PATH`, and if any tool path is missing, not executable, or resolves into a Conda installation.

Tools are never found through `PATH`. Every external tool has an explicit path in `config/tools.<os>.yaml`.

## 4. Separating settings

| File | Content | Shared between operating systems |
|---|---|---|
| `config/config.yaml` | Analysis settings | yes |
| `config/samples.tsv` | Samples and FASTQ paths | yes |
| `config/tools.<os>.yaml` | Paths of external tools | no, one file per OS |

The Snakefile chooses the tools file from the operating system. Only `tools.macos.yaml` exists. A Linux file was deliberately not written, because nothing has been tested on Linux.

Tool paths are passed to rules as `params`. When a path changes, which usually means the tool changed, Snakemake re-runs the rules that use it.

## 5. One strandedness value

`strandedness` in `config/config.yaml` is the single source for four settings.

| Value | HISAT2 `--rna-strandness` | featureCounts `-s` | RNA-SeQC `--stranded` | GTEx collapse script |
|---|---|---|---|---|
| `none` | not given | 0 | not given | default |
| `forward` | `FR` | 1 | `FR` | `--stranded` |
| `reverse` | `RF` | 2 | `RF` | `--stranded` |

RSeQC `infer_experiment.py` measures strandedness from the alignments. A summary rule writes the measured value beside the configured one, with a `consistent` column. A mismatch does not stop the workflow and never changes the configuration. The person running the analysis decides.

Tested: the six test samples were measured as `reverse`, and the measurement did not change when HISAT2 was run with or without `--rna-strandness`.

## 6. Annotation handling

The downloaded GTF is never edited. Every derived file is a separate output with a report of what was done.

- **`validate_gtf`** writes a validated GTF for featureCounts. Rows on sequences that are absent from the FASTA are removed and listed. Bad coordinates, an invalid strand or a missing `gene_id` stop the workflow. Nothing is repaired silently. In the test annotation one row was removed.
- **`gtf_to_bed12`** converts the GTF to BED12 for RSeQC with a script that uses only the standard library. Coordinates change from 1-based inclusive to 0-based half-open. The coding region is taken from CDS rows. If a transcript has no CDS rows, the coding region is left empty and not guessed. The UCSC conversion tools were not used, because their licence terms could not be confirmed.
- **Collapsed GTF for RNA-SeQC**, in three steps.
  1. `prepare_collapse_gtf` adds `gene` rows when they are missing and orders rows as gene, transcript, exon. The coordinates of an added row are the span of its transcripts. Attributes are copied only from existing rows. A missing biotype is an error and is not filled in.
  2. `collapse_gtf` runs the unmodified GTEx script `collapse_annotation.py`. It merges the exons of each gene and removes regions where genes overlap.
  3. `collapse_gtf_report` recomputes the expected result independently, compares it with the script's output, and checks that each gene has one transcript and that no overlap remains.

Missing biological information is never filled in by guessing.

## 7. Alignment

- `hisat2-build` is a Python script. The workflow starts it with the project's Python, so it does not depend on the interpreter named in the script's first line. On the test machine that line pointed to a Python that did not exist.
- `hisat2 | samtools view -b` writes BAM directly. Snakemake runs shell commands with `pipefail`, so a failure of the first program fails the job. After sorting, `samtools quickcheck` verifies the BAM file.
- HISAT2 gets the rule's threads minus one, and `samtools view` gets one.
- `--skip-read-lengths` skips a helper script used only for repeat indexes. Tested: the alignments were identical with and without it.
- The unsorted BAM is a temporary file and is deleted when it is no longer needed.

## 8. Counting

- featureCounts runs **once per sample**. Jobs can run in parallel, and adding a sample does not recount the others. Tested: the merged matrix equals a single joint run in all 744 cells.
- Fragments are counted for paired-end data (`-p --countReadPairs`).
- `count_matrix` merges the per-sample tables with a script that uses only the standard library. It stops on an empty or duplicated gene ID, on a non-integer count, and if the gene order differs between samples.
- The official prebuilt Subread binary is used, with the checksum published by the project.

## 9. RSeQC

- Only `infer_experiment.py` and `geneBody_coverage.py` are used.
- `geneBody_coverage.py` is run with `--skip-plot`, so R is not needed. MultiQC draws the curve.
- `geneBody_coverage.py` appends to a `log.txt` in the current folder. Each job therefore runs in its own temporary folder and receives absolute paths.

## 10. RNA-SeQC 2

- **Every option is passed explicitly**, even when the value equals the documented default, and the options are written to the log. The reason is a discrepancy found during development: for `--offset` and `--gene-length`, the help text and metric definitions of version 2.4.2 state 150 and 600, but the source code uses 0 and 200 when the options are omitted. The workflow passes the documented values.
- **`--mapping-quality 60`**. The default of 255 is the value STAR gives to uniquely mapped reads. HISAT2 gives 60. Tested: with 255, no read counted as high quality.
- The collapsed GTF is used only after its checking report has been produced.
- A separate rule, `rnaseqc_notes`, reads the results and writes notes on interpretation. The notes depend on the data: whether any read is flagged as a duplicate, whether the annotation has rRNA genes, whether a strand option was given.
- RNA-SeQC's per-gene counts are kept as supporting QC output. The count matrix always comes from featureCounts.
- The official macOS binary is an Intel build and runs under Rosetta 2 on Apple Silicon.

## 11. MultiQC

- **Explicit inputs.** Every QC file is an input of the rule. MultiQC receives the list through `--file-list` and never scans a folder, so a stale file left in a results folder cannot enter the report. `--module` limits the modules, and `--require-logs` makes a missing input an error.
- **No outside contact.** `no_version_check: true` and `no_ai: true`. Tested: the report was generated with network access blocked.
- **No dependence on the home folder.** MultiQC reads `~/.multiqc_config.yaml` if it exists, so the rule runs with `HOME` set to an empty folder inside the project.
- **No absolute paths in the report** (`show_analysis_paths: false`).
- **Checked after it is written.** `multiqc_check` reads the report data and verifies sample names per tool, the files that were read, the sections and the absence of absolute paths. A failed check stops the workflow.
- **Workflow notes.** The strandedness summary and the RNA-SeQC notes are added as custom content. The original QC files are never modified.

## 12. Things not done

- No read trimming. The `fastp` entry in the configuration is a placeholder.
- No duplicate marking, so duplicate rate and library complexity are not measured.
- No splice-site information in the HISAT2 index.
- No gene lengths or normalised values. They can be added later from the featureCounts output.
- No Linux support yet. The workflow files were written to avoid absolute paths and macOS-only commands, with the aim of running unchanged on Linux. This has not been tested.
