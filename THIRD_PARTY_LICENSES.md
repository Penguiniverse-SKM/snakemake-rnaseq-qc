# Third-party software and data

This file records which licences were looked up for the software and data that the workflow uses, and where each was checked.
It is a record of facts, not legal advice. Before using the workflow in an organisation, have the licences reviewed there.

- "Checked" means the named source was opened and read during development (December 2026).
- "Metadata only" means the licence was read from package metadata, not from the licence text.
- "Confirmed through ChatGPT" means the author confirmed what the source says by asking ChatGPT, an AI assistant that searched the web. The page was not opened and read directly as part of this record.
- Versions, download sources and checksums are in [`tool_versions.tsv`](tool_versions.tsv).

## 1. Code included in this repository

| Item | Licence | Notes |
|---|---|---|
| `workflow/scripts/external/gtex-pipeline/collapse_annotation.py` | BSD 3-Clause, Copyright (c) 2016-2018 Broad Institute, Inc. | Unmodified copy from `broadinstitute/gtex-pipeline`, commit `3218db7cba2980ffdf3bca2decddfcae0b2835fe`. The licence text is in `LICENSE.txt` beside the file, and the origin and SHA-256 are in `SOURCE.md` |
| Everything else | BSD 3-Clause, Copyright (c) 2026 Penguiniverse ([`LICENSE`](LICENSE)) | Written for this project |

No other third-party code, and no tool binary, is included.

## 2. Tools that the workflow runs

These are installed by the user from their own sources. The workflow starts each of them as a separate program. Its own scripts import only the Python standard library and, for the figure script, matplotlib.

| Software | Version | Licence | Where it was checked | Status |
|---|---|---|---|---|
| Snakemake | 9.27.2 | MIT | `LICENSE.md` in `snakemake/snakemake`, PyPI metadata | Checked |
| FastQC | 0.12.1 | GPL-3.0 | `LICENSE` in `s-andrews/FastQC`. Bundled libraries have their own licences | Main programme only |
| HISAT2 | 2.2.1 | GPL-3.0 | `LICENSE` in `DaehwanKimLab/hisat2` | Checked |
| SAMtools | 1.24 | MIT/Expat | `LICENSE` in `samtools/samtools` | Checked. htslib not checked |
| Subread (featureCounts) | 2.1.1 | GPL-3.0 | SourceForge project page and the `LICENSE` in the archive | Checked |
| RSeQC | 5.0.6 | GPL-3.0-or-later | PyPI classifier and `LICENSE` in the source distribution | Checked |
| RNA-SeQC | 2.4.2 | BSD-3-Clause | `LICENSE` in `getzlab/rnaseqc` | Checked. Libraries built into the binary (SeqLib, htslib, Boost) only partly checked |
| MultiQC | 1.35 | GPL-3.0 | `LICENSE` in `MultiQC/MultiQC`, PyPI classifier | Checked |
| uv | 0.13.12 | MIT or Apache-2.0 | `LICENSE-MIT`, `LICENSE-APACHE` in `astral-sh/uv` | Checked. Used only to fetch Python |
| CPython (python-build-standalone) | 3.12.16 | PSF-2.0 for CPython. Bundled libraries have their own licences | `LICENSE` and documentation of `astral-sh/python-build-standalone` | Policy checked. Bundled licence texts not read |
| OpenJDK (used by FastQC) | 27 | GPL-2.0-only with Classpath exception | Homebrew formula metadata | Metadata only |
| Homebrew | — | BSD-2-Clause | `LICENSE.txt` in `Homebrew/brew` | Checked |

## 3. Python packages

- `.venv` (Snakemake): 52 packages, pinned in `requirements.lock.txt`. Their licences were **not** reviewed one by one.
- `.venv-qc` (RSeQC, MultiQC, packages for the GTEx script): 70 packages, pinned in `requirements-qc.lock.txt`. The licence stated in each package's metadata is listed in [`docs/venv-qc_packages_licenses.tsv`](docs/venv-qc_packages_licenses.tsv). **Metadata only.** According to the metadata, the GPL packages are RSeQC and MultiQC, and the others are under MIT, BSD, Apache-2.0, PSF or MPL-2.0 style licences.

Two points to be aware of:

- **kaleido 0.2.1**, a required dependency of MultiQC, is MIT-licensed itself but ships a Chromium-based executable and other components with their own licences. These were not reviewed.
- **conda-inject**, a dependency of Snakemake, is a small MIT-licensed Python helper for Snakemake's Conda integration. It does not contain Conda, and this workflow does not use that integration. It is installed only because Snakemake requires it.

## 4. Test data

The test data and the reference sequences are downloaded by the user and are not included in this repository. The repository records only where they come from: the URLs, the pinned commit of the source repository, and a SHA-256 for every file.

| Item | Terms | Where it was checked |
|---|---|---|
| nf-core/test-datasets (source of the files) | MIT, "Copyright (c) 2018 nf-core" | `LICENSE` at the pinned commit `9dd6d014f560e182047992834a8d267214fbccd1` |
| Sequence data (GEO GSE110004 as given in the article, samples also under GSE107813, SRA SRP126328; Wu et al., *Mol Cell* 2018, doi:10.1016/j.molcel.2018.10.018, PMID 30576656) | NCBI "places no restrictions on the use or distribution of the data". Submitters may claim rights in data they submitted | [NCBI policies page](https://www.ncbi.nlm.nih.gov/home/about/policies/), checked. The [GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html) says the same and adds that NCBI cannot give unrestricted permission for use of the data; this was confirmed through ChatGPT, because the page could not be retrieved directly |
| Citing GEO data | GEO recommends citing the GEO database paper, the article that describes the data, and the accession number | [GEO page on citing and linking](https://www.ncbi.nlm.nih.gov/geo/info/linking.html), confirmed through ChatGPT |
| Reference FASTA and GTF (chromosome I of R64-1-1) | Described by nf-core as taken from the iGenomes R64-1-1 Ensembl files. The iGenomes pages state no licence or reuse terms. Ensembl states that it "imposes no restrictions on access to, or use of, the data provided", and that some data "may be subject to third-party constraints" | README of nf-core/test-datasets at the pinned commit. Illumina iGenomes page and the AWS-iGenomes README (no terms found in either). Ensembl legal disclaimer, release 116 |
| Saccharomyces Genome Database (SGD), the origin of the R64-1-1 yeast reference genome | SGD data are released under CC BY 4.0, according to the data availability statement of Engel et al., *GENETICS* 2025;229(3):iyae185, doi:10.1093/genetics/iyae185 | The statement was confirmed through ChatGPT. The article record was checked directly (Crossref, Europe PMC), but its full text could not be retrieved. **Whether these terms apply to every file as redistributed through iGenomes and nf-core was not established** |

## 5. Not checked

- Licence texts of the Python packages (only metadata was read).
- Libraries bundled with FastQC, with the RNA-SeQC binary, with the standalone CPython build and with kaleido.
- htslib and the OpenJDK distribution.
- Whether the terms of SGD or Ensembl carry over unchanged to the reference files as redistributed through iGenomes and nf-core/test-datasets. The iGenomes pages state no terms of their own.
- Whether running GPL-licensed tools from a workflow affects the licence of the workflow itself. The common understanding is that running separate, unmodified programs does not, but this is a legal question and was not reviewed by a lawyer.
