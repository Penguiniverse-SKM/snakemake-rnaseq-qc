# gtex-pipeline: collapse_annotation.py

The files in this folder come from an external project and are kept here without modification.

| Item | Value |
|---|---|
| Project | broadinstitute/gtex-pipeline |
| File | `gene_model/collapse_annotation.py` |
| Commit | `3218db7cba2980ffdf3bca2decddfcae0b2835fe` (2024-01-07) |
| Source URL | https://raw.githubusercontent.com/broadinstitute/gtex-pipeline/3218db7cba2980ffdf3bca2decddfcae0b2835fe/gene_model/collapse_annotation.py |
| SHA-256 | `a543e9084d95e58d56813263484a01c9708253da998811069ccea9acd14d58b5` |
| Licence | BSD-3-Clause (`LICENSE.txt`, taken from the root of the repository at the same commit) |
| Retrieved | 2026-12-04 |
| Required packages | numpy, pandas, bx-python (installed in `.venv-qc`) |

## What the script does at this commit (from reading the source)

1. For each gene, it takes the union of the exons of all transcripts, except for these transcripts:
   - transcripts listed in the file given with `--transcript_blacklist` (this workflow gives no list)
   - transcripts whose `transcript_type` is `retained_intron`
   - transcripts whose `tag` attribute contains `retained_intron` or `readthrough_transcript`
2. Unless `--collapse_only` is given, regions where genes overlap are removed from every gene involved.
   With `--stranded`, only overlaps between genes on the same strand are considered.
3. After step 2, a gene whose remaining regions are all 1 base long is not written. A gene with no remaining region is not written either.
4. The output has a gene row, a transcript row and exon rows for each gene. If there is no transcript_id, the gene_id is used.
5. The script does not report what it removed. This workflow compares the files before and after with a separate script and records the difference.

The input must contain gene rows and transcript rows, ordered as gene, transcript, exon.
