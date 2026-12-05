"""RNA-SeQC 2 の結果を検査し、評価対象の遺伝子数と解釈上の注意事項を別ファイルに記録する。

RNA-SeQC が出力した metrics.tsv は書き換えない。このスクリプトは 2 つのファイルを作る。

  1. 評価範囲の表(TSV)
     サンプルごとに、カバレッジや 3' bias が何個の遺伝子に基づくか、重複・rRNA・キメラと
     判定されたリード数などをまとめる。
  2. 解釈上の注意事項(Markdown)
     「0 や 1 と出ているが、測定できていないだけ」の指標を、実際のデータに照らして書く。
     この文書は MultiQC のレポートにも載るので、本文は英語で書く。

検査の内容(違反があればエラーで止める)
  - 全サンプルで指標の名前がそろっていること、値が数値であること
  - 割合(Rate)が 0〜1 の範囲にあること
  - NaN は、計算できない理由を説明できるものだけを許す(下の explain_nan を参照)。
    説明できない NaN があればエラーにする。

Snakemake の `script:` から呼ばれる(変数 `snakemake` が自動で用意される)。
"""

import csv
import math
import re
from collections import Counter

BIAS_METRICS = ("Mean 3' bias", "Median 3' bias", "3' bias Std", "3' bias MAD_Std",
                "3' Bias, 25th Percentile", "3' Bias, 75th Percentile")
COVERAGE_METRICS = ("Median of Avg Transcript Coverage", "Median of Transcript Coverage Std",
                    "Median of Transcript Coverage CV", "Median Exon CV", "Exon CV MAD")


def read_metrics(path):
    with open(path, newline="") as fh:
        rows = [row for row in csv.reader(fh, delimiter="\t")]
    if any(len(row) != 2 for row in rows):
        raise SystemExit(f"{path}: 2 列でない行があります")
    return dict(rows)


def number(value):
    """文字列を数値にする。数値でなければ None。"""
    try:
        return float(value)
    except ValueError:
        return None


def explain_nan(name, metrics, genes_with_coverage):
    """NaN になった指標について、計算できない理由を返す。説明できなければ None。"""
    count = lambda key: number(metrics.get(key, "nan")) or 0
    if name.startswith("High Quality ") and count("High Quality Reads") == 0:
        return "0 reads were classified as high quality; the MAPQ threshold may not match the aligner"
    if name in COVERAGE_METRICS and genes_with_coverage == 0:
        return "0 genes for which coverage could be computed"
    if name in BIAS_METRICS and count("Genes used in 3' bias") == 0:
        return "0 genes usable for the 3' bias calculation"
    if "Globin" in name and count("Non-Globin Reads") == 0:
        return "0 reads to compute it from"
    if name.startswith("End 1") and count("End 1 Mapped Reads") == 0:
        return "0 mapped reads for End 1"
    if name.startswith("End 2") and count("End 2 Mapped Reads") == 0:
        return "0 mapped reads for End 2"
    return None


def read_gene_lengths(gtf_path):
    """Collapsed GTF から、遺伝子ごとのエクソン長の合計と、rRNA に分類される遺伝子の数を返す。"""
    lengths, rrna = Counter(), set()
    with open(gtf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            gene_id = re.search(r'gene_id "([^"]+)"', cols[8]).group(1)
            if cols[2] == "exon":
                lengths[gene_id] += int(cols[4]) - int(cols[3]) + 1
            ttype = re.search(r'transcript_type "([^"]+)"', cols[8])
            if ttype and "rRNA" in ttype.group(1):      # RNA-SeQC と同じ判定(transcript_type に rRNA を含む)
                rrna.add(gene_id)
    return lengths, rrna


def main(samples, metrics_paths, coverage_paths, gtf_path, scope_path, notes_path, settings, options, strandedness):
    lengths, rrna_genes = read_gene_lengths(gtf_path)
    n_genes = len(lengths)
    n_cov_eligible = sum(1 for v in lengths.values() if v > 2 * settings["coverage_mask"])
    n_bias_eligible = sum(1 for v in lengths.values() if v >= settings["gene_length"])

    rows, problems, nan_notes, names = [], [], [], None
    for sample, metrics_path, coverage_path in zip(samples, metrics_paths, coverage_paths):
        metrics = read_metrics(metrics_path)
        if names is None:
            names = list(metrics)
        elif list(metrics) != names:
            problems.append(f"{sample}: the metric names do not match those of the first sample")
        if metrics.get("Sample") != sample:
            problems.append(f"{sample}: the Sample field is '{metrics.get('Sample')}'")

        with open(coverage_path, newline="") as fh:
            coverage = list(csv.reader(fh, delimiter="\t"))[1:]
        genes_with_coverage = sum(1 for r in coverage if (number(r[1]) or 0) > 0)

        nan_here = []
        for name, value in metrics.items():
            if name == "Sample":
                continue
            x = number(value)
            if x is None:
                problems.append(f"{sample}: '{name}' is not a number ('{value}')")
            elif math.isnan(x) or math.isinf(x):
                reason = explain_nan(name, metrics, genes_with_coverage)
                if reason is None:
                    problems.append(f"{sample}: '{name}' is {value} and the reason cannot be explained")
                else:
                    nan_here.append(name)
                    nan_notes.append(f"{sample}: {name} = {value} ({reason})")
            elif "Rate" in name and not 0 <= x <= 1:
                problems.append(f"{sample}: '{name}' is outside the range 0 to 1 ({value})")

        def integer(key):
            # 数値でない値は上の検査で問題として記録済み。ここでは表を作れるように NA にしておく
            x = number(metrics.get(key, ""))
            return int(x) if x is not None and not math.isnan(x) else "NA"

        rows.append({
            "sample": sample,
            "genes_in_annotation": n_genes,
            "genes_longer_than_2x_coverage_mask": n_cov_eligible,
            "genes_with_coverage": genes_with_coverage,
            "genes_at_least_gene_length": n_bias_eligible,
            "genes_used_in_3prime_bias": integer("Genes used in 3' bias"),
            "genes_detected": integer("Genes Detected"),
            "mapped_reads": integer("Mapped Reads"),
            "high_quality_reads": integer("High Quality Reads"),
            "duplicate_flagged_reads": integer("Duplicate Reads"),
            "rrna_reads": integer("rRNA Reads"),
            "chimeric_reads": integer("Chimeric Reads"),
            "intronic_reads": integer("Intronic Reads"),
            "nan_metrics": ",".join(nan_here) or "none",
        })

    columns = list(rows[0])
    with open(scope_path, "w") as out:
        out.write("\t".join(columns) + "\n")
        for row in rows:
            out.write("\t".join(str(row[c]) for c in columns) + "\n")

    def span(key):
        values = [row[key] for row in rows if row[key] != "NA"]
        if not values:
            return "NA"
        return str(values[0]) if len(set(values)) == 1 else f"{min(values)} to {max(values)}"

    no_duplicates_flagged = all(row["duplicate_flagged_reads"] in (0, "NA") for row in rows)
    stranded = strandedness != "none"

    lines = [
        "# Notes on reading the RNA-SeQC 2 results",
        "",
        "This document is generated automatically by the workflow. The `*.metrics.tsv` files written by RNA-SeQC are not modified.",
        "The RNA-SeQC metrics are supporting QC information, and its per-gene counts (`*.gct`) are for reference only.",
        "The expression count matrix is the one built from the featureCounts results.",
        "",
        "## Parameters used",
        "",
        f"- Options common to all samples: `{options}`",
        f"- Strandedness setting (config): `{strandedness}`",
        f"- `--mapping-quality {settings['mapping_quality']}`: set to the MAPQ that the aligner gives to uniquely mapped reads. "
        "HISAT2 uses 60. The RNA-SeQC default of 255 is meant for STAR; with a HISAT2 BAM file it leaves 0 high quality reads.",
        f"- `--offset {settings['offset']}` and `--gene-length {settings['gene_length']}`: "
        "in RNA-SeQC 2.4.2, the defaults stated in the help text and in the official metric definitions (Metrics.md) (offset 150, gene-length 600) "
        "differ from what actually happens when the options are omitted (offset 0 and gene-length 200 in the source code). "
        "This workflow always passes the values explicitly, so the metrics were computed with the values written above. "
        "Keep this difference in mind when comparing 3' bias with analyses that were run without these options.",
        "",
        "## Metrics that are not measured, or are fixed by definition",
        "",
        "The values below do not indicate good quality.",
        "",
    ]
    if no_duplicates_flagged:
        lines += [
            "- **Duplicate Rate of Mapped = 0, Unique Rate of Mapped = 1, Estimated Library Complexity = 0**: "
            "no read in the BAM files carries the duplicate flag. This is because the workflow does not perform duplicate marking; "
            "it does not mean that there are no duplicates. Library complexity was not estimated.",
        ]
    else:
        lines += [
            "- **Duplicate Rate**: the value simply counts the duplicate flags present in the BAM files. "
            "The workflow itself does not perform duplicate marking.",
        ]
    if not rrna_genes:
        lines += [
            "- **rRNA Rate = 0**: RNA-SeQC counts reads that overlap genes whose transcript_type contains rRNA. "
            f"The annotation used ({n_genes} genes) has no such gene, so the rate was not measured. "
            "It does not mean that there is no rRNA contamination.",
        ]
    else:
        lines += [f"- **rRNA Rate**: based on the rRNA genes in the annotation (number of such genes: {len(rrna_genes)})."]
    if stranded:
        lines += [
            "- **End 1 / End 2 Sense Rate are 0 and 1**: when `--stranded` is given, RNA-SeQC looks only at genes in the specified orientation, "
            "so these values follow from the definition. They are not a measurement of strandedness. "
            "For the measured value, see the RSeQC infer_experiment result.",
        ]
    lines += [
        "- **Chimeric Reads / Chimeric Alignment Rate**: RNA-SeQC identifies chimeras from a tag written by STAR (mC), "
        "or from pairs mapped to different chromosomes or to distant positions. HISAT2 does not write this tag. "
        f"Chimeric Reads across all samples: {span('chimeric_reads')}. With few reference sequences, a value of 0 carries no information.",
        f"- **Intronic Rate**: the number of reads classified as intronic is {span('intronic_reads')}. "
        "For organisms or annotations with very few introns, a small value is normal and is not an indicator of quality.",
        "",
        "## Number of genes behind the coverage and 3' bias metrics",
        "",
        f"- Genes in the annotation: {n_genes}",
        f"- Coverage (Median of Avg Transcript Coverage, Median Exon CV and others): computed after excluding {settings['coverage_mask']} bp at each end of every gene. "
        f"Genes with an exon length above {2 * settings['coverage_mask']} bp: {n_cov_eligible}. "
        f"Genes whose coverage was actually not 0: {span('genes_with_coverage')} per sample.",
        f"- 3' bias: genes with an exon length of at least {settings['gene_length']} bp: {n_bias_eligible}. "
        f"Genes actually used in the calculation: {span('genes_used_in_3prime_bias')} per sample.",
        "- When the number of genes is small, these metrics are dominated by a few genes. The numbers for each sample are in "
        "`rnaseqc_evaluation_scope.tsv`.",
        "",
        "## Metrics that are NaN",
        "",
    ]
    lines += [f"- {note}" for note in nan_notes] or ["- None"]
    lines += ["", "## Problems found by the checks", ""]
    lines += [f"- {p}" for p in problems] or ["- None"]

    with open(notes_path, "w") as out:
        out.write("\n".join(lines) + "\n")

    if problems:
        shown = "\n  ".join(problems[:10])
        raise SystemExit(f"RNA-SeQC の結果の検査で {len(problems)} 件の問題が見つかりました(詳細: {notes_path})\n  {shown}")


if "snakemake" in globals():
    main(
        samples=list(snakemake.params.samples),
        metrics_paths=list(snakemake.input.metrics),
        coverage_paths=list(snakemake.input.coverage),
        gtf_path=snakemake.input.gtf,
        scope_path=snakemake.output.scope,
        notes_path=snakemake.output.notes,
        settings=dict(snakemake.params.settings),
        options=snakemake.params.options,
        strandedness=snakemake.params.strandedness,
    )
