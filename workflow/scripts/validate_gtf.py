"""GTF を検証し、検証済みの GTF とレポートを出力する。

元の GTF は書き換えない。次の方針で別ファイルを作る。

  除外する行(レポートに 1 行ずつ記録する)
    - 染色体名が FASTA に無い行。どのツールもその位置にリードを置けないので使えない。

  エラーで止める問題(自動では直さない。直し方が一意に決まらないため)
    - 列数が 9 でない、座標が整数でない、start > end、座標が染色体の長さを超える
    - strand が + - . 以外、exon 行の strand が + - 以外
    - exon 行に gene_id または transcript_id が無い
    - 検証後に exon 行が 1 つも残らない

Snakemake の `script:` から呼ばれる(変数 `snakemake` が自動で用意される)。
"""

import re
from collections import Counter

ATTRIBUTE = re.compile(r'(\S+) "([^"]*)"')


def read_fasta_lengths(path):
    """FASTA を読み、{配列名: 長さ} を返す。"""
    lengths, name = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                lengths[name] = 0
            elif name is not None:
                lengths[name] += len(line.strip())
    return lengths


def main(gtf_in, fasta, gtf_out, report_path):
    contigs = read_fasta_lengths(fasta)
    kept, removed, errors = [], [], []
    features, genes, transcripts = Counter(), set(), set()
    n_data = 0

    with open(gtf_in) as fh:
        for lineno, line in enumerate(fh, start=1):
            if line.startswith("#") or not line.strip():
                kept.append(line)
                continue
            n_data += 1
            cols = line.rstrip("\n").split("\t")
            if len(cols) != 9:
                errors.append(f"{lineno} 行目: 列数が 9 ではありません({len(cols)} 列)")
                continue
            seqname, _source, feature, start, end, _score, strand, _frame, attr_text = cols
            attrs = dict(ATTRIBUTE.findall(attr_text))

            if seqname not in contigs:
                removed.append((lineno, seqname, feature, start, end, attrs.get("gene_id", ""), "contig_not_in_fasta"))
                continue
            if not (start.isdigit() and end.isdigit()):
                errors.append(f"{lineno} 行目: 座標が整数ではありません({start}, {end})")
                continue
            if not (1 <= int(start) <= int(end) <= contigs[seqname]):
                errors.append(f"{lineno} 行目: 座標が不正です({seqname}:{start}-{end}、染色体長 {contigs[seqname]})")
                continue
            if strand not in ("+", "-", "."):
                errors.append(f"{lineno} 行目: strand が不正です('{strand}')")
                continue
            if feature == "exon":
                if strand == ".":
                    errors.append(f"{lineno} 行目: exon 行の strand が '.' です")
                    continue
                if not attrs.get("gene_id") or not attrs.get("transcript_id"):
                    errors.append(f"{lineno} 行目: exon 行に gene_id または transcript_id がありません")
                    continue
                genes.add(attrs["gene_id"])
                transcripts.add(attrs["transcript_id"])

            features[feature] += 1
            kept.append(line)

    if features["exon"] == 0:
        errors.append("検証後に exon 行が 1 つも残りませんでした")

    reasons = Counter(r[-1] for r in removed)
    with open(report_path, "w") as out:
        out.write("# GTF validation report\n")
        out.write(f"input_gtf\t{gtf_in}\n")
        out.write(f"reference_fasta\t{fasta}\n")
        out.write(f"fasta_sequences\t{len(contigs)}\n")
        out.write(f"data_rows_in_input\t{n_data}\n")
        out.write(f"data_rows_kept\t{sum(features.values())}\n")
        out.write(f"data_rows_removed\t{len(removed)}\n")
        for reason, n in sorted(reasons.items()):
            out.write(f"removed:{reason}\t{n}\n")
        out.write(f"errors\t{len(errors)}\n")
        out.write(f"genes_with_exons\t{len(genes)}\n")
        out.write(f"transcripts_with_exons\t{len(transcripts)}\n")
        for feature, n in sorted(features.items()):
            out.write(f"rows_kept:{feature}\t{n}\n")
        out.write("\n# removed rows\n")
        out.write("line\tseqname\tfeature\tstart\tend\tgene_id\treason\n")
        for row in removed:
            out.write("\t".join(str(x) for x in row) + "\n")
        out.write("\n# errors\n")
        for message in errors:
            out.write(message + "\n")

    if errors:
        shown = "\n  ".join(errors[:10])
        raise SystemExit(
            f"GTF の検証で {len(errors)} 件のエラーが見つかりました(詳細: {report_path})\n  {shown}"
        )

    with open(gtf_out, "w") as out:
        out.writelines(kept)


main(
    gtf_in=snakemake.input.gtf,
    fasta=snakemake.input.fasta,
    gtf_out=snakemake.output.gtf,
    report_path=snakemake.output.report,
)
