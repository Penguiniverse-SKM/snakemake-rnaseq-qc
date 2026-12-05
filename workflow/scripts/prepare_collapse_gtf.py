"""GTEx の collapse_annotation.py が読める形に GTF を整える(前処理)。

GTEx のスクリプトは GENCODE 形式を前提にしていて、次の 2 つを要求する。
  1. gene 行、transcript 行、exon 行がそろっていること
  2. 行が gene → transcript → exon の順に並んでいること
     (exon 行は「直前に読んだ transcript 行」のものとして扱われる)

この前処理が行うこと
  - gene / transcript / exon 以外の行(CDS など)を落とす。GTEx のスクリプトは使わない行なので、
    結果は変わらない。
  - gene 行が無い遺伝子に gene 行を追加する。transcript 行が無い転写産物に transcript 行を追加する。
  - 行を gene → transcript → exon の順に並べ替える。

追加する行の作り方(推測はしない)
  - 座標: 子の行(gene なら transcript、transcript なら exon)の最小 start と最大 end。
    「gene は自分の転写産物をすべて含む範囲」という GTF の定義どおりの集計。
  - 属性: 子の行に書かれている値をそのまま写す。gene 行には、その遺伝子の全 transcript 行で
    値が一致している gene_ で始まる属性だけを写す。
  - gene_biotype(または gene_type)と transcript_biotype(または transcript_type)は
    GTEx のスクリプトが必須とする。どの行にも書かれていなければ、補わずにエラーにする。

入力の GTF は変更しない。結果は別ファイルに書く。

使い方
  Snakemake の `script:` から呼ばれる。関数 prepare() はテストから直接呼べる。
"""

import re
from collections import Counter

ATTRIBUTE = re.compile(r'(\S+) "([^"]*)"')
# exon 行から transcript 行を作るときに写さない属性(エクソン固有の情報)
EXON_ONLY = ("exon_id", "exon_number", "exon_version")


def parse_attributes(text):
    """属性の文字列を、順番を保った [(キー, 値), ...] にする。"""
    return ATTRIBUTE.findall(text)


def format_attributes(pairs):
    return " ".join(f'{key} "{value}";' for key, value in pairs)


def has_biotype(pairs, level):
    keys = {key for key, _ in pairs}
    return f"{level}_biotype" in keys or f"{level}_type" in keys


def prepare(lines):
    """GTF の行を整えて返す。戻り値: (出力する行のリスト, 集計の辞書)。異常があれば ValueError。"""
    genes = {}            # gene_id -> {"row": cols または None, "transcripts": {tid: {...}}}
    chrom_order = {}
    dropped = Counter()
    header = []

    for lineno, line in enumerate(lines, start=1):
        line = line.rstrip("\n")
        if not line.strip():
            continue
        if line.startswith("#"):
            header.append(line)
            continue
        cols = line.split("\t")
        if len(cols) != 9:
            raise ValueError(f"{lineno} 行目: 列数が 9 ではありません")
        feature = cols[2]
        if feature not in ("gene", "transcript", "exon"):
            dropped[feature] += 1
            continue
        attrs = dict(parse_attributes(cols[8]))
        gene_id = attrs.get("gene_id")
        if not gene_id:
            raise ValueError(f"{lineno} 行目: {feature} 行に gene_id がありません")
        chrom_order.setdefault(cols[0], len(chrom_order))
        gene = genes.setdefault(gene_id, {"row": None, "transcripts": {}})

        if feature == "gene":
            if gene["row"] is not None:
                raise ValueError(f"gene_id '{gene_id}' の gene 行が複数あります")
            gene["row"] = cols
            continue

        transcript_id = attrs.get("transcript_id")
        if not transcript_id:
            raise ValueError(f"{lineno} 行目: {feature} 行に transcript_id がありません")
        transcript = gene["transcripts"].setdefault(transcript_id, {"row": None, "exons": []})
        if feature == "transcript":
            if transcript["row"] is not None:
                raise ValueError(f"transcript_id '{transcript_id}' の transcript 行が複数あります")
            transcript["row"] = cols
        else:
            transcript["exons"].append(cols)

    stats = Counter()
    prepared = []         # (並べ替え用のキー, その遺伝子の行のリスト)

    for gene_id, gene in genes.items():
        transcript_blocks = []
        for transcript_id, transcript in gene["transcripts"].items():
            exons = sorted(transcript["exons"], key=lambda c: (int(c[3]), int(c[4])))
            if not exons:
                stats["transcripts_without_exons_dropped"] += 1
                continue
            if len({(c[0], c[6]) for c in exons}) != 1:
                raise ValueError(f"transcript_id '{transcript_id}' のエクソンが複数の染色体または両方の鎖にあります")

            if transcript["row"] is None:
                # exon 行から transcript 行を作る: 座標はエクソンの範囲、属性はエクソン固有のもの以外を写す
                first = exons[0]
                pairs = [(k, v) for k, v in parse_attributes(first[8]) if k not in EXON_ONLY]
                row = [first[0], first[1], "transcript", str(min(int(c[3]) for c in exons)),
                       str(max(int(c[4]) for c in exons)), ".", first[6], ".", format_attributes(pairs)]
                stats["transcript_rows_added"] += 1
            else:
                row = transcript["row"]
                stats["transcript_rows_existing"] += 1
            if (row[0], row[6]) != (exons[0][0], exons[0][6]):
                raise ValueError(f"transcript_id '{transcript_id}' の transcript 行とエクソンで染色体または鎖が違います")
            if not has_biotype(parse_attributes(row[8]), "transcript"):
                raise ValueError(
                    f"transcript_id '{transcript_id}' に transcript_biotype(または transcript_type)がありません。"
                    "推測では補いません"
                )
            transcript_blocks.append((row, exons))
            stats["exon_rows"] += len(exons)

        if not transcript_blocks:
            stats["genes_without_exons_dropped"] += 1
            continue
        if len({(row[0], row[6]) for row, _ in transcript_blocks}) != 1:
            raise ValueError(f"gene_id '{gene_id}' の転写産物が複数の染色体または両方の鎖にあります")

        if gene["row"] is None:
            # transcript 行から gene 行を作る: 座標は全転写産物を含む範囲、
            # 属性は全 transcript 行で値が一致している gene_ で始まるものだけを写す
            first_row = transcript_blocks[0][0]
            all_attrs = [dict(parse_attributes(row[8])) for row, _ in transcript_blocks]
            pairs = [
                (k, v) for k, v in parse_attributes(first_row[8])
                if k.startswith("gene_") and all(a.get(k) == v for a in all_attrs)
            ]
            gene_row = [first_row[0], first_row[1], "gene",
                        str(min(int(row[3]) for row, _ in transcript_blocks)),
                        str(max(int(row[4]) for row, _ in transcript_blocks)),
                        ".", first_row[6], ".", format_attributes(pairs)]
            stats["gene_rows_added"] += 1
        else:
            gene_row = gene["row"]
            stats["gene_rows_existing"] += 1
        if (gene_row[0], gene_row[6]) != (transcript_blocks[0][0][0], transcript_blocks[0][0][6]):
            raise ValueError(f"gene_id '{gene_id}' の gene 行と転写産物で染色体または鎖が違います")
        if not has_biotype(parse_attributes(gene_row[8]), "gene"):
            raise ValueError(
                f"gene_id '{gene_id}' に gene_biotype(または gene_type)がありません。推測では補いません"
            )

        rows = [gene_row]
        for row, exons in sorted(transcript_blocks, key=lambda b: (int(b[0][3]), int(b[0][4]), b[0][8])):
            rows.append(row)
            rows.extend(exons)
        key = (chrom_order[gene_row[0]], int(gene_row[3]), int(gene_row[4]), gene_id)
        prepared.append((key, rows))
        stats["genes"] += 1
        stats["transcripts"] += len(transcript_blocks)
        if len(transcript_blocks) > 1:
            stats["genes_with_multiple_transcripts"] += 1

    if not prepared:
        raise ValueError("exon 行を持つ遺伝子が 1 つもありません")

    out = list(header)
    for _key, rows in sorted(prepared, key=lambda item: item[0]):
        out.extend("\t".join(cols) for cols in rows)
    for feature, n in dropped.items():
        stats[f"rows_dropped:{feature}"] = n
    return out, dict(stats)


REPORT_KEYS = [
    "genes", "gene_rows_existing", "gene_rows_added",
    "transcripts", "transcript_rows_existing", "transcript_rows_added",
    "genes_with_multiple_transcripts", "exon_rows",
    "genes_without_exons_dropped", "transcripts_without_exons_dropped",
]


def main(gtf_in, gtf_out, report_path):
    with open(gtf_in) as fh:
        try:
            lines, stats = prepare(fh)
        except ValueError as error:
            raise SystemExit(f"{gtf_in}: {error}")
    with open(gtf_out, "w") as out:
        out.write("\n".join(lines) + "\n")
    with open(report_path, "w") as report:
        report.write("# GTF preparation for collapse_annotation.py\n")
        report.write(f"input_gtf\t{gtf_in}\n")
        for key in REPORT_KEYS:
            report.write(f"{key}\t{stats.get(key, 0)}\n")
        for key in sorted(k for k in stats if k.startswith("rows_dropped:")):
            report.write(f"{key}\t{stats[key]}\n")


if "snakemake" in globals():
    main(snakemake.input.gtf, snakemake.output.gtf, snakemake.output.report)
