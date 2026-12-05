"""GTF を BED12(転写産物ごとに 1 行)に変換する。RSeQC の入力に使う。

座標系の違い
  GTF    1 始まりで、終点を含む。     101-200 は 100 塩基
  BED    0 始まりで、終点を含まない。 100-200 が同じ 100 塩基
  したがって  chromStart = GTF の start - 1、chromEnd = GTF の end(数字は同じ)

BED12 の 12 列
  1 chrom        染色体名
  2 chromStart   転写産物の開始(0 始まり)
  3 chromEnd     転写産物の終了(この位置は含まない)
  4 name         transcript_id
  5 score        0(使わない)
  6 strand       + または -
  7 thickStart   CDS の開始。CDS の情報が無ければ chromEnd
  8 thickEnd     CDS の終了。CDS の情報が無ければ chromEnd
  9 itemRgb      0(使わない)
  10 blockCount  エクソン数
  11 blockSizes  各エクソンの長さ(カンマ区切り)
  12 blockStarts 各エクソンの開始位置。chromStart からの相対位置(カンマ区切り)

方針
  - exon 行を transcript_id ごとにまとめる(gene_id ではない)。1 遺伝子に複数の転写産物が
    あれば、その数だけ行ができる。
  - ブロックは、鎖によらず座標の小さい順に並べる(BED の決まり)。
  - CDS の範囲(thickStart / thickEnd)は CDS 行から決め、stop_codon 行があればそこまで広げる
    (GTF の CDS は終止コドンを含まず、BED の慣習では含むため)。
    CDS 行が 1 つも無い転写産物は、stop_codon 行だけがあっても推測せず、長さ 0 にする。
  - 1 つの転写産物のエクソンが、複数の染色体・両方の鎖にまたがる、または互いに重なる場合は、
    アノテーションの異常としてエラーにする(自動では直さない)。
  - 出力の順番: 染色体は入力に最初に出てきた順、その中は開始位置・終了位置・名前の順。

使い方
  Snakemake の `script:` から呼ばれる。単独でも実行できる:
      python gtf_to_bed12.py input.gtf output.bed12
"""

import re
import sys

ATTRIBUTE = re.compile(r'(\S+) "([^"]*)"')


def convert(lines):
    """GTF の行(文字列の並び)を BED12 のレコードのリストに変換する。

    戻り値: (records, stats)
      records  12 個の値を持つリストのリスト
      stats    件数などの辞書
    異常があれば ValueError を出す。
    """
    transcripts = {}      # transcript_id -> {"gene", "chrom", "strand", "exons", "cds", "stop"}
    chrom_order = {}      # 染色体名 -> 入力に最初に出てきた順番

    for lineno, line in enumerate(lines, start=1):
        line = line.rstrip("\n")
        if not line.strip() or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) != 9:
            raise ValueError(f"{lineno} 行目: 列数が 9 ではありません")
        chrom, _source, feature, start, end, _score, strand, _frame, attr_text = cols
        if feature not in ("exon", "CDS", "stop_codon"):
            continue
        attrs = dict(ATTRIBUTE.findall(attr_text))
        transcript_id = attrs.get("transcript_id")
        if not transcript_id:
            raise ValueError(f"{lineno} 行目: {feature} 行に transcript_id がありません")
        if strand not in ("+", "-"):
            raise ValueError(f"{lineno} 行目: strand が + でも - でもありません('{strand}')")
        start, end = int(start), int(end)
        if not 1 <= start <= end:
            raise ValueError(f"{lineno} 行目: 座標が不正です({start}-{end})")

        chrom_order.setdefault(chrom, len(chrom_order))
        t = transcripts.setdefault(
            transcript_id,
            {"gene": attrs.get("gene_id"), "chrom": chrom, "strand": strand, "exons": [], "cds": [], "stop": []},
        )
        if t["gene"] != attrs.get("gene_id"):
            raise ValueError(f"transcript_id '{transcript_id}' が複数の gene_id に属しています")
        if t["chrom"] != chrom:
            raise ValueError(f"transcript_id '{transcript_id}' が複数の染色体にまたがっています")
        if t["strand"] != strand:
            raise ValueError(f"transcript_id '{transcript_id}' が両方の鎖にまたがっています")
        # GTF(1 始まり・終点を含む)から BED(0 始まり・終点を含まない)へ
        key = {"exon": "exons", "CDS": "cds", "stop_codon": "stop"}[feature]
        t[key].append((start - 1, end))

    records, skipped_no_exon = [], 0
    for transcript_id, t in transcripts.items():
        exons = sorted(set(t["exons"]))
        if not exons:
            skipped_no_exon += 1      # CDS 行だけあって exon 行が無い転写産物
            continue
        for (_s1, e1), (s2, _e2) in zip(exons, exons[1:]):
            if s2 < e1:
                raise ValueError(f"transcript_id '{transcript_id}' のエクソンが互いに重なっています")
        chrom_start, chrom_end = exons[0][0], exons[-1][1]
        if t["cds"]:
            coding = t["cds"] + t["stop"]
            thick_start = max(chrom_start, min(s for s, _ in coding))
            thick_end = min(chrom_end, max(e for _, e in coding))
        else:
            thick_start = thick_end = chrom_end
        records.append([
            t["chrom"], chrom_start, chrom_end, transcript_id, 0, t["strand"],
            thick_start, thick_end, 0, len(exons),
            "".join(f"{e - s}," for s, e in exons),
            "".join(f"{s - chrom_start}," for s, _ in exons),
        ])

    records.sort(key=lambda r: (chrom_order[r[0]], r[1], r[2], r[3]))
    stats = {
        "transcripts_written": len(records),
        "transcripts_multi_exon": sum(1 for r in records if r[9] > 1),
        "transcripts_minus_strand": sum(1 for r in records if r[5] == "-"),
        "transcripts_with_cds": sum(1 for r in records if r[6] != r[7]),
        "transcripts_stop_codon_without_cds": sum(1 for t in transcripts.values() if t["exons"] and t["stop"] and not t["cds"]),
        "transcripts_skipped_no_exon": skipped_no_exon,
        "blocks_total": sum(r[9] for r in records),
        "block_bases_total": sum(int(x) for r in records for x in r[10].rstrip(",").split(",")),
    }
    return records, stats


def main(gtf_path, bed_path, log_path=None):
    with open(gtf_path) as fh:
        try:
            records, stats = convert(fh)
        except ValueError as error:
            raise SystemExit(f"{gtf_path}: {error}")
    if not records:
        raise SystemExit(f"{gtf_path}: exon 行を持つ転写産物が 1 つもありません")
    with open(bed_path, "w") as out:
        for record in records:
            out.write("\t".join(str(x) for x in record) + "\n")
    summary = "".join(f"{key}\t{value}\n" for key, value in stats.items())
    if log_path:
        with open(log_path, "w") as log:
            log.write(summary)
    else:
        sys.stderr.write(summary)


if "snakemake" in globals():
    main(snakemake.input.gtf, snakemake.output.bed, snakemake.log[0])
elif __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: gtf_to_bed12.py input.gtf output.bed12")
    main(sys.argv[1], sys.argv[2])
