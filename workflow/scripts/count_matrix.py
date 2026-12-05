"""サンプルごとの featureCounts の結果を、1 つの raw count matrix にまとめる。

出力: 行 = 遺伝子(gene_id)、列 = サンプル。列の順番はサンプル表の順番。

まとめる前に次を検査し、1 つでも違反があればエラーで止める。
  - gene_id が空でない、同じファイル内で重複していない
  - カウントが 0 以上の整数である
  - 全サンプルで gene_id の集合と並び順が同じである

featureCounts の出力形式:
  1 行目   # で始まるコメント(実行したコマンド)
  2 行目   Geneid  Chr  Start  End  Strand  Length  <BAM のパス>
  3 行目〜 遺伝子ごとの値(最後の列がカウント)

Snakemake の `script:` から呼ばれる(変数 `snakemake` が自動で用意される)。
"""

import csv


def read_featurecounts(path):
    """featureCounts の出力 1 つを読み、(gene_id のリスト, カウントのリスト) を返す。"""
    gene_ids, counts, seen = [], [], set()
    with open(path, newline="") as fh:
        rows = csv.reader((line for line in fh if not line.startswith("#")), delimiter="\t")
        header = next(rows)
        if header[:6] != ["Geneid", "Chr", "Start", "End", "Strand", "Length"] or len(header) != 7:
            raise SystemExit(f"{path}: featureCounts の出力として想定外のヘッダーです: {header}")
        for row in rows:
            gene_id, value = row[0], row[6]
            if not gene_id:
                raise SystemExit(f"{path}: gene_id が空の行があります")
            if gene_id in seen:
                raise SystemExit(f"{path}: gene_id が重複しています: {gene_id}")
            if not value.isdigit():
                raise SystemExit(f"{path}: カウントが 0 以上の整数ではありません: {gene_id} = '{value}'")
            seen.add(gene_id)
            gene_ids.append(gene_id)
            counts.append(int(value))
    if not gene_ids:
        raise SystemExit(f"{path}: 遺伝子が 1 つもありません")
    return gene_ids, counts


def main(paths, samples, matrix_path, log_path):
    if len(paths) != len(samples):
        raise SystemExit(f"入力ファイル数({len(paths)})とサンプル数({len(samples)})が一致しません")

    reference_ids, columns = None, []
    for sample, path in zip(samples, paths):
        gene_ids, counts = read_featurecounts(path)
        if reference_ids is None:
            reference_ids = gene_ids
        elif gene_ids != reference_ids:
            detail = "集合が違います" if set(gene_ids) != set(reference_ids) else "並び順が違います"
            raise SystemExit(f"{path}: gene_id が最初のサンプルと一致しません({detail})")
        columns.append(counts)

    with open(matrix_path, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_id"] + list(samples))
        for i, gene_id in enumerate(reference_ids):
            writer.writerow([gene_id] + [column[i] for column in columns])

    with open(log_path, "w") as log:
        log.write(f"genes\t{len(reference_ids)}\n")
        log.write(f"samples\t{len(samples)}\n")
        log.write("sample\ttotal_count\tgenes_with_count_gt0\n")
        for sample, column in zip(samples, columns):
            log.write(f"{sample}\t{sum(column)}\t{sum(1 for c in column if c > 0)}\n")


main(
    paths=list(snakemake.input.counts),
    samples=list(snakemake.params.samples),
    matrix_path=snakemake.output.matrix,
    log_path=snakemake.log[0],
)
