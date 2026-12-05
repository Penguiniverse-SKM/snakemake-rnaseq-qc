"""infer_experiment.py の結果を全サンプル分まとめ、config の strandedness と比べて記録する。

infer_experiment.py の出力(paired-end の例)
    This is PairEnd Data
    Fraction of reads failed to determine: 0.0325
    Fraction of reads explained by "1++,1--,2+-,2-+": 0.0105
    Fraction of reads explained by "1+-,1-+,2++,2--": 0.9570

記号の読み方: 「1+-」は「read1 が + 鎖にマップされ、その位置の遺伝子は - 鎖」。
  "1++,1--,2+-,2-+"  read1 が遺伝子と同じ向き   → forward(HISAT2 の FR、featureCounts の -s 1)
  "1+-,1-+,2++,2--"  read1 が遺伝子と逆の向き   → reverse(HISAT2 の RF、featureCounts の -s 2)
  single-end では "++,--" が forward、"+-,-+" が reverse。
  failed to determine は、向きの違う遺伝子が重なる領域などで判定できなかったリード。

判定の目安(記録用の慣習的なしきい値。config は変更しない)
  forward の割合が 0.8 以上                 → forward
  reverse の割合が 0.8 以上                 → reverse
  forward と reverse がどちらも 0.4〜0.6    → none(鎖を区別しないライブラリ)
  それ以外                                  → unclear

食い違いがあってもエラーにはしない。表の consistent 列に記録するだけにする。

Snakemake の `script:` から呼ばれる(変数 `snakemake` が自動で用意される)。
"""

import re

FORWARD_KEYS = ('"1++,1--,2+-,2-+"', '"++,--"')
REVERSE_KEYS = ('"1+-,1-+,2++,2--"', '"+-,-+"')


def parse_result(text):
    """infer_experiment.py の標準出力を読み、(layout, forward, reverse, undetermined) を返す。"""
    layout = "PairEnd" if "PairEnd" in text else "SingleEnd" if "SingleEnd" in text else "unknown"
    forward = reverse = undetermined = None
    for line in text.splitlines():
        if ":" not in line:
            continue
        label, value = line.rsplit(":", 1)
        if "failed to determine" in label:
            undetermined = float(value)
        elif any(key in label for key in FORWARD_KEYS):
            forward = float(value)
        elif any(key in label for key in REVERSE_KEYS):
            reverse = float(value)
    if None in (forward, reverse, undetermined):
        raise ValueError("infer_experiment.py の出力として読めませんでした")
    return layout, forward, reverse, undetermined


def infer(forward, reverse):
    if forward >= 0.8:
        return "forward"
    if reverse >= 0.8:
        return "reverse"
    if 0.4 <= forward <= 0.6 and 0.4 <= reverse <= 0.6:
        return "none"
    return "unclear"


def main(samples, txt_paths, sampled_paths, tsv_path, configured, sample_size, mapq):
    rows = []
    for sample, txt_path, sampled_path in zip(samples, txt_paths, sampled_paths):
        try:
            layout, forward, reverse, undetermined = parse_result(open(txt_path).read())
        except ValueError as error:
            raise SystemExit(f"{txt_path}: {error}")
        match = re.search(r"Total (\d+) usable reads were sampled", open(sampled_path).read())
        if not match:
            raise SystemExit(f"{sampled_path}: 使われたリード数を読めませんでした")
        inferred = infer(forward, reverse)
        rows.append([
            sample, layout, match.group(1), sample_size, mapq,
            f"{forward:.4f}", f"{reverse:.4f}", f"{undetermined:.4f}",
            inferred, configured, "yes" if inferred == configured else "NO",
        ])
    with open(tsv_path, "w") as out:
        out.write("\t".join([
            "sample", "layout", "reads_used", "sample_size_limit", "min_mapq",
            "fraction_forward", "fraction_reverse", "fraction_undetermined",
            "inferred", "configured", "consistent",
        ]) + "\n")
        for row in rows:
            out.write("\t".join(str(x) for x in row) + "\n")


if "snakemake" in globals():
    main(
        samples=list(snakemake.params.samples),
        txt_paths=list(snakemake.input.txt),
        sampled_paths=list(snakemake.input.sampled),
        tsv_path=snakemake.output.tsv,
        configured=snakemake.params.configured,
        sample_size=snakemake.params.sample_size,
        mapq=snakemake.params.mapq,
    )
