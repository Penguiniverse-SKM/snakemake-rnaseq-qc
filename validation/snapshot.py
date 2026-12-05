"""検証用: 出力ファイルの状態を記録し、2 つの時点を比べる。

  記録:  python snapshot.py take <出力.tsv> <フォルダ>...
         各ファイルの相対パス、サイズ、更新時刻、SHA-256 を書き出す。

  比較:  python snapshot.py compare <前.tsv> <後.tsv> <サンプル名,...> [<詳細の出力.tsv>]
         ファイルごとに次のどれかに分類し、サンプル別に集計する。
           unchanged   内容も更新時刻も同じ(ジョブは動いていない)
           rewritten   内容は同じだが更新時刻が新しい(ジョブは動いたが、結果は同じ)
           changed     内容が違う
           added       新しくできた
           removed     無くなった
         ファイルがどのサンプルのものかは、ファイル名が「サンプル名.」か「サンプル名_」で
         始まるかで判定する。どのサンプルにも属さないものは、参照ファイル(reference)か
         全サンプルの集約(aggregate)に分ける。

標準ライブラリだけを使う。
"""

import csv
import hashlib
import os
import sys
from collections import Counter, defaultdict


def take(out_path, roots):
    rows = []
    for root in roots:
        for folder, _dirs, files in os.walk(root):
            for name in files:
                path = os.path.join(folder, name)
                with open(path, "rb") as fh:
                    digest = hashlib.sha256(fh.read()).hexdigest()
                stat = os.stat(path)
                rows.append((path, stat.st_size, stat.st_mtime_ns, digest))
    rows.sort()
    with open(out_path, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["path", "bytes", "mtime_ns", "sha256"])
        writer.writerows(rows)
    print(f"{len(rows)} files recorded in {out_path}")


def load(path):
    with open(path, newline="") as fh:
        return {row["path"]: row for row in csv.DictReader(fh, delimiter="\t")}


def owner(path, samples):
    """ファイルが属するもの: サンプル名、reference、aggregate のどれか。"""
    name = os.path.basename(path)
    # 長い名前から調べる(WT_REP1 と WT_REP10 のような前方一致の取り違えを防ぐ)
    for sample in sorted(samples, key=len, reverse=True):
        if name.startswith(sample + ".") or name.startswith(sample + "_"):
            return sample
    return "reference" if path.startswith("resources/") or "/reference/" in path else "aggregate"


def compare(before_path, after_path, samples, detail_path=None):
    before, after = load(before_path), load(after_path)
    table = defaultdict(Counter)
    details = []
    for path in sorted(set(before) | set(after)):
        if path not in before:
            status = "added"
        elif path not in after:
            status = "removed"
        elif before[path]["sha256"] != after[path]["sha256"]:
            status = "changed"
        elif before[path]["mtime_ns"] != after[path]["mtime_ns"]:
            status = "rewritten"
        else:
            status = "unchanged"
        who = owner(path, samples)
        table[who][status] += 1
        details.append((who, status, path))
    columns = ["unchanged", "rewritten", "changed", "added", "removed"]
    print("%-20s" % "group" + "".join("%-11s" % c for c in columns))
    for who in list(samples) + ["reference", "aggregate"]:
        if who in table:
            print("%-20s" % who + "".join("%-11d" % table[who][c] for c in columns))
    if detail_path:
        with open(detail_path, "w", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(["group", "status", "path"])
            writer.writerows(details)


if __name__ == "__main__":
    if len(sys.argv) >= 4 and sys.argv[1] == "take":
        take(sys.argv[2], sys.argv[3:])
    elif len(sys.argv) >= 5 and sys.argv[1] == "compare":
        compare(sys.argv[2], sys.argv[3], sys.argv[4].split(","), sys.argv[5] if len(sys.argv) > 5 else None)
    else:
        raise SystemExit(__doc__)
