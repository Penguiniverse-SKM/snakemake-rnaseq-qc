"""検証用: dry-run の出力から、シナリオごと・rule ごとの計画ジョブ数を 1 つの表にまとめる。

  python validation/summarize_dryruns.py

  入力:  validation/results/V1.dryrun.txt 〜 V5.dryrun.txt(Snakemake の --dry-run の出力)
  出力:  validation/results/job_counts.tsv(列: scenario, rule, planned_jobs)

dry-run の出力そのものには実行環境の絶対パスが含まれるので、git では追跡しない。
代わりに、そこから読み取ったジョブ数だけをこの表に残す。図(docs/figures/make_figures.py)は
この表を読む。標準ライブラリだけを使う。
"""

import csv
from pathlib import Path

RESULTS = Path(__file__).resolve().parent / "results"
SCENARIOS = ["V1", "V2", "V3", "V4", "V5"]


def planned_jobs(path):
    """dry-run の出力の Job stats から {rule: ジョブ数} を読む。実行するものが無ければ空。"""
    counts, inside = {}, False
    for line in path.read_text().splitlines():
        if line.startswith("Job stats:"):
            inside, counts = True, {}
            continue
        if inside:
            parts = line.split()
            if len(parts) == 2 and parts[1].isdigit():
                if parts[0] == "total":
                    if sum(counts.values()) != int(parts[1]):
                        raise SystemExit(f"{path.name}: rule ごとの合計が total と一致しません")
                    return counts
                counts[parts[0]] = int(parts[1])
    if inside:
        raise SystemExit(f"{path.name}: Job stats の total 行が見つかりません")
    return counts


def main():
    rows = []
    for scenario in SCENARIOS:
        text_path = RESULTS / f"{scenario}.dryrun.txt"
        counts = planned_jobs(text_path)
        if not counts and "Nothing to be done" not in text_path.read_text():
            raise SystemExit(f"{text_path.name}: Job stats も 'Nothing to be done' も見つかりません")
        rows += [(scenario, rule, n) for rule, n in sorted(counts.items())]
        print(f"{scenario}: {sum(counts.values())} jobs in {len(counts)} rules")
    out_path = RESULTS / "job_counts.tsv"
    with open(out_path, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["scenario", "rule", "planned_jobs"])
        writer.writerows(rows)
    print(f"{len(rows)} rows written to {out_path.relative_to(RESULTS.parent.parent)}")


if __name__ == "__main__":
    main()
