"""MultiQC のレポートを検査する。

MultiQC は入力から自動で情報を拾うので、「意図したファイルだけが、意図した名前で入ったか」を
実行後に確かめる。確かめる内容は次のとおり。違反があればエラーで止める。

  1. モジュールごとのサンプル名(multiqc_sources.txt)
     - サンプル表の名前と完全に一致するか(不足、余分、重複が無いか)
     - FastQC だけはファイル単位なので「サンプル名_R1」「サンプル名_R2」
  2. 読み込まれたファイル
     - MultiQC が使ったファイルが、すべて --file-list に書いたものか(無関係なファイルの混入が無いか)
     - --file-list に書いた QC ファイルが、すべて使われたか
  3. General Statistics の表
     - サンプルごとにまとめた行が、サンプル表と一致するか
     - FastQC の R1 / R2 の行が、各サンプルの下に 2 つずつあるか
  4. 追加の節(custom content)の表が、サンプル数どおりの行を持つか
  5. HTML レポート
     - 各ツールの節と、追加の節が存在するか
     - 冒頭の注記と、RNA-SeQC の注意事項の文面が入っているか
     - 実行環境の絶対パスが入っていないか

エラーにはしないが記録するもの
  - HTML が参照する外部の画像・スクリプトなどの数(オフラインで見たときに表示されない要素)

Snakemake の `script:` から呼ばれる(変数 `snakemake` が自動で用意される)。
"""

import csv
import os
import re
from collections import Counter, defaultdict


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main(report_path, data_dir, file_list_path, check_path, samples, reads, project_root, comment):
    results = []      # (検査の名前, 期待, 実際, OK / FAIL / INFO)

    def record(name, expected, observed, ok=None):
        status = "INFO" if ok is None else ("OK" if ok else "FAIL")
        results.append((name, str(expected), str(observed), status))

    sample_set = set(samples)
    fastqc_set = {f"{s}_{r}" for s in samples for r in reads}
    expected_names = {
        ("FastQC", "all_sections"): fastqc_set,
        ("HISAT2", "all_sections"): sample_set,
        ("featureCounts", "all_sections"): sample_set,
        ("RSeQC", "gene_body_coverage"): sample_set,
        ("RSeQC", "infer_experiment"): sample_set,
        ("RNA-SeQC", "v2"): sample_set,
    }

    # --- 1. モジュールごとのサンプル名 ---------------------------------------
    sources = read_tsv(os.path.join(data_dir, "multiqc_sources.txt"))
    found = defaultdict(list)
    for row in sources:
        found[(row["Module"], row["Section"])].append(row["Sample Name"])
    for key, expected in expected_names.items():
        names = found.get(key, [])
        duplicated = sorted(n for n, c in Counter(names).items() if c > 1)
        missing, extra = sorted(expected - set(names)), sorted(set(names) - expected)
        detail = f"{len(names)} names; missing {missing or 'none'}; extra {extra or 'none'}; duplicated {duplicated or 'none'}"
        record(f"sample names: {key[0]} / {key[1]}", f"{len(expected)} names matching the sample table", detail,
               not (missing or extra or duplicated))
    unexpected = sorted(set(found) - set(expected_names))
    record("modules and sections found", sorted(expected_names), unexpected and f"unexpected: {unexpected}" or "exactly the expected ones",
           not unexpected)

    # --- 2. 読み込まれたファイル ---------------------------------------------
    listed = [os.path.abspath(line.strip()) for line in open(file_list_path) if line.strip()]
    listed_qc = {p for p in listed if not os.path.basename(p).split(".")[0].endswith("_mqc")}
    used = {os.path.abspath(row["Source"]) for row in sources}
    record("files used but not in the file list", 0, len(used - set(listed)), not (used - set(listed)))
    record("QC files in the file list but not used", 0, len(listed_qc - used), not (listed_qc - used))
    record("QC files in the file list", len(listed_qc), len(listed_qc))

    # --- 3. General Statistics ------------------------------------------------
    stats_rows = [row[0] for row in csv.reader(open(os.path.join(data_dir, "multiqc_general_stats.txt")), delimiter="\t")][1:]
    group_rows = {n for n in stats_rows if n in sample_set}
    member_expected = {f"{s} {r}" for s in samples for r in reads}
    other_rows = sorted(set(stats_rows) - sample_set - member_expected)
    record("general statistics: one row per sample", len(samples), len(group_rows), group_rows == sample_set)
    record("general statistics: FastQC R1/R2 rows kept under each sample", len(member_expected),
           len(set(stats_rows) & member_expected), member_expected <= set(stats_rows))
    record("general statistics: rows with other names", "none", other_rows or "none", not other_rows)

    # --- 4. 追加の節の表 -------------------------------------------------------
    for table in ("multiqc_infer_experiment_summary_table.txt", "multiqc_rnaseqc_evaluation_scope_table.txt"):
        path = os.path.join(data_dir, table)
        names = {row["Sample"] for row in read_tsv(path)} if os.path.exists(path) else set()
        record(f"custom table: {table}", len(samples), len(names), names == sample_set)

    # --- 5. HTML ---------------------------------------------------------------
    html = open(report_path, encoding="utf-8").read()
    for section in ("fastqc", "hisat2", "featurecounts", "rseqc", "rna_seqc", "custom_content"):
        record(f"report section: {section}", "present", "present" if re.search(rf'<h2[^>]*id="{section}"', html) else "absent",
               bool(re.search(rf'<h2[^>]*id="{section}"', html)))
    for section in ("infer_experiment_summary", "rnaseqc_evaluation_scope", "rnaseqc_notes"):
        ok = f'id="{section}"' in html
        record(f"custom section: {section}", "present", "present" if ok else "absent", ok)
    for label, phrase in (("opening comment", comment[:60]), ("RNA-SeQC notes text", "duplicate marking")):
        record(f"text in report: {label}", "present", "present" if phrase in html else "absent", phrase in html)
    record("absolute path of the project in the report", "absent", "present" if project_root in html else "absent",
           project_root not in html)
    external = re.findall(r'<(?:script|link|img|iframe|source|video|audio)\b[^>]*?(?:src|href)="(https?://[^"]+)"', html)
    external_assets = [u for u in external if not u.rstrip("/").endswith((".info", ".io", ".org", ".com"))]
    record("external images/scripts/styles referenced by the report (not shown offline)", "recorded only",
           f"{len(external_assets)}: {sorted(set(external_assets))}" if external_assets else "0")

    with open(check_path, "w") as out:
        out.write("check\texpected\tobserved\tstatus\n")
        for row in results:
            out.write("\t".join(row) + "\n")

    failed = [row for row in results if row[3] == "FAIL"]
    if failed:
        shown = "\n  ".join(f"{name}: expected {expected}, observed {observed}" for name, expected, observed, _ in failed[:10])
        raise SystemExit(f"MultiQC レポートの検査で {len(failed)} 件の問題が見つかりました(詳細: {check_path})\n  {shown}")


if "snakemake" in globals():
    main(
        report_path=snakemake.input.report,
        data_dir=snakemake.input.data,
        file_list_path=snakemake.input.file_list,
        check_path=snakemake.output.check,
        samples=list(snakemake.params.samples),
        reads=list(snakemake.params.reads),
        project_root=snakemake.params.project_root,
        comment=snakemake.params.comment,
    )
