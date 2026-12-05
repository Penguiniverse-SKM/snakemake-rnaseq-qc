"""Collapsed GTF のテスト(人工データ)。

2 種類のテストがある。
  1. レポート用スクリプトの計算部分(標準ライブラリだけで動く)
  2. 結合テスト: 前処理 → GTEx の collapse_annotation.py → 結果の検査
     GTEx のスクリプトは .venv-qc の Python で実行する。.venv-qc が無い環境では自動でスキップされる。

実行方法(プロジェクトのルートで):
    env -i HOME="$HOME" PATH=/usr/bin:/bin .venv/bin/python -m unittest discover -s tests -v
"""

import importlib.util
import os
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PYTHON_QC = ROOT / ".venv-qc" / "bin" / "python"
GTEX_SCRIPT = ROOT / "workflow" / "scripts" / "external" / "gtex-pipeline" / "collapse_annotation.py"


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "workflow" / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


prepare_module = load("prepare_collapse_gtf")
report_module = load("collapse_gtf_report")


def exon(start, end, strand, gene, transcript, transcript_biotype="protein_coding", extra=""):
    attrs = (f'gene_id "{gene}"; gene_biotype "protein_coding"; transcript_id "{transcript}"; '
             f'transcript_biotype "{transcript_biotype}";')
    if extra:
        attrs += " " + extra
    return "\t".join(["chr1", "test", "exon", str(start), str(end), ".", strand, ".", attrs])


# 人工のアノテーション。gene 行も transcript 行も無く、行の順番もばらばらにしてある。
#
#   A(+)  転写産物 2 つ。エクソンが部分的に重なる        → 和集合は 101-250, 401-500, 601-700
#   B(+)  A と同じ鎖で 481-500 が重なる                  → 重なりは両方から除かれる
#   C(-)  A と逆の鎖で 221-250 が重なる                  → --stranded では残る。既定では除かれる
#   D(+)  転写産物 2 つ。片方は retained_intron           → retained_intron は和集合に入らない
#   E(+)  D のエクソンの内側に完全に含まれる(同じ鎖)   → 何も残らないので出力されない
#   F(+)  唯一の転写産物が readthrough_transcript の tag   → 出力されない
#   G(-), H(-)  1 塩基(3100)だけ重なる                  → その 1 塩基が両方から除かれる
#   I(+), J(+)  重なりを除くと I には 1 塩基しか残らない  → I は出力されない
ANNOTATION = [
    exon(601, 700, "+", "A", "a2"),
    exon(481, 560, "+", "B", "b1"),
    exon(101, 200, "+", "A", "a1"),
    exon(221, 300, "-", "C", "c1"),
    exon(401, 450, "+", "A", "a2"),
    exon(151, 250, "+", "A", "a2"),
    exon(401, 500, "+", "A", "a1"),
    exon(1001, 1300, "+", "D", "d2", transcript_biotype="retained_intron"),
    exon(1201, 1300, "+", "D", "d1"),
    exon(1001, 1100, "+", "D", "d1"),
    exon(1241, 1260, "+", "E", "e1"),
    exon(2001, 2100, "+", "F", "f1", extra='tag "readthrough_transcript";'),
    exon(3001, 3100, "-", "G", "g1"),
    exon(3100, 3200, "-", "H", "h1"),
    exon(4001, 4002, "+", "I", "i1"),
    exon(4002, 4050, "+", "J", "j1"),
]

EXPECTED_STRANDED = {
    "A": [(101, 250), (401, 480), (601, 700)],
    "B": [(501, 560)],
    "C": [(221, 300)],
    "D": [(1001, 1100), (1201, 1240), (1261, 1300)],
    "G": [(3001, 3099)],
    "H": [(3101, 3200)],
    "J": [(4003, 4050)],
}
# 両鎖の重なりを除く場合は、A と C の重なり(221-250)も両方から除かれる
EXPECTED_UNSTRANDED = dict(EXPECTED_STRANDED, A=[(101, 220), (401, 480), (601, 700)], C=[(251, 300)])
NOT_OUTPUT = {"E", "F", "I"}


class IntervalArithmetic(unittest.TestCase):
    def test_union(self):
        self.assertEqual(report_module.union([(401, 500), (101, 200), (151, 250), (401, 450)]), [(101, 250), (401, 500)])

    def test_subtract(self):
        self.assertEqual(report_module.subtract([(101, 250)], [(221, 250)]), [(101, 220)])
        self.assertEqual(report_module.subtract([(1201, 1300)], [(1241, 1260)]), [(1201, 1240), (1261, 1300)])
        self.assertEqual(report_module.subtract([(1241, 1260)], [(1201, 1300)]), [])
        self.assertEqual(report_module.subtract([(101, 200)], [(301, 400)]), [(101, 200)])


class IndependentRecalculation(unittest.TestCase):
    """レポート用スクリプトの再計算が、手で求めた答えと一致すること(GTEx のスクリプトは使わない)。"""

    def setUp(self):
        prepared, self.stats = prepare_module.prepare(ANNOTATION)
        self.before = report_module.read_prepared(prepared)

    def test_preparation_counts(self):
        self.assertEqual(self.stats["genes"], 10)
        self.assertEqual(self.stats["genes_with_multiple_transcripts"], 2)   # A と D
        self.assertEqual(self.stats["gene_rows_added"], 10)
        self.assertEqual(self.stats["transcript_rows_added"], 12)

    def test_same_strand_only(self):
        expected, _removed, not_output = report_module.expected_collapse(self.before, stranded=True)
        self.assertEqual(expected, EXPECTED_STRANDED)
        self.assertEqual(set(not_output), NOT_OUTPUT)

    def test_both_strands(self):
        expected, _removed, not_output = report_module.expected_collapse(self.before, stranded=False)
        self.assertEqual(expected, EXPECTED_UNSTRANDED)
        self.assertEqual(set(not_output), NOT_OUTPUT)

    def test_reasons_for_genes_not_output(self):
        _expected, _removed, not_output = report_module.expected_collapse(self.before, stranded=True)
        self.assertIn("no region left", not_output["E"])
        self.assertIn("all transcripts excluded", not_output["F"])
        self.assertIn("single-base", not_output["I"])

    def test_check_detects_remaining_overlap(self):
        # わざと重なりを残した「変換後」を渡すと、検査が問題として報告すること
        after = {
            "A": {"chrom": "chr1", "strand": "+", "transcript_ids": ["A"], "exons": [(101, 250), (401, 500)]},
            "B": {"chrom": "chr1", "strand": "+", "transcript_ids": ["B"], "exons": [(481, 560)]},
        }
        problems = report_module.check_output(self.before, after, stranded=True)
        self.assertTrue(any("遺伝子間でエクソンが重なっています" in p for p in problems))

    def test_check_detects_wrong_transcript_id(self):
        after = {"B": {"chrom": "chr1", "strand": "+", "transcript_ids": ["b1"], "exons": [(501, 560)]}}
        problems = report_module.check_output(self.before, after, stranded=True)
        self.assertTrue(any("transcript_id が gene_id と違います" in p for p in problems))


@unittest.skipUnless(PYTHON_QC.exists(), ".venv-qc がありません(GTEx のスクリプトを実行できない)")
class GtexScriptIntegration(unittest.TestCase):
    """前処理した人工データを、実際に GTEx のスクリプトに通して確かめる。"""

    def run_gtex(self, stranded):
        prepared, _stats = prepare_module.prepare(ANNOTATION)
        with tempfile.TemporaryDirectory() as tmp:
            prepared_path = os.path.join(tmp, "prepared.gtf")
            collapsed_path = os.path.join(tmp, "collapsed.gtf")
            with open(prepared_path, "w") as out:
                out.write("\n".join(prepared) + "\n")
            command = [str(PYTHON_QC), str(GTEX_SCRIPT)] + (["--stranded"] if stranded else []) + [prepared_path, collapsed_path]
            # Conda などが混ざらないよう、環境変数は最小限だけ渡す
            env = {"HOME": os.environ.get("HOME", ""), "PATH": "/usr/bin:/bin"}
            done = subprocess.run(command, env=env, capture_output=True, text=True)
            self.assertEqual(done.returncode, 0, done.stderr)
            with open(collapsed_path) as fh:
                after = report_module.read_collapsed(fh.readlines())
        before = report_module.read_prepared(prepared)
        return before, after

    def check(self, stranded, expected):
        before, after = self.run_gtex(stranded)
        self.assertEqual({g: sorted(v["exons"]) for g, v in after.items()}, expected)
        self.assertEqual(set(before) - set(after), NOT_OUTPUT)
        for gene_id, gene in after.items():
            self.assertEqual(gene["transcript_ids"], [gene_id])     # 1 遺伝子 1 転写産物、ID は gene_id
        _lines, problems = report_module.build_report(before, after, stranded)
        self.assertEqual(problems, [])                              # 検査と独立した再計算の両方を通る

    def test_same_strand_only(self):
        self.check(stranded=True, expected=EXPECTED_STRANDED)

    def test_both_strands(self):
        self.check(stranded=False, expected=EXPECTED_UNSTRANDED)


if __name__ == "__main__":
    unittest.main()
