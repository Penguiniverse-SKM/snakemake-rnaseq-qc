"""prepare_collapse_gtf.py のテスト(人工データ)。

実行方法(プロジェクトのルートで):
    env -i HOME="$HOME" PATH=/usr/bin:/bin .venv/bin/python -m unittest discover -s tests -v
"""

import importlib.util
import re
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent.parent / "workflow" / "scripts" / "prepare_collapse_gtf.py"
spec = importlib.util.spec_from_file_location("prepare_collapse_gtf", SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def row(feature, start, end, strand="+", gene="g1", transcript=None, chrom="chr1",
        gene_biotype="protein_coding", transcript_biotype="protein_coding", extra=""):
    """GTF の 1 行を作る。biotype に None を渡すと、その属性を書かない。"""
    attrs = f'gene_id "{gene}";'
    if gene_biotype:
        attrs += f' gene_biotype "{gene_biotype}";'
    if feature != "gene" and transcript:
        attrs += f' transcript_id "{transcript}";'
        if transcript_biotype:
            attrs += f' transcript_biotype "{transcript_biotype}";'
    if extra:
        attrs += " " + extra
    return "\t".join([chrom, "test", feature, str(start), str(end), ".", strand, ".", attrs])


def parsed(lines):
    """出力行を (feature, start, end, gene_id, transcript_id) のリストにする。"""
    out = []
    for line in lines:
        if line.startswith("#"):
            continue
        c = line.split("\t")
        a = dict(re.findall(r'(\S+) "([^"]*)"', c[8]))
        out.append((c[2], int(c[3]), int(c[4]), a.get("gene_id"), a.get("transcript_id")))
    return out


class GeneRows(unittest.TestCase):
    def test_gene_row_is_added_when_missing(self):
        lines, stats = module.prepare([
            row("transcript", 101, 600, transcript="t1"),
            row("exon", 101, 200, transcript="t1"),
            row("exon", 501, 600, transcript="t1"),
        ])
        rows = parsed(lines)
        self.assertEqual(rows[0], ("gene", 101, 600, "g1", None))
        self.assertEqual(stats["gene_rows_added"], 1)
        self.assertIn('gene_biotype "protein_coding";', lines[0])   # 属性は transcript 行から写す
        self.assertNotIn("transcript_id", lines[0])                  # gene 行に転写産物の属性は入れない

    def test_existing_gene_row_is_kept_unchanged(self):
        original = row("gene", 50, 900, extra='gene_name "ABC1";')
        lines, stats = module.prepare([
            original,
            row("transcript", 101, 600, transcript="t1"),
            row("exon", 101, 600, transcript="t1"),
        ])
        self.assertEqual(lines[0], original)       # 既にある gene 行は、座標も属性も書き換えない
        self.assertEqual(stats.get("gene_rows_added", 0), 0)
        self.assertEqual(stats["gene_rows_existing"], 1)

    def test_gene_span_covers_all_transcripts(self):
        # 1 遺伝子に 2 転写産物(CHO などで普通にある形)。gene は両方を含む範囲になる
        lines, stats = module.prepare([
            row("transcript", 301, 900, transcript="t1.2"),
            row("exon", 301, 400, transcript="t1.2"),
            row("exon", 801, 900, transcript="t1.2"),
            row("transcript", 101, 600, transcript="t1.1"),
            row("exon", 101, 200, transcript="t1.1"),
            row("exon", 501, 600, transcript="t1.1"),
        ])
        self.assertEqual(parsed(lines)[0], ("gene", 101, 900, "g1", None))
        self.assertEqual(stats["genes_with_multiple_transcripts"], 1)
        self.assertEqual(stats["transcripts"], 2)

    def test_only_shared_gene_attributes_are_copied(self):
        # gene_name が転写産物の間で食い違う場合、その属性は gene 行に写さない(どちらが正しいか決めない)
        lines, _ = module.prepare([
            row("transcript", 101, 200, transcript="t1", extra='gene_name "A";'),
            row("exon", 101, 200, transcript="t1", extra='gene_name "A";'),
            row("transcript", 301, 400, transcript="t2", extra='gene_name "B";'),
            row("exon", 301, 400, transcript="t2", extra='gene_name "B";'),
        ])
        self.assertNotIn("gene_name", lines[0])
        self.assertIn('gene_id "g1";', lines[0])


class Ordering(unittest.TestCase):
    def test_gene_then_transcript_then_its_exons(self):
        # exon 行が transcript 行より前にあり、2 つの転写産物の行が交互に並ぶ入力
        lines, _ = module.prepare([
            row("exon", 501, 600, transcript="t1.1"),
            row("exon", 801, 900, transcript="t1.2"),
            row("exon", 101, 200, transcript="t1.1"),
            row("transcript", 101, 600, transcript="t1.1"),
            row("exon", 301, 400, transcript="t1.2"),
            row("transcript", 301, 900, transcript="t1.2"),
        ])
        self.assertEqual(parsed(lines), [
            ("gene", 101, 900, "g1", None),
            ("transcript", 101, 600, "g1", "t1.1"),
            ("exon", 101, 200, "g1", "t1.1"),
            ("exon", 501, 600, "g1", "t1.1"),
            ("transcript", 301, 900, "g1", "t1.2"),
            ("exon", 301, 400, "g1", "t1.2"),
            ("exon", 801, 900, "g1", "t1.2"),
        ])

    def test_every_exon_follows_its_own_transcript(self):
        # GTEx のスクリプトと同じ読み方(exon は直前の transcript のもの)で読んでも正しく対応すること
        lines, _ = module.prepare([
            row("exon", 2001, 2100, gene="g2", transcript="t2", strand="-"),
            row("exon", 101, 200, gene="g1", transcript="t1"),
            row("transcript", 2001, 2500, gene="g2", transcript="t2", strand="-"),
            row("exon", 2401, 2500, gene="g2", transcript="t2", strand="-"),
            row("transcript", 101, 200, gene="g1", transcript="t1"),
        ])
        current_gene = current_transcript = None
        for feature, _s, _e, gene_id, transcript_id in parsed(lines):
            if feature == "gene":
                current_gene, current_transcript = gene_id, None
            elif feature == "transcript":
                self.assertEqual(gene_id, current_gene)
                current_transcript = transcript_id
            else:
                self.assertEqual((gene_id, transcript_id), (current_gene, current_transcript))
        self.assertEqual([r[3] for r in parsed(lines) if r[0] == "gene"], ["g1", "g2"])   # 遺伝子は座標順


class TranscriptRows(unittest.TestCase):
    def test_transcript_row_is_added_when_missing(self):
        lines, stats = module.prepare([
            row("exon", 501, 600, transcript="t1", extra='exon_number "2"; exon_id "e2";'),
            row("exon", 101, 200, transcript="t1", extra='exon_number "1"; exon_id "e1";'),
        ])
        rows = parsed(lines)
        self.assertEqual(rows[1], ("transcript", 101, 600, "g1", "t1"))
        self.assertNotIn("exon_number", lines[1])     # エクソン固有の属性は写さない
        self.assertNotIn("exon_id", lines[1])
        self.assertEqual(stats["transcript_rows_added"], 1)


class OtherFeatures(unittest.TestCase):
    def test_non_gene_transcript_exon_rows_are_dropped_and_counted(self):
        lines, stats = module.prepare([
            row("transcript", 101, 200, transcript="t1"),
            row("exon", 101, 200, transcript="t1"),
            row("CDS", 101, 197, transcript="t1"),
            row("stop_codon", 198, 200, transcript="t1"),
            "#!comment line",
        ])
        self.assertEqual([r[0] for r in parsed(lines)], ["gene", "transcript", "exon"])
        self.assertEqual(stats["rows_dropped:CDS"], 1)
        self.assertEqual(stats["rows_dropped:stop_codon"], 1)
        self.assertEqual(lines[0], "#!comment line")   # コメント行は先頭に残す

    def test_gencode_style_type_attributes_are_accepted(self):
        gencode = "\t".join(["chr1", "HAVANA", "exon", "101", "200", ".", "+", ".",
                             'gene_id "g1"; transcript_id "t1"; gene_type "lncRNA"; transcript_type "lncRNA";'])
        lines, _ = module.prepare([gencode])
        self.assertIn('gene_type "lncRNA";', lines[0])


class MissingInformationIsNotGuessed(unittest.TestCase):
    def test_missing_gene_biotype_is_an_error(self):
        with self.assertRaises(ValueError):
            module.prepare([
                row("transcript", 101, 200, transcript="t1", gene_biotype=None),
                row("exon", 101, 200, transcript="t1", gene_biotype=None),
            ])

    def test_missing_transcript_biotype_is_an_error(self):
        with self.assertRaises(ValueError):
            module.prepare([
                row("transcript", 101, 200, transcript="t1", transcript_biotype=None),
                row("exon", 101, 200, transcript="t1", transcript_biotype=None),
            ])

    def test_gene_on_two_strands_is_an_error(self):
        with self.assertRaises(ValueError):
            module.prepare([
                row("exon", 101, 200, transcript="t1", strand="+"),
                row("exon", 301, 400, transcript="t2", strand="-"),
            ])

    def test_exon_without_transcript_id_is_an_error(self):
        with self.assertRaises(ValueError):
            module.prepare([row("exon", 101, 200)])


if __name__ == "__main__":
    unittest.main()
