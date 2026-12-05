"""gtf_to_bed12.py のテスト(人工データ)。

実行方法(プロジェクトのルートで):
    env -i HOME="$HOME" PATH=/usr/bin:/bin .venv/bin/python -m unittest discover -s tests -v

標準ライブラリの unittest だけを使う。
"""

import importlib.util
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent.parent / "workflow" / "scripts" / "gtf_to_bed12.py"
spec = importlib.util.spec_from_file_location("gtf_to_bed12", SCRIPT)
gtf_to_bed12 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gtf_to_bed12)


def row(chrom, feature, start, end, strand, gene_id, transcript_id=None, extra=""):
    """GTF の 1 行を作る。"""
    attrs = f'gene_id "{gene_id}";'
    if transcript_id is not None:
        attrs += f' transcript_id "{transcript_id}";'
    if extra:
        attrs += " " + extra
    return "\t".join([chrom, "test", feature, str(start), str(end), ".", strand, ".", attrs])


def convert(lines):
    """GTF の行リストを変換し、{transcript_id: BED12 の 12 列} を返す。"""
    records, _stats = gtf_to_bed12.convert(lines)
    return {r[3]: r for r in records}, records


class CoordinateConversion(unittest.TestCase):
    def test_single_exon_plus_strand(self):
        # GTF は 1 始まりで終点を含む: 101-200 は 100 塩基
        bed, _ = convert([row("chr1", "exon", 101, 200, "+", "g1", "t1")])
        r = bed["t1"]
        self.assertEqual(r[0], "chr1")
        self.assertEqual(r[1], 100)   # chromStart は 0 始まり = GTF の start - 1
        self.assertEqual(r[2], 200)   # chromEnd は終点を含まない = GTF の end と同じ数字
        self.assertEqual(r[5], "+")
        self.assertEqual(r[9], 1)             # blockCount
        self.assertEqual(r[10], "100,")       # blockSizes
        self.assertEqual(r[11], "0,")         # blockStarts

    def test_first_base_of_chromosome(self):
        # 染色体の 1 塩基目から始まる 1 塩基のエクソン
        bed, _ = convert([row("chr1", "exon", 1, 1, "+", "g1", "t1")])
        self.assertEqual((bed["t1"][1], bed["t1"][2], bed["t1"][10]), (0, 1, "1,"))


class MultipleExons(unittest.TestCase):
    def test_three_exons_plus_strand(self):
        # ファイル内の順番をわざと崩す。ブロックは座標の小さい順に並ぶはず
        bed, _ = convert([
            row("chr1", "exon", 501, 600, "+", "g1", "t1"),
            row("chr1", "exon", 101, 150, "+", "g1", "t1"),
            row("chr1", "exon", 301, 380, "+", "g1", "t1"),
        ])
        r = bed["t1"]
        self.assertEqual((r[1], r[2]), (100, 600))
        self.assertEqual(r[9], 3)
        self.assertEqual(r[10], "50,80,100,")
        self.assertEqual(r[11], "0,200,400,")

    def test_minus_strand_blocks_are_in_genomic_order(self):
        # 負鎖の GTF では、エクソンが転写の順(座標の大きい順)に並ぶことが多い。
        # BED12 のブロックは、鎖によらず座標の小さい順に並べる。
        bed, _ = convert([
            row("chr1", "exon", 901, 1000, "-", "g2", "t2"),
            row("chr1", "exon", 701, 760, "-", "g2", "t2"),
            row("chr1", "exon", 401, 500, "-", "g2", "t2"),
        ])
        r = bed["t2"]
        self.assertEqual(r[5], "-")
        self.assertEqual((r[1], r[2]), (400, 1000))
        self.assertEqual(r[10], "100,60,100,")
        self.assertEqual(r[11], "0,300,500,")

    def test_adjacent_exons_are_allowed(self):
        # 隣り合う(すき間が 0 の)エクソンは重なりではないので、別ブロックのまま残す
        bed, _ = convert([
            row("chr1", "exon", 101, 200, "+", "g1", "t1"),
            row("chr1", "exon", 201, 300, "+", "g1", "t1"),
        ])
        self.assertEqual((bed["t1"][9], bed["t1"][10], bed["t1"][11]), (2, "100,100,", "0,100,"))


class TranscriptGrouping(unittest.TestCase):
    def setUp(self):
        # 1 つの遺伝子に 2 つの転写産物。行は交互に並べる(ファイル内で連続していない)
        self.lines = [
            row("chr1", "transcript", 101, 600, "+", "g1", "t1.1"),
            row("chr1", "exon", 101, 200, "+", "g1", "t1.1"),
            row("chr1", "exon", 101, 200, "+", "g1", "t1.2"),
            row("chr1", "exon", 501, 600, "+", "g1", "t1.1"),
            row("chr1", "exon", 301, 350, "+", "g1", "t1.2"),
            row("chr1", "exon", 501, 600, "+", "g1", "t1.2"),
            row("chr1", "start_codon", 101, 103, "+", "g1", "t1.1"),
        ]

    def test_grouped_by_transcript_id_not_gene_id(self):
        bed, records = convert(self.lines)
        self.assertEqual(len(records), 2)
        self.assertEqual(set(bed), {"t1.1", "t1.2"})   # transcript_id がそのまま name になる
        self.assertEqual((bed["t1.1"][9], bed["t1.1"][10], bed["t1.1"][11]), (2, "100,100,", "0,400,"))
        self.assertEqual((bed["t1.2"][9], bed["t1.2"][10], bed["t1.2"][11]), (3, "100,50,100,", "0,200,400,"))

    def test_non_exon_features_do_not_become_blocks(self):
        bed, _ = convert(self.lines)
        self.assertEqual(bed["t1.1"][9], 2)   # transcript 行と start_codon 行はブロックにならない

    def test_same_transcript_id_on_two_genes_is_an_error(self):
        with self.assertRaises(ValueError):
            convert([
                row("chr1", "exon", 101, 200, "+", "g1", "t1"),
                row("chr1", "exon", 301, 400, "+", "g2", "t1"),
            ])


class ThickRegion(unittest.TestCase):
    def test_cds_defines_thick_region(self):
        bed, _ = convert([
            row("chr1", "exon", 101, 300, "+", "g1", "t1"),
            row("chr1", "exon", 501, 700, "+", "g1", "t1"),
            row("chr1", "CDS", 151, 300, "+", "g1", "t1"),
            row("chr1", "CDS", 501, 600, "+", "g1", "t1"),
        ])
        self.assertEqual((bed["t1"][6], bed["t1"][7]), (150, 600))

    def test_stop_codon_extends_thick_region(self):
        # GTF の CDS は終止コドンを含まない。stop_codon 行があれば、そこまでを thick に含める
        bed, _ = convert([
            row("chr1", "exon", 101, 400, "+", "g1", "t1"),
            row("chr1", "CDS", 151, 297, "+", "g1", "t1"),
            row("chr1", "stop_codon", 298, 300, "+", "g1", "t1"),
            row("chr1", "exon", 1101, 1400, "-", "g2", "t2"),
            row("chr1", "CDS", 1204, 1350, "-", "g2", "t2"),
            row("chr1", "stop_codon", 1201, 1203, "-", "g2", "t2"),   # 負鎖では終止コドンが座標の小さい側
        ])
        self.assertEqual((bed["t1"][6], bed["t1"][7]), (150, 300))
        self.assertEqual((bed["t2"][6], bed["t2"][7]), (1200, 1350))

    def test_stop_codon_without_cds_is_not_used(self):
        # CDS 行が無いのに stop_codon 行だけある場合は、CDS の範囲を推測しない
        bed, _ = convert([
            row("chr1", "exon", 101, 400, "+", "g1", "t1"),
            row("chr1", "stop_codon", 298, 300, "+", "g1", "t1"),
        ])
        self.assertEqual((bed["t1"][6], bed["t1"][7]), (400, 400))

    def test_without_cds_thick_region_is_empty(self):
        # CDS の情報が無いときは推測しない。thickStart = thickEnd = chromEnd(長さ 0)にする
        bed, _ = convert([row("chr1", "exon", 101, 300, "-", "g1", "t1")])
        self.assertEqual((bed["t1"][6], bed["t1"][7]), (300, 300))


class Consistency(unittest.TestCase):
    def test_block_fields_are_consistent(self):
        _, records = convert([
            row("chr1", "exon", 101, 150, "+", "g1", "t1"),
            row("chr1", "exon", 301, 380, "+", "g1", "t1"),
            row("chr2", "exon", 901, 1000, "-", "g2", "t2"),
            row("chr2", "exon", 401, 500, "-", "g2", "t2"),
            row("chr2", "exon", 11, 20, "+", "g3", "t3"),
        ])
        self.assertEqual(len(records), 3)
        for r in records:
            self.assertEqual(len(r), 12)
            sizes = [int(x) for x in r[10].rstrip(",").split(",")]
            starts = [int(x) for x in r[11].rstrip(",").split(",")]
            self.assertEqual(r[9], len(sizes))                       # blockCount = サイズの個数
            self.assertEqual(len(sizes), len(starts))                # サイズと開始位置の個数が同じ
            self.assertEqual(starts[0], 0)                           # 最初のブロックは chromStart から
            self.assertEqual(starts[-1] + sizes[-1], r[2] - r[1])    # 最後のブロックは chromEnd で終わる
            self.assertEqual(starts, sorted(starts))                 # 座標の小さい順
            for i in range(len(starts) - 1):                         # ブロックどうしが重ならない
                self.assertLessEqual(starts[i] + sizes[i], starts[i + 1])
            self.assertTrue(r[1] <= r[6] <= r[7] <= r[2])            # thick は転写産物の範囲内

    def test_output_order_is_deterministic(self):
        lines = [
            row("chr2", "exon", 11, 20, "+", "g3", "t3"),
            row("chr1", "exon", 301, 380, "+", "g1", "t1"),
            row("chr1", "exon", 101, 150, "+", "g0", "t0"),
        ]
        _, a = convert(lines)
        _, b = convert(list(reversed(lines)))
        self.assertEqual([r[3] for r in a], ["t3", "t0", "t1"])   # 染色体は入力に出てきた順、その中は座標順
        self.assertEqual(sorted(a), sorted(b))                    # 行の順番を変えても内容は同じ


class InvalidInput(unittest.TestCase):
    def test_exons_on_two_strands(self):
        with self.assertRaises(ValueError):
            convert([row("chr1", "exon", 101, 200, "+", "g1", "t1"), row("chr1", "exon", 301, 400, "-", "g1", "t1")])

    def test_exons_on_two_chromosomes(self):
        with self.assertRaises(ValueError):
            convert([row("chr1", "exon", 101, 200, "+", "g1", "t1"), row("chr2", "exon", 301, 400, "+", "g1", "t1")])

    def test_overlapping_exons_within_a_transcript(self):
        with self.assertRaises(ValueError):
            convert([row("chr1", "exon", 101, 200, "+", "g1", "t1"), row("chr1", "exon", 150, 400, "+", "g1", "t1")])

    def test_exon_without_transcript_id(self):
        with self.assertRaises(ValueError):
            convert([row("chr1", "exon", 101, 200, "+", "g1")])

    def test_comment_and_blank_lines_are_ignored(self):
        bed, _ = convert(["#!genome-build test", "", row("chr1", "exon", 101, 200, "+", "g1", "t1")])
        self.assertEqual(len(bed), 1)


if __name__ == "__main__":
    unittest.main()
