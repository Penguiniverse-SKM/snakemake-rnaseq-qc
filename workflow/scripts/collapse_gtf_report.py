"""Collapsed GTF の前後比較レポートを作り、結果を検査する。

GTEx の collapse_annotation.py は「何を除いたか」を出力しない。このスクリプトが
変換前(前処理済み GTF)と変換後(Collapsed GTF)を比べて、次を記録する。

  - 遺伝子数、転写産物数、エクソン数、エクソンの塩基数の前後
  - 除かれた領域の一覧と理由
  - 出力されなかった遺伝子の一覧と理由

あわせて、次の 2 種類の検査を行う。違反があればエラーで止める。

  1. 出力の条件(RNA-SeQC 2 の要求)
     - 1 遺伝子につき transcript 行が 1 つで、transcript_id が gene_id と同じ
     - 同じ遺伝子の中でエクソンが重ならない
     - 遺伝子どうしでエクソンが重ならない(stranded なら同じ鎖どうし、そうでなければ両鎖)
     - 変換後のエクソンは、変換前のその遺伝子のエクソンの範囲からはみ出さない
  2. 独立した再計算との一致
     GTEx のスクリプトと同じ規則をこのスクリプト内で実装し直し、遺伝子ごとの領域が
     GTEx の出力と完全に一致するかを確かめる。

規則(GTEx のスクリプト、固定コミットのソースを読んで確認したもの)
  a. 遺伝子ごとに、全転写産物のエクソンの和集合を取る。ただし transcript_type が
     retained_intron の転写産物と、tag が retained_intron / readthrough_transcript の
     転写産物は入れない。
  b. 遺伝子間で重なる領域を、関係する全遺伝子から除く。
  c. 残った領域がすべて 1 塩基の遺伝子は出力しない。

座標はすべて GTF と同じ(1 始まり、終点を含む)。
"""

import re
from collections import defaultdict

ATTRIBUTE = re.compile(r'(\S+) "([^"]*)"')
EXCLUDED_TAGS = {"retained_intron", "readthrough_transcript"}


def union(intervals):
    """区間のリストの和集合。隣り合うだけ(すき間 0)の区間は GTEx と同じく別々のまま残す。"""
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [tuple(i) for i in merged]


def subtract(intervals, holes):
    """intervals から holes(和集合済み)を引いた残りを返す。"""
    result = []
    for start, end in intervals:
        pieces = [(start, end)]
        for hole_start, hole_end in holes:
            next_pieces = []
            for s, e in pieces:
                if hole_end < s or hole_start > e:
                    next_pieces.append((s, e))
                    continue
                if s < hole_start:
                    next_pieces.append((s, hole_start - 1))
                if e > hole_end:
                    next_pieces.append((hole_end + 1, e))
            pieces = next_pieces
        result.extend(pieces)
    return sorted(result)


def total(intervals):
    return sum(end - start + 1 for start, end in intervals)


def read_prepared(lines):
    """前処理済み GTF を読み、遺伝子ごとの情報を返す。"""
    genes = {}
    for line in lines:
        if line.startswith("#") or not line.strip():
            continue
        cols = line.rstrip("\n").split("\t")
        pairs = ATTRIBUTE.findall(cols[8])
        attrs = dict(pairs)
        gene = genes.setdefault(
            attrs["gene_id"],
            {"chrom": cols[0], "strand": cols[6], "transcripts": {}, "exon_rows": 0},
        )
        if cols[2] == "transcript":
            ttype = attrs.get("transcript_type", attrs.get("transcript_biotype", ""))
            tags = {value for key, value in pairs if key == "tag"}
            excluded = None
            if ttype == "retained_intron":
                excluded = "transcript_type is retained_intron"
            elif tags & EXCLUDED_TAGS:
                excluded = "tag " + ",".join(sorted(tags & EXCLUDED_TAGS))
            gene["transcripts"][attrs["transcript_id"]] = {"exons": [], "excluded": excluded}
        elif cols[2] == "exon":
            gene["transcripts"][attrs["transcript_id"]]["exons"].append((int(cols[3]), int(cols[4])))
            gene["exon_rows"] += 1
    return genes


def read_collapsed(lines):
    """Collapsed GTF を読み、遺伝子ごとの情報を返す。"""
    genes = {}
    for line in lines:
        if line.startswith("#") or not line.strip():
            continue
        cols = line.rstrip("\n").split("\t")
        gene_id = re.search(r'gene_id "([^"]+)"', cols[8]).group(1)
        gene = genes.setdefault(gene_id, {"chrom": cols[0], "strand": cols[6], "transcript_ids": [], "exons": []})
        if cols[2] == "transcript":
            gene["transcript_ids"].append(re.search(r'transcript_id "([^"]+)"', cols[8]).group(1))
        elif cols[2] == "exon":
            gene["exons"].append((int(cols[3]), int(cols[4])))
    return genes


def expected_collapse(before, stranded):
    """同じ規則を独立に計算する。戻り値: (遺伝子ごとの領域, 除いた領域の一覧, 出力しない遺伝子と理由)。"""
    merged, not_output = {}, {}
    for gene_id, gene in before.items():
        exons = [e for t in gene["transcripts"].values() if not t["excluded"] for e in t["exons"]]
        if exons:
            merged[gene_id] = union(exons)
        else:
            not_output[gene_id] = "all transcripts excluded (retained_intron / readthrough)"

    # 遺伝子間の重なりを探す(stranded なら同じ染色体・同じ鎖の中で、そうでなければ同じ染色体の中で)
    groups = defaultdict(list)
    for gene_id, intervals in merged.items():
        key = (before[gene_id]["chrom"], before[gene_id]["strand"]) if stranded else before[gene_id]["chrom"]
        for start, end in intervals:
            groups[key].append((start, end, gene_id))
    holes = defaultdict(list)       # gene_id -> 除く区間
    removed = []                    # (chrom, start, end, gene_id, 相手の gene_id)
    for members in groups.values():
        members.sort()
        for i, (s1, e1, g1) in enumerate(members):
            for s2, e2, g2 in members[i + 1:]:
                if s2 > e1:
                    break
                if g1 == g2:
                    continue
                start, end = max(s1, s2), min(e1, e2)
                holes[g1].append((start, end))
                holes[g2].append((start, end))
                removed.append((before[g1]["chrom"], start, end, g1, g2))
                removed.append((before[g2]["chrom"], start, end, g2, g1))

    expected = {}
    for gene_id, intervals in merged.items():
        rest = subtract(intervals, union(holes[gene_id])) if holes[gene_id] else list(intervals)
        if not rest:
            not_output[gene_id] = "no region left after removing overlaps with other genes"
        elif all(end == start for start, end in rest):
            not_output[gene_id] = "only single-base regions left after removing overlaps"
        else:
            expected[gene_id] = rest
    return expected, removed, not_output


def check_output(before, after, stranded):
    """出力の条件を検査し、違反の説明のリストを返す。"""
    problems = []
    for gene_id, gene in after.items():
        if gene["transcript_ids"] != [gene_id]:
            problems.append(f"{gene_id}: transcript 行が 1 つでないか、transcript_id が gene_id と違います({gene['transcript_ids']})")
        exons = sorted(gene["exons"])
        if any(b[0] <= a[1] for a, b in zip(exons, exons[1:])):
            problems.append(f"{gene_id}: 遺伝子内でエクソンが重なっています")
        if gene_id not in before:
            problems.append(f"{gene_id}: 変換前に無い遺伝子です")
            continue
        allowed = union([e for t in before[gene_id]["transcripts"].values() for e in t["exons"]])
        if subtract(exons, allowed):
            problems.append(f"{gene_id}: 変換前のエクソンの範囲からはみ出しています")
    groups = defaultdict(list)
    for gene_id, gene in after.items():
        key = (gene["chrom"], gene["strand"]) if stranded else gene["chrom"]
        groups[key].extend((s, e, gene_id) for s, e in gene["exons"])
    for members in groups.values():
        members.sort()
        for (s1, e1, g1), (s2, e2, g2) in zip(members, members[1:]):
            if s2 <= e1 and g1 != g2:
                problems.append(f"{g1} と {g2}: 遺伝子間でエクソンが重なっています({s2}-{min(e1, e2)})")
    return problems


def build_report(before, after, stranded):
    """レポートの行のリストと、エラーのリストを返す。"""
    expected, removed, not_output = expected_collapse(before, stranded)
    problems = check_output(before, after, stranded)

    mismatched = sorted(
        g for g in set(expected) | set(after)
        if sorted(after.get(g, {}).get("exons", [])) != sorted(expected.get(g, []))
    )
    for gene_id in mismatched:
        problems.append(f"{gene_id}: GTEx の出力が独立した再計算と一致しません")

    before_union = {
        g: union([e for t in gene["transcripts"].values() for e in t["exons"]]) for g, gene in before.items()
    }
    n_tx_before = sum(len(g["transcripts"]) for g in before.values())
    excluded_tx = [(g, t, info["excluded"]) for g, gene in before.items()
                   for t, info in gene["transcripts"].items() if info["excluded"]]
    bases_before = sum(total(i) for i in before_union.values())
    bases_after = sum(total(g["exons"]) for g in after.values())
    removed_unique = sorted(set(removed))

    lines = ["# Collapsed GTF report"]
    lines.append(f"overlap_removal_scope\t{'same strand only (--stranded)' if stranded else 'both strands (default)'}")
    lines.append("\n# summary\tbefore\tafter")
    lines.append(f"genes\t{len(before)}\t{len(after)}")
    lines.append(f"transcripts\t{n_tx_before}\t{sum(len(g['transcript_ids']) for g in after.values())}")
    lines.append(f"genes_with_multiple_transcripts\t{sum(1 for g in before.values() if len(g['transcripts']) > 1)}\t0")
    lines.append(f"exon_rows\t{sum(g['exon_rows'] for g in before.values())}\t{sum(len(g['exons']) for g in after.values())}")
    lines.append(f"exon_bases_union_per_gene\t{bases_before}\t{bases_after}")
    lines.append(f"exon_bases_removed\t{bases_before - bases_after}\t")
    lines.append(f"genes_changed\t{sum(1 for g in after if sorted(after[g]['exons']) != sorted(before_union[g]))}\t")
    lines.append(f"genes_not_output\t{len(before) - len(after)}\t")
    lines.append(f"transcripts_excluded_from_union\t{len(excluded_tx)}\t")
    lines.append(f"overlap_regions_between_genes\t{len(removed_unique) // 2}\t")

    lines.append("\n# checks")
    lines.append(f"genes_identical_to_independent_recalculation\t{len(set(expected) | set(after)) - len(mismatched)} of {len(set(expected) | set(after))}")
    lines.append(f"problems\t{len(problems)}")

    lines.append("\n# transcripts excluded from the union\ngene_id\ttranscript_id\treason")
    lines.extend(f"{g}\t{t}\t{reason}" for g, t, reason in excluded_tx)

    lines.append("\n# regions removed\nchrom\tstart\tend\tlength\tstrand\tgene_id\treason")
    for chrom, start, end, gene_id, other in removed_unique:
        scope = "same strand" if before[gene_id]["strand"] == before[other]["strand"] else "opposite strand"
        lines.append(f"{chrom}\t{start}\t{end}\t{end - start + 1}\t{before[gene_id]['strand']}\t{gene_id}\toverlaps {other} ({scope})")

    lines.append("\n# genes not written to the collapsed GTF\ngene_id\tstrand\texon_bases_before\treason")
    for gene_id in sorted(set(before) - set(after)):
        lines.append(f"{gene_id}\t{before[gene_id]['strand']}\t{total(before_union[gene_id])}\t{not_output.get(gene_id, 'unexplained')}")

    lines.append("\n# genes whose exons changed\ngene_id\tstrand\ttranscripts_before\texon_rows_before\texon_bases_before\texons_after\texon_bases_after\tbases_removed")
    for gene_id in sorted(after, key=lambda g: (after[g]["chrom"], min(after[g]["exons"]))):
        if sorted(after[gene_id]["exons"]) != sorted(before_union[gene_id]):
            b, a = total(before_union[gene_id]), total(after[gene_id]["exons"])
            lines.append(f"{gene_id}\t{before[gene_id]['strand']}\t{len(before[gene_id]['transcripts'])}\t{before[gene_id]['exon_rows']}\t{b}\t{len(after[gene_id]['exons'])}\t{a}\t{b - a}")

    lines.append("\n# problems")
    lines.extend(problems)
    return lines, problems


def main(prepared_path, collapsed_path, report_path, stranded):
    with open(prepared_path) as fh:
        before = read_prepared(fh)
    with open(collapsed_path) as fh:
        after = read_collapsed(fh)
    lines, problems = build_report(before, after, stranded)
    with open(report_path, "w") as out:
        out.write("\n".join(lines) + "\n")
    if problems:
        shown = "\n  ".join(problems[:10])
        raise SystemExit(f"Collapsed GTF の検査で {len(problems)} 件の問題が見つかりました(詳細: {report_path})\n  {shown}")


if "snakemake" in globals():
    main(snakemake.input.prepared, snakemake.input.collapsed, snakemake.output.report, bool(snakemake.params.stranded))
