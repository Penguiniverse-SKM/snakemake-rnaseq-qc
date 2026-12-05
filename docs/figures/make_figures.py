"""授業レポート用の図を作る。

  Figure 1  ワークフロー全体の構成図(rule 単位のグラフを簡略化したもの)
  Figure 2  (a) 部分再実行で実行されたジョブ数の比較、(b) コア数を増やしたときの高速化

どちらも、ワークフローが実際に出力したファイルから描く。
  - Figure 1 の矢印は docs/dag/rulegraph.mmd(Snakemake の --rulegraph の出力)の辺から機械的に導く。
    関連する rule を 1 つの箱にまとめるが、箱どうしの矢印を手で足したり消したりはしない。
    箱への割り当てが無い rule があればエラーにするので、rule が増えたら図も直すことになる。
    外部入力(FASTQ、FASTA、GTF)からの矢印だけは rule graph に無いので、下の EXTERNAL_INPUTS に書いている。
  - Figure 2 (a) のジョブ数は validation/results/job_counts.tsv を読む(dry-run の Job stats を
    validation/summarize_dryruns.py でまとめた表)。合計が、実際に完了したジョブ数(runs.tsv)と
    一致することを確かめてから描く。
  - Figure 2 (b) の時間は validation/results/V6_cores.tsv を読む(コア数ごとに 2 回の実測)。

色は、色覚特性があっても区別できる組み合わせを検証して選んだ(青、青緑、橙)。

実行方法(プロジェクトのルートで):
    env -i HOME="$HOME" PATH=/usr/bin:/bin MPLCONFIGDIR="$PWD/tools/cache/matplotlib" \
        .venv-qc/bin/python docs/figures/make_figures.py
"""

import csv
import re
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs" / "figures"

# 色: 何を単位に実行されるかで分ける。EDGE が基本の色、COLOR はそれを白で薄めた色(箱の塗り)。
EDGE = {"input": "#7A7A7A", "reference": "#1baf7a", "sample": "#2a78d6", "aggregate": "#eb6834"}
INK, MUTED, GRID = "#0b0b0b", "#898781", "#e1e0d9"


def tint(color, white=0.78):
    """色を白と混ぜて薄くする(white は白の割合)。"""
    r, g, b = (int(color[i:i + 2], 16) for i in (1, 3, 5))
    return "#%02x%02x%02x" % tuple(round(c + (255 - c) * white) for c in (r, g, b))


COLOR = {kind: tint(color) for kind, color in EDGE.items()}
COLOR["input"] = "#E6E6E6"

# 箱の定義: 名前 -> (表示する文字, 種類, x, y, 含める rule)
# 配置の考え方: 左の列がサンプルごとの流れ(FASTQ → マッピング → ソート)、右上がアノテーションの準備。
# 下段の 3 つ(RSeQC、featureCounts、RNA-SeQC)は、それぞれ BAM と、自分用のアノテーションを受け取る。
BOXES = {
    "fastqc": ("Raw read QC\nFastQC", "sample", 1.1, 5.5, ["fastqc"]),
    "index": ("Genome index\nHISAT2-build", "reference", 4.1, 5.5, ["hisat2_build"]),
    "gtfcheck": ("Annotation check\n(validated GTF)", "reference", 7.4, 5.5, ["validate_gtf"]),
    "align": ("Alignment\nHISAT2", "sample", 2.6, 4.3, ["hisat2_align"]),
    "bed12": ("GTF to BED12", "reference", 5.2, 4.3, ["gtf_to_bed12"]),
    "collapse": ("Collapsed GTF\nGTEx script + checks", "reference", 9.6, 4.3,
                 ["prepare_collapse_gtf", "collapse_gtf", "collapse_gtf_report"]),
    "sort": ("Sort and index\nSAMtools", "sample", 2.6, 3.1, ["samtools_sort", "samtools_index"]),
    "rseqc": ("RSeQC\nstrand / gene-body QC", "sample", 5.2, 1.25,
              ["rseqc_infer_experiment", "rseqc_genebody_coverage", "rseqc_infer_experiment_summary"]),
    "count": ("Gene counting\nfeatureCounts", "sample", 7.4, 1.7, ["featurecounts"]),
    "rnaseqc": ("RNA-SeQC 2\nmetrics + notes", "sample", 9.6, 2.55, ["rnaseqc", "rnaseqc_notes"]),
    "matrix": ("Raw count matrix", "aggregate", 7.4, 0.45, ["count_matrix"]),
    "multiqc": ("MultiQC report\n+ automated checks", "aggregate", 2.6, 1.25,
                ["multiqc_custom_content", "multiqc", "multiqc_check"]),
}
INPUTS = {
    "fastq": ("Paired-end FASTQ\n(sample table)", 2.6, 6.75),
    "fasta": ("Genome FASTA", 5.6, 6.75),
    "gtf": ("Gene annotation (GTF)", 8.9, 6.75),
}
# rule graph に現れない外部入力からの矢印(各 rule の input の定義による)
EXTERNAL_INPUTS = [("fastq", "fastqc"), ("fastq", "align"), ("fasta", "index"), ("fasta", "gtfcheck"), ("gtf", "gtfcheck")]
BOX_W, BOX_H = 2.05, 0.74


def read_rulegraph(path):
    labels, edges = {}, []
    for line in path.read_text().splitlines():
        node = re.match(r"\s*(id\d+)\[(.+?)\]\s*$", line)
        edge = re.match(r"\s*(id\d+)\s*-->\s*(id\d+)", line)
        if node:
            labels[node.group(1)] = node.group(2)
        elif edge:
            edges.append((edge.group(1), edge.group(2)))
    return [(labels[a], labels[b]) for a, b in edges], set(labels.values())


def box_edges():
    rule_edges, rules = read_rulegraph(ROOT / "docs" / "dag" / "rulegraph.mmd")
    owner = {rule: name for name, (_t, _k, _x, _y, members) in BOXES.items() for rule in members}
    missing = rules - set(owner) - {"all"}
    if missing:
        raise SystemExit(f"rules without a box in Figure 1: {sorted(missing)}")
    unknown = set(owner) - rules
    if unknown:
        raise SystemExit(f"boxes refer to rules that are not in the rule graph: {sorted(unknown)}")
    edges = {(owner[a], owner[b]) for a, b in rule_edges if b != "all" and owner[a] != owner[b]}
    return sorted(edges), len(rule_edges), len(rules)


def anchor(x, y, tx, ty):
    """箱の中心 (x, y) から相手 (tx, ty) に向かう線が、箱の縁と交わる点。"""
    dx, dy = tx - x, ty - y
    if dx == 0 and dy == 0:
        return x, y
    sx = (BOX_W / 2) / abs(dx) if dx else float("inf")
    sy = (BOX_H / 2) / abs(dy) if dy else float("inf")
    s = min(sx, sy)
    return x + dx * s, y + dy * s


def figure1():
    edges, n_rule_edges, n_rules = box_edges()
    fig, ax = plt.subplots(figsize=(7.2, 4.9))
    ax.set_xlim(-0.05, 10.75)
    ax.set_ylim(-0.05, 7.25)
    ax.axis("off")
    pos = {name: (x, y) for name, (_t, _k, x, y, _m) in BOXES.items()}
    pos.update({name: (x, y) for name, (_t, x, y) in INPUTS.items()})

    def arrow(a, b):
        (x1, y1), (x2, y2) = pos[a], pos[b]
        ax.add_patch(FancyArrowPatch(anchor(x1, y1, x2, y2), anchor(x2, y2, x1, y1), arrowstyle="-|>",
                                     mutation_scale=9, shrinkA=1, shrinkB=1, linewidth=1.2, color="#333333", zorder=1))

    # MultiQC に入る辺は、線を引くと図が込み合うので、出どころの箱に印を付けて表す。
    # どの箱に印が付くかは、rule graph の辺から決まる(手では選んでいない)。
    to_report = sorted(a for a, b in edges if b == "multiqc")
    for a, b in EXTERNAL_INPUTS:
        arrow(a, b)
    for a, b in edges:
        if b != "multiqc":
            arrow(a, b)

    def box(x, y, text, kind, bold=False):
        ax.add_patch(FancyBboxPatch((x - BOX_W / 2, y - BOX_H / 2), BOX_W, BOX_H,
                                    boxstyle="round,pad=0.02,rounding_size=0.09",
                                    facecolor=COLOR[kind], edgecolor=EDGE[kind], linewidth=1.3, zorder=2))
        ax.text(x, y, text, ha="center", va="center", fontsize=8.2, zorder=3,
                fontweight="bold" if bold else "normal", linespacing=1.15)

    for _name, (text, x, y) in INPUTS.items():
        box(x, y, text, "input")
    for name, (text, kind, x, y, _members) in BOXES.items():
        box(x, y, text, kind, bold=name in ("matrix", "multiqc"))
    for name in to_report:
        x, y = pos[name]
        ax.plot([x + BOX_W / 2 - 0.05], [y + BOX_H / 2 - 0.03], marker="o", markersize=7.5, zorder=4,
                markerfacecolor=EDGE["aggregate"], markeredgecolor="white", markeredgewidth=1.0)

    handles = [
        Patch(facecolor=COLOR["input"], edgecolor=EDGE["input"], label="Input file"),
        Patch(facecolor=COLOR["reference"], edgecolor=EDGE["reference"], label="Once per reference"),
        Patch(facecolor=COLOR["sample"], edgecolor=EDGE["sample"], label="Once per sample"),
        Patch(facecolor=COLOR["aggregate"], edgecolor=EDGE["aggregate"], label="Once per run (all samples)"),
        plt.Line2D([], [], marker="o", linestyle="none", markersize=7.5, markerfacecolor=EDGE["aggregate"],
                   markeredgecolor="white", label="QC output collected by MultiQC"),
    ]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(-0.005, -0.02), fontsize=7.6, frameon=False,
              ncol=2, handlelength=1.4, columnspacing=1.2)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig1_workflow.{ext}", dpi=300)
    plt.close(fig)
    return edges, to_report, n_rule_edges, n_rules


CATEGORY = {"sample": ["fastqc", "hisat2_align", "samtools_sort", "samtools_index", "featurecounts",
                       "rseqc_infer_experiment", "rseqc_genebody_coverage", "rnaseqc"],
            "reference": ["hisat2_build", "validate_gtf", "gtf_to_bed12", "prepare_collapse_gtf", "collapse_gtf",
                          "collapse_gtf_report"],
            "aggregate": ["count_matrix", "rseqc_infer_experiment_summary", "rnaseqc_notes", "multiqc_custom_content",
                          "multiqc", "multiqc_check", "all"]}


def read_table(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def job_counts():
    """シナリオごとに {種類: ジョブ数} を返す。合計が実際に完了したジョブ数と一致することも確かめる。"""
    results = ROOT / "validation" / "results"
    owner = {rule: kind for kind, rules in CATEGORY.items() for rule in rules}
    counts = defaultdict(lambda: dict.fromkeys(CATEGORY, 0))
    for row in read_table(results / "job_counts.tsv"):
        if row["rule"] not in owner:
            raise SystemExit(f"{row['scenario']}: rule without a category: {row['rule']}")
        counts[row["scenario"]][owner[row["rule"]]] += int(row["planned_jobs"])
    for line in (results / "runs.tsv").read_text().splitlines():
        scenario, *fields = line.split("\t")
        run = dict(field.split("=") for field in fields)
        planned = sum(counts[scenario].values())
        if run["exit"] != "0" or int(run["executed_jobs"]) != planned:
            raise SystemExit(f"{scenario}: planned {planned} jobs, but the run recorded {run}")
    return counts


def core_scaling():
    """コア数ごとの (平均時間, 1 コアに対する速度比) を返す。"""
    times = defaultdict(list)
    for row in read_table(ROOT / "validation" / "results" / "V6_cores.tsv"):
        if (row["exit"], row["planned_jobs"], row["executed_jobs"], row["count_matrix_identical_to_main"]) != ("0", "67", "67", "yes"):
            raise SystemExit(f"V6: unexpected run record: {row}")
        times[int(row["cores"])].append(float(row["elapsed_s"]))
    mean = {cores: sum(v) / len(v) for cores, v in sorted(times.items())}
    return {cores: (t, mean[1] / t) for cores, t in mean.items()}, {len(v) for v in times.values()}


def figure2():
    scenarios = [
        ("V1", "Full run\n(6 samples)"),
        ("V2", "Re-run,\nno change"),
        ("V3", "Add one\nsample"),
        ("V4", "Replace one\nFASTQ pair"),
        ("V5", "Change a\ncount option"),
    ]
    counts = job_counts()
    data = [counts[run_id] for run_id, _label in scenarios]
    scaling, rounds = core_scaling()

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw={"width_ratios": [1.75, 1]})

    # (a) 部分再実行で実行されたジョブ数
    names = {"sample": "Per-sample jobs", "reference": "Reference preparation", "aggregate": "Aggregation and report"}
    bottom = [0] * len(scenarios)
    for kind in ("sample", "reference", "aggregate"):
        values = [d[kind] for d in data]
        ax.bar(range(len(scenarios)), values, bottom=bottom, color=EDGE[kind], edgecolor="white", linewidth=1.0,
               width=0.62, label=names[kind])
        for i, (v, b) in enumerate(zip(values, bottom)):
            if v >= 6:
                ax.text(i, b + v / 2, str(v), ha="center", va="center", fontsize=7.6, color="white", fontweight="bold")
        bottom = [b + v for b, v in zip(bottom, values)]
    for i, total in enumerate(bottom):
        ax.text(i, total + 1.6, f"{total} jobs", ha="center", va="bottom", fontsize=8.6, fontweight="bold", color=INK)
    ax.set_xticks(range(len(scenarios)))
    ax.set_xticklabels([label for _id, label in scenarios], fontsize=7.6)
    ax.set_ylabel("Jobs executed", fontsize=8.8)
    ax.set_ylim(0, 80)
    ax.legend(fontsize=7.6, frameon=False, loc="upper right", handlelength=1.2)
    ax.set_title("a   Jobs executed after each change", loc="left", fontsize=9.2, fontweight="bold", color=INK)

    # (b) コア数と速度比。軸は 1 つ(速度比)だけにして、時間は各点に書く。
    # コア数は 1, 2, 4, 8 と倍々なので、両方の軸を 2 倍ごとの等間隔(対数)にする。理想の直線は対角線になる。
    if len(rounds) != 1:
        raise SystemExit(f"V6: the number of runs differs between core counts: {sorted(rounds)}")
    cores = list(scaling)
    bx.set_xscale("log", base=2)
    bx.set_yscale("log", base=2)
    bx.plot([1, max(cores)], [1, max(cores)], linestyle="--", linewidth=1.2, color=MUTED, label="Ideal")
    bx.plot(cores, [scaling[c][1] for c in cores], marker="o", markersize=5.5, linewidth=2, color=INK, label="Measured")
    for c in cores:
        seconds, speedup = scaling[c]
        bx.annotate(f"{speedup:.2f}x\n{seconds:.1f} s", (c, speedup), xytext=(7, -3), textcoords="offset points",
                    ha="left", va="top", fontsize=7.6, color=INK, linespacing=1.1)
    bx.set_xticks(cores)
    bx.set_yticks(cores)
    bx.set_xticklabels([str(c) for c in cores])
    bx.set_yticklabels([str(c) for c in cores])
    bx.minorticks_off()
    bx.set_xlim(0.82, max(cores) * 1.95)
    bx.set_ylim(0.62, max(cores) * 1.2)
    bx.set_xlabel("Cores given to Snakemake", fontsize=8.8)
    bx.set_ylabel("Speedup relative to 1 core", fontsize=8.8)
    bx.legend(fontsize=7.6, frameon=False, loc="upper left", handlelength=1.8)
    bx.set_title("b   Full run on 1 to 8 cores", loc="left", fontsize=9.2, fontweight="bold", color=INK)

    for axis in (ax, bx):
        axis.tick_params(axis="both", labelsize=7.8, color="#c3c2b7")
        axis.yaxis.grid(True, color=GRID, linewidth=0.6)
        axis.set_axisbelow(True)
        for side in ("top", "right"):
            axis.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            axis.spines[side].set_color("#c3c2b7")
    ax.tick_params(axis="x", labelsize=7.6, length=0)
    fig.subplots_adjust(left=0.075, right=0.995, top=0.91, bottom=0.17, wspace=0.24)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig2_reexecution_scaling.{ext}", dpi=300)
    plt.close(fig)
    return data, scaling


if __name__ == "__main__":
    edges, to_report, n_rule_edges, n_rules = figure1()
    drawn = [e for e in edges if e[1] != "multiqc"]
    print(f"Figure 1: {n_rules} rules and {n_rule_edges} edges in the rule graph -> {len(BOXES)} boxes, "
          f"{len(drawn)} arrows between boxes, {len(to_report)} markers for edges into MultiQC, "
          f"{len(INPUTS)} inputs with {len(EXTERNAL_INPUTS)} input arrows")
    print("   arrows:", ", ".join(f"{a}>{b}" for a, b in drawn))
    print("   markers on:", ", ".join(to_report))
    data, scaling = figure2()
    for run_id, d in zip(["V1", "V2", "V3", "V4", "V5"], data):
        print(f"Figure 2a: {run_id} per-sample {d['sample']}, reference {d['reference']}, aggregate {d['aggregate']}, total {sum(d.values())}")
    for cores, (seconds, speedup) in scaling.items():
        print(f"Figure 2b: {cores} cores, mean {seconds:.2f} s, speedup {speedup:.2f}, efficiency {100 * speedup / cores:.0f}%")
