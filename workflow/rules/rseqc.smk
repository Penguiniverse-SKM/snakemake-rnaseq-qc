# RSeQC によるマッピング後の QC。使うのは 2 つのスクリプトだけ。
#   infer_experiment.py     ライブラリの鎖特異性(strandedness)を実測する
#   geneBody_coverage.py    転写産物の 5' 側から 3' 側までのカバレッジの偏りを調べる
#
# どちらもサンプルごとに 1 ジョブ。実行には .venv-qc の Python を使う。

RSEQC_INFER_EXPERIMENT = check_tool("rseqc_infer_experiment")
RSEQC_GENEBODY_COVERAGE = check_tool("rseqc_genebody_coverage")


# 鎖特異性の実測。
# 遺伝子の向きが分かっている領域にマップされたリードについて、リードの向きと遺伝子の向きの
# 関係を集計する。BAM を先頭から順に読むだけなので、BAM index(.bai)は使わない。
#
# 出力は 2 つ:
#   txt      スクリプトの標準出力そのまま(MultiQC が読む)
#   sampled  集計に使われたリード数(スクリプトが標準エラーに出す 1 行を取り出したもの)
rule rseqc_infer_experiment:
    input:
        bam=f"{OUT}/align/{{sample}}.bam",
        bed=BED12,
    output:
        txt=f"{OUT}/qc/rseqc/{{sample}}.infer_experiment.txt",
        sampled=f"{OUT}/qc/rseqc/{{sample}}.infer_experiment.sampled_reads.txt",
    log:
        f"{LOG}/rseqc_infer_experiment/{{sample}}.log",
    params:
        python=PYTHON_QC,
        script=RSEQC_INFER_EXPERIMENT,
        sample_size=config["rseqc"]["infer_experiment"]["sample_size"],
        mapq=config["rseqc"]["infer_experiment"]["mapq"],
    threads: 1
    shell:
        r"""
        "{params.python}" "{params.script}" -i "{input.bam}" -r "{input.bed}" \
            -s {params.sample_size} -q {params.mapq} > "{output.txt}" 2> "{log}"
        grep "usable reads were sampled" "{log}" > "{output.sampled}"
        """


# 全サンプルの結果を 1 つの表にまとめ、config の strandedness と比べて記録する。
# 食い違っていてもエラーにはせず、config も変更しない(判断は人が行う)。
rule rseqc_infer_experiment_summary:
    input:
        txt=expand(f"{OUT}/qc/rseqc/{{sample}}.infer_experiment.txt", sample=SAMPLE_NAMES),
        sampled=expand(f"{OUT}/qc/rseqc/{{sample}}.infer_experiment.sampled_reads.txt", sample=SAMPLE_NAMES),
    output:
        tsv=f"{OUT}/qc/rseqc/infer_experiment_summary.tsv",
    params:
        samples=SAMPLE_NAMES,
        configured=STRANDEDNESS,
        sample_size=config["rseqc"]["infer_experiment"]["sample_size"],
        mapq=config["rseqc"]["infer_experiment"]["mapq"],
    script:
        "../scripts/infer_experiment_summary.py"


# 遺伝子本体のカバレッジ。
# 各転写産物を 5' 端から 3' 端まで 100 等分し、位置ごとのリードの深さを全転写産物で合計する。
# 染色体上の位置を指定して読むので、BAM index(.bai)が必要。
#
# --skip-plot: 数値(.txt)と R のコード(.r)だけを出力し、R は実行しない。図は MultiQC が描く。
#
# このスクリプトは、実行したフォルダに log.txt という固定の名前で追記する。
# 複数のジョブが同時に動くと混ざるので、ジョブごとの一時フォルダに移動してから実行する。
# フォルダを移動するため、入出力は絶対パスで渡す。
rule rseqc_genebody_coverage:
    input:
        bam=f"{OUT}/align/{{sample}}.bam",
        bai=f"{OUT}/align/{{sample}}.bam.bai",
        bed=BED12,
    output:
        txt=f"{OUT}/qc/rseqc/{{sample}}.geneBodyCoverage.txt",
        r=f"{OUT}/qc/rseqc/{{sample}}.geneBodyCoverage.r",
    log:
        f"{LOG}/rseqc_genebody_coverage/{{sample}}.log",
    params:
        python=PYTHON_QC,
        script=RSEQC_GENEBODY_COVERAGE,
        min_length=config["rseqc"]["genebody_coverage"]["min_length"],
        bam=lambda wildcards, input: os.path.abspath(input.bam),
        bed=lambda wildcards, input: os.path.abspath(input.bed),
        prefix=lambda wildcards: os.path.abspath(f"{OUT}/qc/rseqc/{wildcards.sample}"),
    threads: 1
    shell:
        r"""
        tmp=$(mktemp -d)
        trap 'rm -rf "$tmp"' EXIT
        ( cd "$tmp" && "{params.python}" "{params.script}" -i "{params.bam}" -r "{params.bed}" \
              -l {params.min_length} -o "{params.prefix}" --skip-plot ) > "{log}" 2>&1
        """
