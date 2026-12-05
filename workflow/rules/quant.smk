# 定量の rule: featureCounts(サンプルごと)と count matrix の作成(全サンプルの集約)。

FEATURECOUNTS = check_tool("featurecounts")

# config の strandedness を featureCounts の -s に変換する。
#   0 = 鎖を区別しない、1 = リードと同じ向き、2 = 逆向き(dUTP 法など)
FEATURECOUNTS_STRAND = {"none": 0, "forward": 1, "reverse": 2}[STRANDEDNESS]

# paired-end をフラグメント(リードペア)単位で数える指定。
#   -p                 入力が paired-end であることを伝える
#   --countReadPairs   リード 1 本ずつではなく、ペアを 1 と数える
# 現在は paired-end だけに対応しているので固定にしている。
FEATURECOUNTS_PAIRED = "-p --countReadPairs"


# 遺伝子ごとのリード数を数える。サンプルごとに 1 ジョブ。
# 出力は 2 つ: カウント表と、割り当て結果の集計(.summary、MultiQC が読む)。
rule featurecounts:
    input:
        bam=f"{OUT}/align/{{sample}}.bam",
        gtf=GTF_VALIDATED,
    output:
        counts=f"{OUT}/counts/featurecounts/{{sample}}.featureCounts.txt",
        summary=f"{OUT}/counts/featurecounts/{{sample}}.featureCounts.txt.summary",
    log:
        f"{LOG}/featurecounts/{{sample}}.log",
    params:
        featurecounts=FEATURECOUNTS,
        paired=FEATURECOUNTS_PAIRED,
        strand=FEATURECOUNTS_STRAND,
        feature_type=config["featurecounts"]["feature_type"],
        attribute=config["featurecounts"]["attribute"],
        extra=config["featurecounts"]["extra"],
    threads: THREADS
    shell:
        r"""
        "{params.featurecounts}" -T {threads} {params.paired} -s {params.strand} \
            -t "{params.feature_type}" -g "{params.attribute}" {params.extra} \
            -a "{input.gtf}" -o "{output.counts}" "{input.bam}" > "{log}" 2>&1
        """


# 全サンプルのカウントを 1 つの表にまとめる。
# input の並びと params.samples の並びは、どちらも SAMPLE_NAMES(サンプル表の順)から作る。
rule count_matrix:
    input:
        counts=expand(f"{OUT}/counts/featurecounts/{{sample}}.featureCounts.txt", sample=SAMPLE_NAMES),
    output:
        matrix=f"{OUT}/counts/count_matrix.tsv",
    log:
        f"{LOG}/count_matrix/count_matrix.log",
    params:
        samples=SAMPLE_NAMES,
    script:
        "../scripts/count_matrix.py"
