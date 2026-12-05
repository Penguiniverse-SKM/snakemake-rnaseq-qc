# RNA-SeQC 2 によるマッピング後の QC(エクソン率、遺伝子検出数、カバレッジの偏りなど)。
#
# 位置づけ: QC 専用。RNA-SeQC も遺伝子ごとのカウント(.gct)を出力するが、これは補助情報で、
# 発現量の count matrix は featureCounts の結果から作ったものを使う。

RNASEQC = check_tool("rnaseqc")

# config の strandedness を RNA-SeQC の --stranded に変換する。
#   RF  read1 が転写産物と逆向き(dUTP 法など) = reverse
#   FR  read1 が転写産物と同じ向き             = forward
# Collapsed GTF を作るときの --stranded(reference.smk)も同じ config 値から決めている。
# 両者がずれると、逆鎖の遺伝子にリードが付いてしまうので、必ず同じ値から導出する。
RNASEQC_STRAND_OPTION = {"none": "", "forward": "--stranded FR", "reverse": "--stranded RF"}[STRANDEDNESS]

_rq = config["rnaseqc"]

# 実行時に渡すオプション。ログへの記録と実際のコマンドの両方で、この 1 つの文字列を使う。
#   --coverage  遺伝子ごとのカバレッジ表(.coverage.tsv)も出力する。
#               カバレッジ指標が何個の遺伝子に基づくかを記録するために使う。
RNASEQC_OPTIONS = " ".join(
    part for part in [
        f"--mapping-quality {_rq['mapping_quality']}",
        f"--base-mismatch {_rq['base_mismatch']}",
        f"--coverage-mask {_rq['coverage_mask']}",
        f"--gene-length {_rq['gene_length']}",
        f"--offset {_rq['offset']}",
        f"--window-size {_rq['window_size']}",
        f"--detection-threshold {_rq['detection_threshold']}",
        RNASEQC_STRAND_OPTION,
        "--coverage",
        _rq["extra"],
    ] if part
)

RNASEQC_DIR = f"{OUT}/qc/rnaseqc"


# サンプルごとに 1 ジョブ。BAM を先頭から順に読むので、BAM index(.bai)は使わない。
# input に Collapsed GTF の検査レポートを入れているのは、検査を通った Collapsed GTF だけを使うため。
rule rnaseqc:
    input:
        bam=f"{OUT}/align/{{sample}}.bam",
        gtf=GTF_COLLAPSED,
        gtf_checked=COLLAPSE_REPORT,
    output:
        metrics=f"{RNASEQC_DIR}/{{sample}}.metrics.tsv",          # MultiQC が読む
        coverage=f"{RNASEQC_DIR}/{{sample}}.coverage.tsv",        # 遺伝子ごとのカバレッジ
        exon_cv=f"{RNASEQC_DIR}/{{sample}}.exon_cv.tsv",
        gene_reads=f"{RNASEQC_DIR}/{{sample}}.gene_reads.gct",    # 以下は補助情報(count matrix には使わない)
        gene_fragments=f"{RNASEQC_DIR}/{{sample}}.gene_fragments.gct",
        gene_tpm=f"{RNASEQC_DIR}/{{sample}}.gene_tpm.gct",
        exon_reads=f"{RNASEQC_DIR}/{{sample}}.exon_reads.gct",
    log:
        f"{LOG}/rnaseqc/{{sample}}.log",
    params:
        rnaseqc=RNASEQC,
        outdir=RNASEQC_DIR,
        options=RNASEQC_OPTIONS,
    threads: 1
    shell:
        r"""
        {{
            echo "program: $("{params.rnaseqc}" --version)"
            echo "gtf: {input.gtf}"
            echo "bam: {input.bam}"
            echo "options: --sample {wildcards.sample} {params.options}"
            echo "note: every option is passed explicitly. --offset and --gene-length use the values documented in the RNA-SeQC help and Metrics.md (150 and 600); when these options are omitted, RNA-SeQC 2.4.2 actually uses 0 and 200 (see its source, RNASeQC.cpp)."
        }} > "{log}"
        "{params.rnaseqc}" "{input.gtf}" "{input.bam}" "{params.outdir}" \
            --sample "{wildcards.sample}" {params.options} >> "{log}" 2>&1
        """


# 全サンプルの結果を検査し、評価対象の遺伝子数と、解釈上の注意事項を別ファイルに記録する。
# metrics.tsv は書き換えない。説明できない NaN や範囲外の値があればエラーで止まる。
RNASEQC_NOTES = f"{RNASEQC_DIR}/rnaseqc_interpretation_notes.md"
RNASEQC_SCOPE = f"{RNASEQC_DIR}/rnaseqc_evaluation_scope.tsv"


rule rnaseqc_notes:
    input:
        metrics=expand(f"{RNASEQC_DIR}/{{sample}}.metrics.tsv", sample=SAMPLE_NAMES),
        coverage=expand(f"{RNASEQC_DIR}/{{sample}}.coverage.tsv", sample=SAMPLE_NAMES),
        gtf=GTF_COLLAPSED,
    output:
        scope=RNASEQC_SCOPE,
        notes=RNASEQC_NOTES,
    params:
        samples=SAMPLE_NAMES,
        settings=config["rnaseqc"],
        options=RNASEQC_OPTIONS,
        strandedness=STRANDEDNESS,
    script:
        "../scripts/rnaseqc_notes.py"
