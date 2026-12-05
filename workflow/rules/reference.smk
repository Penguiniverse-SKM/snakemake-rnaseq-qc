# 参照ファイルの検証と加工。

# 検証済みの GTF。後続の rule(featureCounts など)は、元の GTF ではなくこちらを使う。
GTF_VALIDATED = f"{REF_DIR}/annotation/genes.validated.gtf"


# GTF を検証し、使えない行を除いた GTF を別ファイルとして作る。元の GTF は変更しない。
# 何行をどの理由で除いたかはレポートに記録する。自動で直せない問題があればエラーで止まる。
rule validate_gtf:
    input:
        gtf=GTF,
        fasta=GENOME_FASTA,
    output:
        gtf=GTF_VALIDATED,
        report=f"{OUT}/reference/gtf_validation_report.tsv",
    script:
        "../scripts/validate_gtf.py"


# RSeQC が要求する BED12(転写産物ごとに 1 行)。検証済み GTF から作る。
BED12 = f"{REF_DIR}/annotation/genes.bed12"


# GTF を BED12 に変換する。座標系の違い(1 始まり → 0 始まり)はスクリプトの先頭に説明がある。
rule gtf_to_bed12:
    input:
        gtf=GTF_VALIDATED,
    output:
        bed=BED12,
    log:
        f"{LOG}/gtf_to_bed12/{REF_NAME}.log",
    script:
        "../scripts/gtf_to_bed12.py"


# RNA-SeQC 2 用の Collapsed GTF を作るための中間ファイル。
# GTEx のスクリプトが読める形(gene 行あり、gene → transcript → exon の順)に整える。
GTF_FOR_COLLAPSE = f"{REF_DIR}/annotation/genes.for_collapse.gtf"


rule prepare_collapse_gtf:
    input:
        gtf=GTF_VALIDATED,
    output:
        gtf=GTF_FOR_COLLAPSE,
        report=f"{OUT}/reference/collapse_prepare_report.tsv",
    script:
        "../scripts/prepare_collapse_gtf.py"


# RNA-SeQC 2 用の Collapsed GTF(1 遺伝子 1 転写産物、遺伝子間の重なりを除いたもの)。
GTF_COLLAPSED = f"{REF_DIR}/annotation/genes.collapsed.gtf"
GTEX_COLLAPSE_SCRIPT = "workflow/scripts/external/gtex-pipeline/collapse_annotation.py"

# 遺伝子間の重なりをどの範囲で除くかを、ライブラリの鎖特異性に合わせる。
#   forward / reverse  鎖を区別できるので、同じ鎖どうしの重なりだけを除く(--stranded)
#   none               鎖を区別できないので、両鎖の重なりを除く(GTEx の既定)
COLLAPSE_STRANDED = STRANDEDNESS != "none"

# RSeQC などを入れた 2 つ目の Python 環境(.venv-qc)。GTEx のスクリプトが使うパッケージもここにある。
PYTHON_QC = check_tool("python_qc")


# GTEx の collapse_annotation.py(外部のスクリプト、内容は変更していない)を実行する。
# スクリプト自体も input に入れているので、差し替えると再実行の対象になる。
rule collapse_gtf:
    input:
        gtf=GTF_FOR_COLLAPSE,
        script=GTEX_COLLAPSE_SCRIPT,
    output:
        gtf=GTF_COLLAPSED,
    log:
        f"{LOG}/collapse_gtf/{REF_NAME}.log",
    params:
        python=PYTHON_QC,
        stranded="--stranded" if COLLAPSE_STRANDED else "",
    shell:
        r"""
        "{params.python}" "{input.script}" {params.stranded} "{input.gtf}" "{output.gtf}" > "{log}" 2>&1
        """


# 変換前後を比べて記録し、出力が RNA-SeQC 2 の条件を満たすかを検査する。
# 問題があればエラーで止まるので、検査を通った Collapsed GTF だけが後続に渡る。
COLLAPSE_REPORT = f"{OUT}/reference/collapsed_gtf_report.tsv"


rule collapse_gtf_report:
    input:
        prepared=GTF_FOR_COLLAPSE,
        collapsed=GTF_COLLAPSED,
    output:
        report=COLLAPSE_REPORT,
    params:
        stranded=COLLAPSE_STRANDED,
    script:
        "../scripts/collapse_gtf_report.py"
