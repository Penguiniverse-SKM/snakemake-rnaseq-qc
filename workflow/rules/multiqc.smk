# MultiQC: 各ツールの QC 結果を 1 つの HTML レポートにまとめる。
#
# 方針
#   - 集約するファイルはすべて rule の input に書く。MultiQC にはフォルダを渡さず、
#     その一覧(--file-list)だけを渡すので、フォルダに残った無関係なファイルは読み込まれない。
#   - 使うモジュールを --module で限定し、--require-logs で「指定したモジュールの入力が
#     1 つも見つからなければエラー」にする。
#   - 元の QC 出力は読むだけで、書き換えない。

MULTIQC_DIR = f"{OUT}/multiqc"
MULTIQC_CONFIG = "config/multiqc_config.yaml"
MULTIQC_MODULES = ["fastqc", "hisat2", "featurecounts", "rseqc", "rna_seqc", "custom_content"]
MULTIQC_CUSTOM_DIR = f"{MULTIQC_DIR}/custom_content"


# ワークフローが作った記録(鎖特異性のまとめ、RNA-SeQC の評価範囲と注意事項)を、
# MultiQC が「追加の節」として読める形式に書き直す。
rule multiqc_custom_content:
    input:
        infer_summary=f"{OUT}/qc/rseqc/infer_experiment_summary.tsv",
        scope=RNASEQC_SCOPE,
        notes=RNASEQC_NOTES,
    output:
        infer_summary=f"{MULTIQC_CUSTOM_DIR}/infer_experiment_summary_mqc.tsv",
        scope=f"{MULTIQC_CUSTOM_DIR}/rnaseqc_evaluation_scope_mqc.tsv",
        notes=f"{MULTIQC_CUSTOM_DIR}/rnaseqc_notes_mqc.html",
    script:
        "../scripts/multiqc_custom_content.py"


# レポートの作成。全サンプル・全ツールの QC ファイルを input に取る集約 rule。
#
# HOME を一時的にプロジェクト内の空のフォルダに向けて実行する。MultiQC はホームにある
# 設定ファイル(~/.multiqc_config.yaml)を自動で読むので、それに左右されないようにするため。
rule multiqc:
    input:
        fastqc=expand(f"{OUT}/qc/fastqc/{{sample}}_{{read}}_fastqc.zip", sample=SAMPLE_NAMES, read=READS),
        hisat2=expand(f"{OUT}/qc/hisat2/{{sample}}.hisat2.summary.txt", sample=SAMPLE_NAMES),
        featurecounts=expand(f"{OUT}/counts/featurecounts/{{sample}}.featureCounts.txt.summary", sample=SAMPLE_NAMES),
        rseqc_infer=expand(f"{OUT}/qc/rseqc/{{sample}}.infer_experiment.txt", sample=SAMPLE_NAMES),
        rseqc_genebody=expand(f"{OUT}/qc/rseqc/{{sample}}.geneBodyCoverage.txt", sample=SAMPLE_NAMES),
        rnaseqc=expand(f"{RNASEQC_DIR}/{{sample}}.metrics.tsv", sample=SAMPLE_NAMES),
        custom=rules.multiqc_custom_content.output,
        config=MULTIQC_CONFIG,
    output:
        report=f"{MULTIQC_DIR}/multiqc_report.html",
        data=directory(f"{MULTIQC_DIR}/multiqc_report_data"),
        file_list=f"{MULTIQC_DIR}/multiqc_file_list.txt",
    log:
        f"{LOG}/multiqc/multiqc.log",
    params:
        python=PYTHON_QC,
        modules=" ".join(f"--module {m}" for m in MULTIQC_MODULES),
        outdir=MULTIQC_DIR,
        comment=config["multiqc"]["comment"],
        home=os.path.abspath("tools/cache/multiqc_home"),
    threads: 1
    shell:
        r"""
        printf '%s\n' {input.fastqc} {input.hisat2} {input.featurecounts} {input.rseqc_infer} \
            {input.rseqc_genebody} {input.rnaseqc} {input.custom} > "{output.file_list}"
        mkdir -p "{params.home}"
        HOME="{params.home}" "{params.python}" -m multiqc \
            --file-list "{output.file_list}" {params.modules} --require-logs \
            --config "{input.config}" --comment {params.comment:q} \
            --outdir "{params.outdir}" --filename multiqc_report.html \
            --force --no-ansi > "{log}" 2>&1
        """


# レポートの検査。サンプル名がツール間で一致しているか、意図したファイルだけが読み込まれたか、
# 各節が存在するかを確かめる。問題があればエラーで止まる。
rule multiqc_check:
    input:
        report=rules.multiqc.output.report,
        data=rules.multiqc.output.data,
        file_list=rules.multiqc.output.file_list,
    output:
        check=f"{MULTIQC_DIR}/multiqc_check.tsv",
    params:
        samples=SAMPLE_NAMES,
        reads=READS,
        project_root=os.path.abspath("."),
        comment=config["multiqc"]["comment"],
    script:
        "../scripts/multiqc_check.py"
