# QC の rule。

FASTQC = check_tool("fastqc")


def fastqc_link_name(wildcards, input):
    """FastQC に渡すときの一時的なファイル名。

    FastQC は入力ファイル名から出力ファイル名を決める
    (SRR6357070_1.fastq.gz -> SRR6357070_1_fastqc.html)。
    出力をサンプル名でそろえたいので、「サンプル名_リード」という名前の
    リンクを一時フォルダに作って、それを FastQC に読ませる。
    圧縮の有無は拡張子で判定されるので、.gz かどうかは元のファイルに合わせる。
    """
    ext = ".fastq.gz" if str(input.fastq).endswith(".gz") else ".fastq"
    return f"{wildcards.sample}_{wildcards.read}{ext}"


# 生リードの品質評価。FASTQ 1 本につき 1 ジョブ(サンプル × R1/R2)。
rule fastqc:
    input:
        fastq=get_fastq,
    output:
        html=f"{OUT}/qc/fastqc/{{sample}}_{{read}}_fastqc.html",
        zip=f"{OUT}/qc/fastqc/{{sample}}_{{read}}_fastqc.zip",
    log:
        f"{LOG}/fastqc/{{sample}}_{{read}}.log",
    params:
        fastqc=FASTQC,
        outdir=f"{OUT}/qc/fastqc",
        # 一時フォルダからリンクを張るので、元ファイルは絶対パスにしておく
        source=lambda wildcards, input: os.path.abspath(input.fastq),
        link=fastqc_link_name,
    threads: 1
    shell:
        r"""
        tmp=$(mktemp -d)
        trap 'rm -rf "$tmp"' EXIT
        ln -s "{params.source}" "$tmp/{params.link}"
        "{params.fastqc}" --threads {threads} --outdir "{params.outdir}" "$tmp/{params.link}" > "{log}" 2>&1
        """
