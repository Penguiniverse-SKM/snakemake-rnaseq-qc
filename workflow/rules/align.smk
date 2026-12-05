# マッピングの rule: HISAT2 index の作成、マッピング、座標ソート、BAM index。

HISAT2 = check_tool("hisat2")
HISAT2_BUILD = check_tool("hisat2_build")
SAMTOOLS = check_tool("samtools")

# HISAT2 index は「共通の名前 + .1.ht2 〜 .8.ht2」の 8 個のファイルでできている。
# HISAT2 に渡すのは共通の名前(base)だけだが、Snakemake には 8 個すべてを教える。
HISAT2_INDEX_BASE = f"{REF_DIR}/hisat2/genome"
HISAT2_INDEX_FILES = multiext(
    HISAT2_INDEX_BASE,
    ".1.ht2", ".2.ht2", ".3.ht2", ".4.ht2", ".5.ht2", ".6.ht2", ".7.ht2", ".8.ht2",
)

# config の strandedness を HISAT2 のオプションに変換する(paired-end の場合)。
HISAT2_STRAND_OPTION = {
    "none": "",
    "forward": "--rna-strandness FR",
    "reverse": "--rna-strandness RF",
}[STRANDEDNESS]


# 参照ゲノムから HISAT2 index を作る。サンプルによらず 1 回だけ実行される。
rule hisat2_build:
    input:
        fasta=GENOME_FASTA,
    output:
        HISAT2_INDEX_FILES,
    log:
        f"{LOG}/hisat2_build/{REF_NAME}.log",
    params:
        python=PYTHON,
        hisat2_build=HISAT2_BUILD,
        base=HISAT2_INDEX_BASE,
    threads: THREADS
    shell:
        r"""
        "{params.python}" "{params.hisat2_build}" -p {threads} "{input.fasta}" "{params.base}" > "{log}" 2>&1
        """


# マッピング。サンプルごとに 1 ジョブで、R1 と R2 を同時に読む。
# HISAT2 の出力(SAM)は巨大になるので、ファイルに書かずにパイプで samtools に渡して BAM にする。
#
# --skip-read-lengths について:
#   hisat2 のラッパーは、補助スクリプト(hisat2_read_statistics.py)でリード長を調べて
#   --read-lengths として渡そうとする。これは repeat index を使うときのための情報で、
#   通常の index では結果が変わらない(同じサンプルで比較し、アラインメントの完全一致を確認済み)。
#   Homebrew 版ではこの補助スクリプトが起動できずエラーメッセージが出るので、
#   明示的に省略して、Mac と Ubuntu で同じ動作になるようにしている。
rule hisat2_align:
    input:
        r1=lambda wildcards: SAMPLES[wildcards.sample]["fastq_1"],
        r2=lambda wildcards: SAMPLES[wildcards.sample]["fastq_2"],
        index=HISAT2_INDEX_FILES,
    output:
        # temp(): これを入力に使うジョブがすべて終わったら、Snakemake が自動で削除する
        bam=temp(f"{OUT}/align/{{sample}}.unsorted.bam"),
        summary=f"{OUT}/qc/hisat2/{{sample}}.hisat2.summary.txt",
    log:
        f"{LOG}/hisat2_align/{{sample}}.log",
    params:
        hisat2=HISAT2,
        samtools=SAMTOOLS,
        base=HISAT2_INDEX_BASE,
        strand=HISAT2_STRAND_OPTION,
        extra=config["hisat2"]["extra"],
        # パイプで 2 つのプログラムが同時に動く。samtools view が 1 スレッド使うので、
        # HISAT2 には「宣言したスレッド数 - 1」を割り当てて、合計を threads に収める。
        hisat2_threads=lambda wildcards, threads: max(1, threads - 1),
    threads: THREADS
    shell:
        r"""
        ( "{params.hisat2}" -p {params.hisat2_threads} {params.strand} {params.extra} \
              --skip-read-lengths \
              --new-summary --summary-file "{output.summary}" \
              --rg-id "{wildcards.sample}" --rg "SM:{wildcards.sample}" \
              -x "{params.base}" -1 "{input.r1}" -2 "{input.r2}" \
          | "{params.samtools}" view -b -o "{output.bam}" - ) 2> "{log}"
        """


# 座標順にソートする。後続のツール(index、featureCounts、QC)は座標順を前提にする。
# 最後に quickcheck で BAM が壊れていないか(末尾まで書けているか)を確かめる。
rule samtools_sort:
    input:
        bam=f"{OUT}/align/{{sample}}.unsorted.bam",
    output:
        bam=f"{OUT}/align/{{sample}}.bam",
    log:
        f"{LOG}/samtools_sort/{{sample}}.log",
    params:
        samtools=SAMTOOLS,
        # samtools の -@ は「追加の」スレッド数なので 1 を引く
        extra_threads=lambda wildcards, threads: threads - 1,
    threads: THREADS
    shell:
        r"""
        "{params.samtools}" sort -@ {params.extra_threads} -o "{output.bam}" "{input.bam}" 2> "{log}"
        "{params.samtools}" quickcheck -v "{output.bam}" 2>> "{log}"
        """


# BAM index(.bai)を作る。染色体上の位置を指定した読み出しに必要。
rule samtools_index:
    input:
        bam=f"{OUT}/align/{{sample}}.bam",
    output:
        bai=f"{OUT}/align/{{sample}}.bam.bai",
    log:
        f"{LOG}/samtools_index/{{sample}}.log",
    params:
        samtools=SAMTOOLS,
    threads: 1
    shell:
        r"""
        "{params.samtools}" index "{input.bam}" "{output.bai}" 2> "{log}"
        """
