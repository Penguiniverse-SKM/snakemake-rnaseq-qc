# 全 rule で共通に使う変数・関数と、起動時の検査。
# ここに書いた内容は、dry-run を含めて Snakemake の起動時に毎回実行される。

import csv
import os
import re
import sys

from snakemake.exceptions import WorkflowError

# ---------------------------------------------------------------------------
# 起動時の検査 1: Conda が見える環境で起動されていないか
# ---------------------------------------------------------------------------
# ./smk 経由なら環境変数は空になっている。直接 snakemake を呼ぶと Conda の
# PATH や CONDA_* 変数が残るので、ここで止める。
CONDA_WORDS = ("conda", "mamba", "miniforge")


def looks_like_conda(text):
    """文字列に Conda 系の名前が含まれていれば True。"""
    return any(word in text.lower() for word in CONDA_WORDS)


_leaks = [f"環境変数 {k}" for k in os.environ if k.startswith(("CONDA_", "MAMBA_"))]
_leaks += [f"PATH の {p}" for p in os.environ.get("PATH", "").split(os.pathsep) if looks_like_conda(p)]
if _leaks:
    raise WorkflowError(
        "Conda が見える環境で起動されています(" + "、".join(_leaks[:3]) + " など)。"
        "プロジェクトのルートで ./smk を使って起動してください。"
    )


# ---------------------------------------------------------------------------
# 起動時の検査 2: 外部ツールのパス
# ---------------------------------------------------------------------------
def check_tool(name):
    """config の tools.<name> を検査して、そのパスを返す。

    - 設定されていること
    - 実体(リンクをたどった先)が存在して実行できること
    - 設定したパスにも実体のパスにも Conda 系の名前が含まれないこと
    """
    path = config.get("tools", {}).get(name)
    if not path:
        raise WorkflowError(f"ツール '{name}' のパスが設定されていません(config/tools.{OS_NAME}.yaml)。")
    real = os.path.realpath(path)
    if not (os.path.isfile(real) and os.access(real, os.X_OK)):
        raise WorkflowError(f"ツール '{name}' が見つからないか実行できません: {path}")
    if looks_like_conda(path) or looks_like_conda(real):
        raise WorkflowError(f"ツール '{name}' が Conda 由来のパスを指しています: {path} -> {real}")
    # 相対パスで書かれていても、どのフォルダから実行しても同じものを指すように絶対パスで返す
    return os.path.abspath(path)


# ---------------------------------------------------------------------------
# 出力先
# ---------------------------------------------------------------------------
OUT = config["outdir"]
LOG = config["logdir"]


# ---------------------------------------------------------------------------
# 参照ファイルと共通の設定値
# ---------------------------------------------------------------------------
REF_NAME = config["reference"]["name"]
GENOME_FASTA = config["reference"]["fasta"]
GTF = config["reference"]["gtf"]
# 参照ファイルから作る派生ファイル(index など)の置き場。参照ごとにフォルダを分ける。
REF_DIR = f"resources/{REF_NAME}"

THREADS = int(config["threads"])

STRANDEDNESS = config["strandedness"]
if STRANDEDNESS not in ("none", "forward", "reverse"):
    raise WorkflowError(
        f"config の strandedness は none / forward / reverse のいずれかにしてください(現在: '{STRANDEDNESS}')。"
    )

# Snakemake を動かしている Python(.venv のもの)。Python スクリプト形式のツールを起動するときに使う。
PYTHON = sys.executable


# ---------------------------------------------------------------------------
# サンプル表の読み込み
# ---------------------------------------------------------------------------
# SAMPLES は「サンプル名 -> その行の内容(辞書)」の辞書になる。
#   SAMPLES["WT_REP1"]["fastq_1"]  ->  "data/test/fastq/SRR6357070_1.fastq.gz"
def load_samples(path):
    samples = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            name = row["sample"]
            if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name):
                raise WorkflowError(f"サンプル名に使えない文字があります: '{name}'(英数字と _ . - のみ)")
            if name in samples:
                raise WorkflowError(f"サンプル名が重複しています: '{name}'")
            if not row.get("fastq_1") or not row.get("fastq_2"):
                raise WorkflowError(f"サンプル '{name}' の fastq_1 / fastq_2 が空です(現在は paired-end のみ対応)。")
            samples[name] = row
    if not samples:
        raise WorkflowError(f"サンプル表が空です: {path}")
    return samples


SAMPLES = load_samples(config["samples"])
SAMPLE_NAMES = list(SAMPLES)

# paired-end の 2 本のリード。samples.tsv の列名との対応もここで決める。
READS = ["R1", "R2"]
READ_COLUMN = {"R1": "fastq_1", "R2": "fastq_2"}


# ---------------------------------------------------------------------------
# wildcard が取りうる値の制限
# ---------------------------------------------------------------------------
# サンプル名に "_" が含まれるので、"WT_REP1_R1_fastqc.zip" のようなファイル名を
# {sample}_{read} に分けるとき、区切り位置が一意に決まらない。
# 取りうる値を列挙しておくと、Snakemake が迷わなくなる。
wildcard_constraints:
    sample="|".join(re.escape(s) for s in SAMPLE_NAMES),
    read="|".join(READS),


# ---------------------------------------------------------------------------
# input 関数
# ---------------------------------------------------------------------------
def get_fastq(wildcards):
    """{sample} と {read} から、samples.tsv に書かれた FASTQ のパスを返す。"""
    return SAMPLES[wildcards.sample][READ_COLUMN[wildcards.read]]
