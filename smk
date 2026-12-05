#!/usr/bin/env bash
# Snakemake を「きれいな環境」で実行するためのラッパー。
#
# 通常のシェルには Conda の PATH や CONDA_* 環境変数が入っている。
# `env -i` で環境変数をいったん空にし、必要なものだけを渡すことで、
# Conda 由来の Python・実行ファイルが意図せず使われるのを防ぐ。
#
# 使い方:  ./smk <snakemake の引数>      例) ./smk -n
#          別フォルダから呼んでもよい      例) ../smk --cores 1
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [ ! -x "$ROOT/.venv/bin/snakemake" ]; then
    echo "ERROR: $ROOT/.venv に Snakemake がありません。README の環境構築を先に行ってください。" >&2
    exit 1
fi

# 一時ファイルとキャッシュの置き場(プロジェクト内)を用意しておく
mkdir -p "$ROOT/tools/tmp" "$ROOT/tools/cache"

# PATH は「venv」と「OS 標準のコマンド」だけ。Mac と Ubuntu で共通。
# 外部の解析ツールは Phase 2 で config からパスを指定する。
exec env -i \
    HOME="$HOME" \
    LANG="${LANG:-en_US.UTF-8}" \
    TERM="${TERM:-dumb}" \
    PATH="$ROOT/.venv/bin:/usr/bin:/bin" \
    XDG_CACHE_HOME="$ROOT/tools/cache" \
    MPLCONFIGDIR="$ROOT/tools/cache/matplotlib" \
    TMPDIR="$ROOT/tools/tmp" \
    "$ROOT/.venv/bin/snakemake" "$@"
# XDG_CACHE_HOME: Snakemake のキャッシュをホームではなくプロジェクト内に置かせる。
# MPLCONFIGDIR:   matplotlib(RSeQC が使う)の設定・キャッシュも同じくプロジェクト内に。
# TMPDIR:         一時ファイルの置き場。
