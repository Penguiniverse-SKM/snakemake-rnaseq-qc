"""テストデータの取得と検証。

config/test_data_manifest.tsv に書かれたファイルについて、
  - すでにあれば SHA-256 を照合する
  - なければ URL から取得し、SHA-256 を照合してから保存する
不一致が 1 つでもあれば、そのファイルを保存せずにエラー終了する。

標準ライブラリだけを使うので、Mac でも Ubuntu でも同じように動く。

使い方(プロジェクトのルートで):
    env -i HOME="$HOME" PATH=/usr/bin:/bin .venv/bin/python setup/fetch_test_data.py
    env -i HOME="$HOME" PATH=/usr/bin:/bin .venv/bin/python setup/fetch_test_data.py --check-only
"""

import argparse
import csv
import hashlib
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "config" / "test_data_manifest.tsv"


def sha256_of(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check-only", action="store_true",
                        help="ダウンロードせず、既存ファイルの照合だけを行う")
    args = parser.parse_args()

    failed = 0
    with open(MANIFEST, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            dest = ROOT / row["path"]
            if dest.exists():
                data, action = dest.read_bytes(), "checked"
            elif args.check_only:
                print(f"MISSING   {row['path']}")
                failed += 1
                continue
            else:
                with urllib.request.urlopen(row["url"], timeout=120) as resp:
                    data = resp.read()
                action = "downloaded"

            if sha256_of(data) != row["sha256"]:
                print(f"MISMATCH  {row['path']}  (expected {row['sha256']})")
                failed += 1
                continue

            if action == "downloaded":
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(data)
            print(f"OK        {row['path']}  ({action}, {len(data)} bytes)")

    if failed:
        print(f"\n{failed} 件の問題があります。", file=sys.stderr)
        return 1
    print("\nすべてのファイルが manifest の SHA-256 と一致しました。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
