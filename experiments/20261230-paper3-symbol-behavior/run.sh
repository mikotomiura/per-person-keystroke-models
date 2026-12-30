#!/usr/bin/env bash
# conditions.md の集計。自己検査 → 本計算。乱数は使わない（SEED なし）。集計だけを results/ に書く。
set -euo pipefail
EXP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${DATA_DIR:=$HOME/gse-public-data}"
PY="${PYTHON:-python}"
"$PY" -X utf8 -I "$EXP_DIR/scripts/behavior.py" --selftest
"$PY" -X utf8 -I "$EXP_DIR/scripts/behavior.py" "$DATA_DIR/landscape/coauthor_work_obs" "$EXP_DIR/results/summary.json"
