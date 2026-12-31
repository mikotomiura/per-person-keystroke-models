#!/usr/bin/env bash
# 追加: 主な符号化（o）で相手を調整する（conditions.md の追加）。CoAuthor だけ。
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
D="${DATA_DIR:-C:/gse-public-data}"; RAW="$D/landscape/nonoverlap_tuned"
nice -n 10 python -I -X utf8 ../20261107-unsmoothed-residual-check/scripts/fit.py coauthor o "$D/landscape/coauthor_work_obs" - 2026110401 results "$RAW" "${JOBS:-4}"
COL=o DS=coauthor python -I -X utf8 scripts/tuned.py run "$RAW" results "$D/landscape" "$D/landscape/coauthor_work_obs" "$D/cs1/work2021_obs" results/summary_o.json | tee results/tables_o.txt
