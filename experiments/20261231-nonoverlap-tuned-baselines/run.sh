#!/usr/bin/env bash
# 重ならない窓で相手を調整した比べ（conditions.md）。書き手ごとの値は repo の外（RAW）。
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
D="${DATA_DIR:-C:/gse-public-data}"; RAW="$D/landscape/nonoverlap_tuned"; OLD=../20261107-unsmoothed-residual-check/scripts; mkdir -p "$RAW"
python -I -X utf8 scripts/tuned.py selftest | tee results/selftest.json
for m in selw norm; do if python -I -X utf8 scripts/tuned.py selftest $m > results/mutation_$m.json; then echo "変異 $m が緑" >&2; exit 1; fi; done
for ds in coauthor cs1; do
  if [ $ds = coauthor ]; then w="$D/landscape/coauthor_work_obs"; else w="$D/cs1/work2021_obs"; fi
  nice -n 10 python -I -X utf8 $OLD/fit.py $ds n "$w" "$D/landscape/unsmoothed_residual_$ds.json.gz" 2026110401 results "$RAW" "${JOBS:-4}"
done
python -I -X utf8 scripts/tuned.py run "$RAW" results "$D/landscape" "$D/landscape/coauthor_work_obs" "$D/cs1/work2021_obs" results/summary.json | tee results/tables.txt
