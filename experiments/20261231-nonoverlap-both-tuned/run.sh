#!/usr/bin/env bash
# 両側の足す値を調整した比べ（conditions.md）。書き手ごとの値は repo の外（RAW）。倍率は 3 つずつ並べる。
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
D="${DATA_DIR:-C:/gse-public-data}"; RAW="$D/landscape/nonoverlap_both"; W="$D/landscape/coauthor_work_obs"; SIDE="$D/landscape/unsmoothed_residual_coauthor.json.gz"
python -I -X utf8 scripts/both.py selftest | tee results/selftest.json
for m in noalpha selw; do if python -I -X utf8 scripts/both.py selftest $m > results/mutation_$m.json; then echo "変異 $m が緑" >&2; exit 1; fi; done
for g in "1 0.01 0.03" "0.1 0.3" "3 10"; do
  p=()
  for a in $g; do mkdir -p "$RAW/a$a" "results/a$a"; ALPHA_MULT=$a nice -n 10 python -I -X utf8 scripts/both.py fit "$W" "$SIDE" "results/a$a" "$RAW/a$a" "${JOBS:-4}" & p+=($!); done
  for i in "${p[@]}"; do wait "$i"; done
done
python -I -X utf8 scripts/both.py sum "$RAW" results "$W" "$SIDE" results/summary.json | tee results/tables.txt
