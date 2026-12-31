#!/usr/bin/env bash
# 平滑をそろえた比べの帰無（conditions.md）。G-GEAR（git-bash）。途中で止めても、済んだ複製から続く。
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
M0="${M0:-C:/gse-public-data/landscape/null_from_shared_m0.npz}"
python -I -X utf8 scripts/matched.py selftest | tee results/selftest.json
for m in prior self selw sign; do
  if python -I -X utf8 scripts/matched.py selftest --mutate "$m" > "results/mutation_$m.json"; then
    echo "変異 $m が緑" >&2; exit 1
  fi
done
nice -n 10 python -I -X utf8 -u scripts/matched.py run "$M0" results/m0_fit.json results "${JOBS:-10}" 2>&1 | tee -a results/run.log
python -I -X utf8 scripts/matched.py report results
