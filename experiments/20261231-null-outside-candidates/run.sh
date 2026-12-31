#!/usr/bin/env bash
# 候補の外の型の合成（conditions.md）。途中で止めても、済んだ複製から続く。
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -I -X utf8 ../20261231-matched-smoothing-null/scripts/matched.py selftest | tee results/selftest.json
nice -n 10 python -I -X utf8 -u scripts/outside.py run results "${JOBS:-10}" 2>&1 | tee -a results/run.log
python -I -X utf8 scripts/outside.py report results
