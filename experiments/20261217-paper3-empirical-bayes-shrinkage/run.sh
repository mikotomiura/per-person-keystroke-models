#!/usr/bin/env bash
# τ を周辺尤度で推す経験ベイズの行（conditions.md）。場所は G-GEAR（git-bash）。
# selftest → 変異 → 入力の照合 → 当て直しと P-REPRO → 変分の下界 → 標的の予測 → 集計 → provenance。
# 書き手ごとの値は repo の外（GSE_EB_RAW）。P-REPRO が外れれば exit 5 で止まる。
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
EXP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${DATA_DIR:=$HOME/gse-public-data}"
COA="$DATA_DIR/landscape/coauthor_work_obs"
MANIFEST="$DATA_DIR/transfer_coauthor_ml/input_manifest.json"
RAW="$DATA_DIR/landscape/eb_shrinkage_writer_values.json"
TE="$EXP_DIR/../20261104-timeseries-tau-extend"
OUT="${OUT:-$EXP_DIR/results}"
SC="$EXP_DIR/scripts"
JOBS="${JOBS:-16}"
PY="${PYTHON:-python}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
RUN_ID="${RUN_ID:-$(date +%Y%m%dT%H%M%S)-$$}"
sha() { "$PY" -I -X utf8 -c 'import hashlib,sys;print(hashlib.sha256(open(sys.argv[1],"rb").read()).hexdigest())' "$1"; }
[ "$(cat "$EXP_DIR/SEED")" = 2026121701 ] || { echo "SEED が条件の値と違う" >&2; exit 1; }
for pair in hmm2.py:d71f4c206789b2dd33e2acc1569ac69a75006be2d33de227f7f094456a3966bc \
            data.py:dd93d58b5f942e72a89c77023237eb22f9e6cfa5849aa4e318b74990f6d182e5 \
            ml.py:93a3935cef367f1702d2aa4d51715b428945be3dd29a1962aa7aaecaaf64701c \
            hmm_b.py:f86cca1fd864a29998c94c8ca451f6b5d060113ce4538f10f6d3d6d02fffff8a \
            manifest.py:7ac76ebf0887703c65afb44066f395f8df5206395e1224870b5ef26570f1a86b; do
  f="${pair%%:*}"; h="${pair#*:}"
  [ "$(sha "$TE/scripts/$f")" = "$h" ] || { echo "$f の SHA-256 が条件の値と違う" >&2; exit 1; }
done
mkdir -p "$OUT"
rm -rf "$OUT/mutations" "$OUT/summary.json" "$OUT/provenance.json" "$OUT/repro_check.json" "$OUT/selftest.json" "$OUT/input_manifest_check.json" "$OUT/tables.md"
mkdir -p "$OUT/mutations"
# 合成の門と変異
"$PY" -I -X utf8 "$SC/eb.py" --selftest "$OUT/selftest.json" --run-id "$RUN_ID"
for m in e1 e2 e3 e4; do
  set +e
  "$PY" -I -X utf8 "$SC/eb.py" --selftest "$OUT/mutations/$m.json" --mutate "$m" --run-id "$RUN_ID" > "$OUT/mutations/$m.log" 2>&1
  echo $? > "$OUT/mutations/$m.exit"
  set -e
done
"$PY" -I -X utf8 "$SC/check_mutations.py" "$OUT/mutations" "$OUT/selftest.json" "$RUN_ID"
if [ "${SELFTEST_ONLY:-0}" = 1 ]; then echo "selftest と変異だけ: $RUN_ID"; exit 0; fi
# 入力の照合（tau-extend と同じ manifest）
[ "$(sha "$MANIFEST")" = e0163f1b48e94273a9d2e30fe6e6c76de642eae82311a6ca7c125896a3d74406 ] || { echo "manifest の SHA-256 が条件の値と違う" >&2; exit 1; }
"$PY" -I -X utf8 "$TE/scripts/manifest.py" check "$DATA_DIR" "$MANIFEST" > "$OUT/input_manifest_check.json"
# 本計算
set +e
GSE_EB_RAW="$RAW" "$PY" -I -X utf8 "$SC/eb.py" "$COA" "$TE/results/summary.json" "$OUT" "$JOBS" --run-id "$RUN_ID"
rc=$?
set -e
[ "$rc" = 0 ] || { echo "本計算が止まった（終了コード $rc）" >&2; exit "$rc"; }
"$PY" -I -X utf8 "$SC/report.py" "$OUT/summary.json" "$OUT/tables.md"
"$PY" -I -X utf8 - "$(git -C "$REPO_ROOT" rev-parse HEAD)" \
  "$(cd "$REPO_ROOT" && git status --porcelain -- experiments/20261217-paper3-empirical-bayes-shrinkage/scripts experiments/20261217-paper3-empirical-bayes-shrinkage/run.sh experiments/20261217-paper3-empirical-bayes-shrinkage/conditions.md experiments/20261217-paper3-empirical-bayes-shrinkage/SEED experiments/20261104-timeseries-tau-extend/scripts experiments/20261104-timeseries-tau-extend/results/summary.json)" \
  "$EXP_DIR" "$TE" "$RUN_ID" "$JOBS" "$MANIFEST" "$RAW" "$OUT/provenance.json" <<'PY'
import glob, hashlib, json, os, platform, sys
import numpy, scipy
head, dirty, exp, te, run_id, jobs, manifest, raw, out = sys.argv[1:10]
h = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
json.dump(dict(run_id=run_id, git_head=head, git_dirty_paths=[l for l in dirty.splitlines() if l],
               scripts_sha256={os.path.basename(p): h(p) for p in sorted(glob.glob(os.path.join(exp, "scripts", "*.py")))},
               tau_extend_sha256={f: h(os.path.join(te, "scripts", f)) for f in ("hmm2.py", "data.py", "ml.py", "hmm_b.py", "manifest.py")},
               tau_extend_summary_sha256=h(os.path.join(te, "results", "summary.json")),
               run_sh_sha256=h(os.path.join(exp, "run.sh")), conditions_sha256=h(os.path.join(exp, "conditions.md")),
               input_manifest_sha256=h(manifest), raw_values_sha256=h(raw), jobs=int(jobs),
               python=sys.version.split()[0], numpy=numpy.__version__, scipy=scipy.__version__, platform=platform.platform()),
          open(out, "w"), indent=1)
PY
echo "完了: $RUN_ID"
