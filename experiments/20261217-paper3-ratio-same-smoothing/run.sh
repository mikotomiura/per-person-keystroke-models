#!/usr/bin/env bash
# 得と残りの比を同じ平滑どうしで出す（conditions.md）。場所は G-GEAR（git-bash）。
# selftest → 変異 → 入力の照合 → 当て直しと P-REPRO → 比と区間 → provenance。
# 書き手ごとの値は repo の外（VALS）。P-REPRO が外れれば exit 5 で止まる。
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
EXP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${DATA_DIR:=$HOME/gse-public-data}"
COA="$DATA_DIR/landscape/coauthor_work_obs"
MANIFEST="$DATA_DIR/transfer_coauthor_ml/input_manifest.json"
VALS="${VALS:-$DATA_DIR/landscape/ratio_same_smoothing_values.pkl}"
TE="$EXP_DIR/../20261104-timeseries-tau-extend"
SYMD="$EXP_DIR/../20261112-selection-split-and-smoothing"
OUT="${OUT:-$EXP_DIR/results}"
SC="$EXP_DIR/scripts"
JOBS="${JOBS:-16}"
PY="${PYTHON:-python}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
RUN_ID="${RUN_ID:-$(date +%Y%m%dT%H%M%S)-$$}"
sha() { "$PY" -I -X utf8 -c 'import hashlib,sys;print(hashlib.sha256(open(sys.argv[1],"rb").read()).hexdigest())' "$1"; }
[ "$(cat "$EXP_DIR/SEED")" = 2026121702 ] || { echo "SEED が条件の値と違う" >&2; exit 1; }
for pair in sym.py:89af1834356255c319c1b45b9b43e7995942692ce51a2ec90525718ea69e2a0d \
            compute.py:df2dcb291eb8b385d3d1c4492f40d60764c8132d725c66cd467ca3ccc1ecbd6b \
            ab.py:6eb301ac3257083793056d098afb598b898aee0e1ce0f095a1a2d2f96b7508f0 \
            pinned4.py:fbc19b1e394147b48d9f209911ce84029600455046abd33bc2f71684d50c6b2c; do
  f="${pair%%:*}"; h="${pair#*:}"
  [ "$(sha "$SYMD/scripts/$f")" = "$h" ] || { echo "$f の SHA-256 が条件の値と違う" >&2; exit 1; }
done
mkdir -p "$OUT"
rm -rf "$OUT/mutations" "$OUT/summary.json" "$OUT/tables.md" "$OUT/provenance.json" "$OUT/repro_check.json" \
       "$OUT/selftest.json" "$OUT/input_manifest_check.json" "$OUT/timing.json"
mkdir -p "$OUT/mutations"
# 合成の門と変異
"$PY" -I -X utf8 "$SC/ratio.py" --selftest "$OUT/selftest.json" --run-id "$RUN_ID"
for m in z1 z2 z3 z4 z5; do
  set +e
  "$PY" -I -X utf8 "$SC/ratio.py" --selftest "$OUT/mutations/$m.json" --mutate "$m" --run-id "$RUN_ID" > "$OUT/mutations/$m.log" 2>&1
  echo $? > "$OUT/mutations/$m.exit"
  set -e
done
"$PY" -I -X utf8 "$SC/check_mutations.py" "$OUT/mutations" "$OUT/selftest.json" "$RUN_ID"
if [ "${SELFTEST_ONLY:-0}" = 1 ]; then echo "selftest と変異だけ: $RUN_ID"; exit 0; fi
# 入力の照合（tau-extend と同じ manifest）
[ "$(sha "$MANIFEST")" = e0163f1b48e94273a9d2e30fe6e6c76de642eae82311a6ca7c125896a3d74406 ] || { echo "manifest の SHA-256 が条件の値と違う" >&2; exit 1; }
"$PY" -I -X utf8 "$TE/scripts/manifest.py" check "$DATA_DIR" "$MANIFEST" > "$OUT/input_manifest_check.json"
# 本計算（書く値の場所を確かめてから消す）
[ ! -d "$VALS" ] || { echo "VALS がディレクトリを指している" >&2; exit 1; }
rm -f -- "$VALS"
set +e
"$PY" -I -X utf8 "$SC/ratio.py" "$COA" "$OUT" "$VALS" "$JOBS" --run-id "$RUN_ID"
rc=$?
set -e
[ "$rc" = 0 ] || { echo "本計算が止まった（終了コード $rc）" >&2; exit "$rc"; }
"$PY" -I -X utf8 - "$(git -C "$REPO_ROOT" rev-parse HEAD)" \
  "$(cd "$REPO_ROOT" && git status --porcelain -- experiments/20261217-paper3-ratio-same-smoothing/scripts experiments/20261217-paper3-ratio-same-smoothing/run.sh experiments/20261217-paper3-ratio-same-smoothing/conditions.md experiments/20261217-paper3-ratio-same-smoothing/SEED experiments/20261112-selection-split-and-smoothing/scripts experiments/20261106-tau-mode-candidate/scripts)" \
  "$EXP_DIR" "$SYMD" "$RUN_ID" "$JOBS" "$MANIFEST" "$VALS" "$OUT/provenance.json" <<'PY'
import glob, hashlib, json, os, platform, sys
import numpy, scipy
head, dirty, exp, symd, run_id, jobs, manifest, vals, out = sys.argv[1:10]
h = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
sys.path.insert(0, os.path.join(symd, "scripts"))
import pinned4
json.dump(dict(run_id=run_id, git_head=head, git_dirty_paths=[l for l in dirty.splitlines() if l],
               scripts_sha256={os.path.basename(p): h(p) for p in sorted(glob.glob(os.path.join(exp, "scripts", "*.py")))},
               sym_scripts_sha256={f: h(os.path.join(symd, "scripts", f)) for f in ("sym.py", "compute.py", "ab.py", "pinned4.py")},
               mode_pinned=pinned4.hashes(), sym_summary_sha256=h(os.path.join(symd, "results", "sym_summary.json")),
               run_sh_sha256=h(os.path.join(exp, "run.sh")), conditions_sha256=h(os.path.join(exp, "conditions.md")),
               input_manifest_sha256=h(manifest), values_sha256=h(vals), jobs=int(jobs),
               python=sys.version.split()[0], numpy=numpy.__version__, scipy=scipy.__version__, platform=platform.platform()),
          open(out, "w"), indent=1)
PY
echo "完了: $RUN_ID"
