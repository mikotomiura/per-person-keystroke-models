#!/usr/bin/env bash
# 論文 3 の所見を UB（別の日の記録）で確かめる（conditions.md）。場所は G-GEAR（git-bash）。データと中間は repo の外。
# 順: 入力の照合 → 取り置き（記号の前）→ 展開（取り置かない書き手だけ）→ 公開キットの selftest → 合成の対照 → 変異の門
#   → 記号化と門 P-UB → 本計算 → provenance。SELFTEST_ONLY=1 なら変異の門で止める（実データの記号を作らない）。
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
EXP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${DATA_DIR:=C:/gse-public-data}"
: "${UB_ZIP:=$DATA_DIR/UB_keystroke_dataset.zip}"
ZIP_SHA=afce922af45488b32c183c829286f712e40801ee342b47400c13233a1d794ef0   # U1（判断 42 の訂正の値）
HOLD_SHA=e1472c88e9826362ebb4ae2a9c68c46f2912fa1c7141f2f141e966f0de1373e9  # 取り置きの名簿（notes.md）
UB="$DATA_DIR/ub"
HOLD="$UB/holdout.json"
RAWDIR="$UB/raw"
OBS="$UB/obs.pkl"
RAW="$DATA_DIR/landscape/ub_cross_day_writer_values"
OUT="${OUT:-$EXP_DIR/results}"
SC="$EXP_DIR/scripts"
SEED="$(cat "$EXP_DIR/SEED")"
JOBS="${JOBS:-16}"
PY="${PYTHON:-python}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
RUN_ID="${RUN_ID:-$(date +%Y%m%dT%H%M%S)-$$}"
sha() { "$PY" -I -X utf8 -c 'import hashlib,sys;h=hashlib.sha256();f=open(sys.argv[1],"rb");[h.update(b) for b in iter(lambda:f.read(1<<20),b"")];print(h.hexdigest())' "$1"; }
[ "$SEED" = 2026122301 ] || { echo "SEED が条件の値と違う" >&2; exit 1; }
[ "$(sha "$UB_ZIP")" = "$ZIP_SHA" ] || { echo "UB の zip の SHA-256 が条件（判断 42 の訂正）と違う" >&2; exit 1; }
mkdir -p "$OUT" "$UB" "$DATA_DIR/landscape"
# 取り置き（記号の前・名前の一覧だけを読む）。名簿は SEED で決まるので、作り直して前の値と照らす
"$PY" -I -X utf8 "$SC/holdout.py" --selftest
"$PY" -I -X utf8 "$SC/holdout.py" make "$UB_ZIP" "$SEED" "$HOLD" > "$OUT/holdout_check.json"
[ "$(sha "$HOLD")" = "$HOLD_SHA" ] || { echo "取り置きの名簿の SHA-256 が notes の値と違う" >&2; exit 1; }
# 展開（取り置かない書き手の打鍵のファイルだけ）
rm -rf "$RAWDIR"
"$PY" -I -X utf8 "$SC/extract.py" "$UB_ZIP" "$ZIP_SHA" "$HOLD" "$RAWDIR" > "$OUT/extract_check.json"
# 公開キットの selftest（記号化は変えずに使う・conformance を含む）
(cd "$REPO_ROOT/papers/per-person-learning/kit/symbols" && "$PY" -I -X utf8 selftest.py > "$OUT/kit_selftest.log" 2>&1) \
  || { echo "公開キットの selftest が通らない" >&2; exit 1; }
# 合成の対照と変異の門
rm -f "$OUT/selftest.json"
"$PY" -I -X utf8 "$SC/ml.py" --selftest "$SEED" "$OUT/selftest.json" --run-id "$RUN_ID"
OUT="$OUT" RUN_ID="$RUN_ID" PYTHON="$PY" bash "$EXP_DIR/mutate.sh"
"$PY" -I -X utf8 "$SC/check_mutations.py" "$OUT/mutations" "$OUT/selftest.json" "$RUN_ID"
if [ "${SELFTEST_ONLY:-0}" = 1 ]; then echo "selftest と変異だけ（SELFTEST_ONLY=1）: $RUN_ID"; exit 0; fi
# 記号化と門 P-UB（通らなければ obs を書かずに止まる）
rm -f "$OBS" "$OUT/build_check.json" "$OUT/summary.json" "$OUT/tables.md" "$OUT/provenance.json" "$RAW".json
"$PY" -I -X utf8 "$SC/build_obs.py" "$RAWDIR" "$HOLD" "$OBS" "$OUT/build_check.json" "$JOBS"
# 本計算（書き手ごとの値は repo の外に残す・人が開いて読まない）
GSE_ML_RAW="$RAW" "$PY" -I -X utf8 "$SC/ml.py" "$OBS" "$SEED" "$OUT" "$JOBS" --run-id "$RUN_ID"
"$PY" -I -X utf8 - "$(git -C "$REPO_ROOT" rev-parse HEAD)" \
  "$(cd "$REPO_ROOT" && git status --porcelain -- experiments/20261223-paper3-ub-cross-day papers/per-person-learning/kit/symbols)" \
  "$EXP_DIR" "$REPO_ROOT" "$RUN_ID" "$OUT/provenance.json" "$JOBS" "$ZIP_SHA" "$HOLD" "$OBS" "$RAW.json" <<'PY'
import glob, hashlib, json, os, platform, sys
import numpy
head, dirty, exp, repo, run_id, out, jobs, zsha, hold, obs, raw = sys.argv[1:12]
def h(p):
    x = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            x.update(b)
    return x.hexdigest()
kit = os.path.join(repo, "papers", "per-person-learning", "kit", "symbols")
files = sorted(glob.glob(exp + "/scripts/*.py") + [exp + "/run.sh", exp + "/mutate.sh", exp + "/conditions.md", exp + "/SEED",
               kit + "/symbolizer.py", kit + "/constants.json"])
json.dump(dict(run_id=run_id, git_head=head, git_dirty_paths=[l for l in dirty.splitlines() if l],
               files_sha256={os.path.relpath(f, repo).replace(os.sep, "/"): h(f) for f in files},
               ub_zip_sha256=zsha, holdout_sha256=h(hold), obs_sha256=h(obs), writer_values_sha256=h(raw),
               jobs=int(jobs), platform=platform.platform(), python=platform.python_version(), numpy=numpy.__version__),
          open(out, "w", newline="\n"), indent=1)
PY
echo "終わり: $RUN_ID"
