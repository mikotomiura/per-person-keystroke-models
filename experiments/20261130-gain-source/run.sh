#!/usr/bin/env bash
# 得の大きさを 2 つの見方で並べる計算（conditions.md D7）。場所は HP Z2（git-bash）。Python 3.11.9・numpy 2.4.4。
# 先に Mac で門と変異（selftest.py・selftest.py --mutations）を今のコードで通し、results/ にコミットしておく。
# 順: Mac の門の照合 → P-PIN → 入力の照合 → P-REPRO-W → P と I の 40 本 → F（P-REPRO・P-G3・P-TILTRUN）→ 集計 → 読み → provenance。
# S が終わる（か止まる）まで F を回さない。書き手ごとの実データの値は repo の外（$DATA_DIR/landscape）にだけ置く。
# 途中から再開できる（複製・repro_w.json・f_status.json は種とコードのハッシュを照らして使う。値は表示しない）。
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
EXP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SC="$EXP_DIR/scripts"
TSC="$EXP_DIR/../20261104-timeseries-tau-extend/scripts"
: "${DATA_DIR:=$HOME/gse-public-data}"
COA="$DATA_DIR/landscape/coauthor_work_obs"
M0="${M0:-$DATA_DIR/landscape/null_from_shared_m0.npz}"
TAU_RAW="${TAU_RAW:-$DATA_DIR/landscape/timeseries_tau_extend_writer_values.coauthor.json}"
F_RAW="${F_RAW:-$DATA_DIR/landscape/gain_source_writer_values.json}"
OUT="${OUT:-$EXP_DIR/results}"
JOBS="${JOBS:-16}"
PY="${PYTHON:-python3}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
RUN_ID="${RUN_ID:-$(date +%Y%m%dT%H%M%S)-$$}"
# 変異の切り替え（GS_MUT）は selftest の変異の経路だけのもの。本計算では残っていれば止める（消して回さない）
[ -z "${GS_MUT:-}" ] || { echo "GS_MUT が設定されている（${GS_MUT}）。本計算は変異なしで回す: unset GS_MUT してからやり直す" >&2; exit 1; }
sha() { "$PY" -I -X utf8 -c 'import hashlib,sys;print(hashlib.sha256(open(sys.argv[1],"rb").read()).hexdigest())' "$1"; }
stamp() { echo "[$(date +%H:%M:%S)] $*"; }
mkdir -p "$OUT/replicates"
stamp "版の照合（P-REPRO・P-REPRO-W は保存時と同じ版で回す）"
VER="$("$PY" -I -c 'import sys,numpy;print(sys.version.split()[0], numpy.__version__)')"
[ "$VER" = "3.11.9 2.4.4" ] || { echo "Python と numpy の版が条件と違う: ${VER}（3.11.9 2.4.4 が要る）" >&2; exit 1; }
stamp "Mac の門と変異が今のコードで通っていること"
"$PY" -I -X utf8 - "$SC" "$OUT" <<'PY' || { echo "Mac の門（selftest.json・mutations/summary.json）が今のコードで通っていない" >&2; exit 5; }
import json, os, sys
sys.path.insert(0, sys.argv[1])
import base
o = sys.argv[2]
st = json.load(open(os.path.join(o, "selftest.json"), encoding="utf-8"))
mu = json.load(open(os.path.join(o, "mutations", "summary.json"), encoding="utf-8"))
ch = base.code_hash()
ok = st["all_passed"] and st["code_hash"] == ch and mu["all_hit"] and mu["code_hash"] == ch and len(mu["mutations"]) == 12
sys.exit(0 if ok else 5)
PY
stamp "P-PIN"
"$PY" -I -X utf8 - "$SC" > "$OUT/pin_check.json" <<'PY' || { echo "P-PIN が外れた（全体を止める）" >&2; exit 4; }
import json, sys
sys.path.insert(0, sys.argv[1])
import base
r = base.check(False)
print(json.dumps(r, indent=1, ensure_ascii=False))
sys.exit(0 if r["pin_ok"] else 4)
PY
stamp "入力の照合（tau-extend の manifest・m0 の npz）"
: "${INPUT_MANIFEST:?INPUT_MANIFEST が要る（tau-extend の manifest）}"
[ "$(sha "$INPUT_MANIFEST")" = e0163f1b48e94273a9d2e30fe6e6c76de642eae82311a6ca7c125896a3d74406 ] || { echo "manifest の SHA-256 が条件の値と違う" >&2; exit 1; }
"$PY" -I -X utf8 "$TSC/manifest.py" check "$DATA_DIR" "$INPUT_MANIFEST" > "$OUT/input_manifest_check.json"
[ "$(sha "$M0")" = a4fbe2d6ca127547c451e2887ea271d3f48277b3cf51990a1cd6d3eb14761fb4 ] || { echo "m0 の npz の SHA-256 が条件の値と違う" >&2; exit 1; }
[ -f "$TAU_RAW" ] || { echo "tau-extend の書き手ごとの値が無い: $TAU_RAW" >&2; exit 1; }
rm -f "$OUT/summary.json" "$OUT/readings.json" "$OUT/tables.md" "$OUT/provenance.json"
# S
S_GO=1
if "$PY" -I -X utf8 -c 'import json,sys;sys.path.insert(0,sys.argv[1]);import base;d=json.load(open(sys.argv[2]));sys.exit(0 if d["passed"] and d["code_hash"]==base.code_hash() else 1)' "$SC" "$OUT/repro_w.json" 2>/dev/null; then
  stamp "P-REPRO-W は通っている（再開）"
else
  stamp "P-REPRO-W（ρ = 1・g* = 3e-2・種 0 を保存済みの W と照らす）"
  set +e
  "$PY" -I -X utf8 "$SC/score.py" repro-w "$M0" "$OUT" "$JOBS" --run-id "$RUN_ID"
  rc=$?
  set -e
  if [ "$rc" = 3 ]; then S_GO=0; stamp "P-REPRO-W が外れた: S を止める（F は回す）"; elif [ "$rc" != 0 ]; then exit "$rc"; fi
fi
if [ "$S_GO" = 1 ]; then
  stamp "P と I の複製（最大 40 本）"
  set +e
  "$PY" -I -X utf8 "$SC/score.py" run "$M0" "$OUT" "$JOBS" --run-id "$RUN_ID"
  rc=$?
  set -e
  if [ "$rc" = 6 ]; then echo "種 0〜4 に削っても 24 時間を超える見積もり。止めて研究者に聞く（plan.json）" >&2; exit 6; fi
  if [ "$rc" = 7 ]; then stamp "複製で例外: S を止める（環境によるなら同じ種で 1 回だけ回し直してよい）"; elif [ "$rc" != 0 ]; then exit "$rc"; fi
fi
# F（S が終わるか止まった後）
if "$PY" -I -X utf8 -c 'import json,sys,os;sys.path.insert(0,sys.argv[1]);import base;d=json.load(open(sys.argv[2]));sys.exit(0 if d["stopped"] is None and d["code_hash"]==base.code_hash() and d["seed"]==base.SEED and d["tau_raw_sha256"]==base.sha(sys.argv[4]) and os.path.exists(sys.argv[3]) and base.sha(sys.argv[3])==d["raw_sha256"] else 1)' "$SC" "$OUT/f_status.json" "$F_RAW" "$TAU_RAW" 2>/dev/null; then
  stamp "F は済んでいる（再開）"
else
  stamp "F（P-REPRO・P-G3・P-TILTRUN を含む）"
  set +e
  "$PY" -I -X utf8 "$SC/fcore.py" run "$COA" "$TAU_RAW" "$F_RAW" "$OUT/f_status.json" "$JOBS" --run-id "$RUN_ID"
  rc=$?
  set -e
  if [ "$rc" = 3 ]; then stamp "F が門で止まった（f_status.json）"; elif [ "$rc" != 0 ]; then exit "$rc"; fi
fi
stamp "集計"
"$PY" -I -X utf8 "$SC/analyze.py" summary "$OUT" "$F_RAW" --run-id "$RUN_ID"
if command -v texcount > /dev/null; then
  stamp "読みと英文"
  "$PY" -I -X utf8 "$SC/analyze.py" read "$OUT" --run-id "$RUN_ID"
else
  stamp "texcount が無い: 読みと英文は Mac で python3 -I scripts/analyze.py read results（summary.json だけを読む）"
fi
stamp "provenance"
"$PY" -I -X utf8 - "$(git -C "$REPO_ROOT" rev-parse HEAD)" \
  "$(cd "$REPO_ROOT" && git status --porcelain -- experiments/20261130-gain-source experiments/20261113-null-from-shared experiments/20261110-per-person-sensitivity/scripts experiments/20261104-timeseries-tau-extend/scripts experiments/20261104-timeseries-tau-extend/results/summary.json)" \
  "$SC" "$RUN_ID" "$OUT/provenance.json" "$INPUT_MANIFEST" "$M0" "$JOBS" <<'PY'
import glob, hashlib, json, os, platform, sys
import numpy
head, dirty, sc, run_id, out, man, m0, jobs = sys.argv[1:9]
sys.path.insert(0, sc)
import base
h = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
exp = os.path.dirname(sc)
o = os.path.dirname(out)
P = dict(run_id=run_id, git_head=head, git_dirty_paths=[l for l in dirty.splitlines() if l], jobs=int(jobs),
         python=platform.python_version(), numpy=numpy.__version__, machine=platform.platform(),
         scripts={os.path.basename(p): h(p) for p in sorted(glob.glob(os.path.join(sc, "*.py")) + [os.path.join(sc, "pins.json")])},
         run_sh=h(os.path.join(exp, "run.sh")), conditions=h(os.path.join(exp, "conditions.md")), seed_file=h(os.path.join(exp, "SEED")),
         pin=base.check(False), code_hash=base.code_hash(), input_manifest_sha256=h(man), m0_npz_sha256=h(m0))
for f in ("repro_w.json", "plan.json", "f_status.json", "summary.json", "readings.json"):
    if os.path.exists(os.path.join(o, f)):
        P[f.replace(".json", "") + "_sha256"] = h(os.path.join(o, f))
P["replicates"] = {os.path.basename(p): h(p) for p in sorted(glob.glob(os.path.join(o, "replicates", "*.json")))}
json.dump(P, open(out, "w"), indent=1)
PY
stamp "済んだ: $RUN_ID"
