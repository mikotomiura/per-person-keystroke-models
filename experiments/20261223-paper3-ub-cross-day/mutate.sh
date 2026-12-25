#!/usr/bin/env bash
# 変異（conditions.md の V）: 名指しの対照が赤（終了コード 3）になることを確かめる。合成のデータだけを使う。
# 出力先を走る前に空にし、各実行に今回の実行の識別子を渡して JSON に書かせる（tau-extend と同じ門）。
set -uo pipefail
EXP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SC="$EXP_DIR/scripts"; OUT="${OUT:-$EXP_DIR/results}/mutations"; SEED="$(cat "$EXP_DIR/SEED")"
RUN_ID="${RUN_ID:?RUN_ID が要る（run.sh が渡す）}"
rm -rf "$OUT"
mkdir -p "$OUT"
PY="${PYTHON:-python3}"
run() {
  local m="$1" ctl="$2"
  "$PY" -I -X utf8 "$SC/ml.py" --selftest "$SEED" "$OUT/$m.json" --mutate "$m" --only "$ctl" --run-id "$RUN_ID" > "$OUT/$m.log" 2>&1
  echo $? > "$OUT/$m.exit"
}
run m1 P-LEAK
run m2 P-AR1
run m3 P-PRIOR
run m6 P-S
run m8 P-OTH
run m11 P-INF
run m12 P-JOINT
run m13 P-PR1
run m15 P-TAU
run y1 P-REPLAY
run y2 P-SYMPRIOR
run y3 P-SELW
run y4 P-REPLAY03
run y5 P-SYMCELL
run y6 P-ALPHAW
run m-ub1 P-UBMAP
run m-ub2 P-UBMAP
run m-ub3 P-UBSPLIT
run m-ub4 P-UBHOLD
run y7 P-MAINQ
run y8 P-SELA
