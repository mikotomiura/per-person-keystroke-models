"""読み込むコードと入力を写さずに読み込み、SHA-256 を照らす（conditions D6 P-PIN）。

第 2 の null の null.py を読み込むと、その pinned6 が sens（synth・run_synth・pinned）と tau-extend（ml・hmm2・data・hmm_b）を
自分の SHA-256 の表で照らして読み込む。ここではそれに加えて、条件の P-PIN の表を、実際に読み込んだモジュールの __file__ と
読むファイルで照らす。外れれば終了コード 4（PIN_REPORT_ONLY=1 のときは止めずに結果を返す）。
"""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.dirname(HERE)
EXPS = os.path.dirname(EXP)
ROOT = os.path.dirname(EXPS)
TAU = os.path.join(EXPS, "20261104-timeseries-tau-extend")
SENS = os.path.join(EXPS, "20261110-per-person-sensitivity")
NULL = os.path.join(EXPS, "20261113-null-from-shared")
for p in (os.path.join(NULL, "scripts"), HERE):
    if p not in sys.path:
        sys.path.insert(0, p)
import null as NL  # noqa: E402  （pinned6 → pinned2・pinned5 → sens・tau-extend）
from null import AN, DT, RS, SY, ml  # noqa: E402,F401
H = sys.modules["hmm2"]
import drift as DR  # noqa: E402

if DR.SY is not SY:
    raise SystemExit("drift.py と第 2 の null が別々の sens の synth を読み込んだ")

PIN = {
    "tau/ml.py": "93a3935cef367f1702d2aa4d51715b428945be3dd29a1962aa7aaecaaf64701c",
    "tau/hmm2.py": "d71f4c206789b2dd33e2acc1569ac69a75006be2d33de227f7f094456a3966bc",
    "tau/data.py": "dd93d58b5f942e72a89c77023237eb22f9e6cfa5849aa4e318b74990f6d182e5",
    "tau/hmm_b.py": "f86cca1fd864a29998c94c8ca451f6b5d060113ce4538f10f6d3d6d02fffff8a",
    "tau/manifest.py": "7ac76ebf0887703c65afb44066f395f8df5206395e1224870b5ef26570f1a86b",
    "sens/synth.py": "41c60dd5ec954f6d1bd526560c318f96847641533e31f3826f099fb443d64ee3",
    "sens/run_synth.py": "103ad29bcae6eee2b7c95fa117906a7098399effe494203b00775b7f2d951f5f",
    "sens/pinned.py": "02317ec7174be93aa60c18a022ba411d5652cc1f97aab7fd1c0408e254ab8006",
    "null/null.py": "4eebee382e8dd53c429bb226222818a5a265ce495e8b5cb49c5ca3e0662b4803",
    "null/calibration.json": "011b5b350d9a5ea02c6b06d6130a494d17063bb8de79d6fef268cb85a44f1fb6",
    "null/m0_fit.json": "c86493f05f913cde70ed7285c30db478f612fdf0eec6a504a3865a945b34390a",
    "null/summary.json": "e62f95651e1abedbfc88f001b3e2dffa5e888843135af8cdd969436f4c7e4850",
    "tau/summary.json": "46c60bc43ba405a59500e96d5a28b9d7234aadc19898e4d0bf9dd0d81ca0868a",
    "gs/pins.json": "0de612108f9f9905c923d03ab20fcca6c8549c78af0e6004dca738e7e38048ee",
}
NULL_CAL = os.path.join(NULL, "results", "calibration.json")
NULL_M0_FIT = os.path.join(NULL, "results", "m0_fit.json")
NULL_SUMMARY = os.path.join(NULL, "results", "summary.json")
NULL_REPS = os.path.join(NULL, "results", "replicates")
TAU_SUMMARY = os.path.join(TAU, "results", "summary.json")
PINS_JSON = os.path.join(HERE, "pins.json")
NULL_SEED = 2026111001
SEED = int(open(os.path.join(EXP, "SEED")).read().strip())  # F の読み込みの種
ALPHA = "0.03"


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def files():
    m = sys.modules
    return {"tau/ml.py": ml.__file__, "tau/hmm2.py": H.__file__, "tau/data.py": DT.__file__,
            "tau/hmm_b.py": m["hmm_b"].__file__, "tau/manifest.py": os.path.join(TAU, "scripts", "manifest.py"),
            "sens/synth.py": SY.__file__, "sens/run_synth.py": RS.__file__, "sens/pinned.py": m["pinned"].__file__,
            "null/null.py": NL.__file__, "null/calibration.json": NULL_CAL, "null/m0_fit.json": NULL_M0_FIT,
            "null/summary.json": NULL_SUMMARY, "tau/summary.json": TAU_SUMMARY, "gs/pins.json": PINS_JSON}


def saved_pins():
    return json.load(open(PINS_JSON, encoding="utf-8"))


def check(exit_on_fail=True):
    fs = files()
    got = {k: sha(p) for k, p in fs.items()}
    bad = [k for k, v in PIN.items() if got[k] != v]
    reps = {}
    for f, d in saved_pins().items():
        p = os.path.join(NULL_REPS, f)
        reps[f] = os.path.exists(p) and sha(p) == d["sha256"]
    bad += ["null/replicates/" + f for f, ok in reps.items() if not ok]
    ok = not bad and len(reps) == 35
    if not ok and exit_on_fail and os.environ.get("PIN_REPORT_ONLY") != "1":
        sys.stderr.write("P-PIN: SHA-256 が条件の値と違う: %s\n" % ", ".join(bad))
        sys.exit(4)
    return dict(pin_ok=ok, mismatched=bad, replicates_checked=len(reps),
                loaded_from={k: os.path.relpath(os.path.realpath(p), ROOT) for k, p in fs.items()})


def code_hash():
    """この試験の scripts/*.py と読み込むコードの SHA-256 を合わせたもの（再開のときに古い複製を照らす）。"""
    import glob
    h = hashlib.sha256()
    for p in sorted(glob.glob(os.path.join(HERE, "*.py"))):
        h.update(os.path.basename(p).encode() + open(p, "rb").read())
    for k, v in sorted(PIN.items()):
        h.update((k + v).encode())
    h.update(b"SEED" + open(os.path.join(EXP, "SEED"), "rb").read())
    return h.hexdigest()


def write_json(obj, path):
    tmp = path + ".tmp"
    with open(tmp, "w", newline="\n", encoding="utf-8") as f:
        json.dump(obj, f, indent=1, ensure_ascii=False)
    os.replace(tmp, path)
