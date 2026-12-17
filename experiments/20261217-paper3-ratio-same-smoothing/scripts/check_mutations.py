"""変異の門: 変異なしの selftest が全て通り、各変異で名指しの対照が赤になる（conditions.md D6）。"""
import json
import os
import sys

NAMED = {"z1": "P-REPLAY", "z2": "P-REPLAY03", "z3": "P-SELW", "z4": "P-RATIO", "z5": "P-EXCL"}


def main(mdir, base, run_id):
    b = json.load(open(base, encoding="utf-8"))
    bad = []
    if not b["passed"] or b["run_id"] != run_id:
        bad.append("base")
    for m, ctl in NAMED.items():
        p = os.path.join(mdir, m + ".json")
        ex = os.path.join(mdir, m + ".exit")
        if not os.path.exists(p) or not os.path.exists(ex):
            bad.append(m + ":missing")
            continue
        r = json.load(open(p, encoding="utf-8"))
        if open(ex).read().strip() != "3" or r["run_id"] != run_id or r["mutate"] != [m] or r[ctl]["passed"]:
            bad.append(m)
    print(json.dumps(dict(bad=bad)))
    return 0 if not bad else 4


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:4]))
