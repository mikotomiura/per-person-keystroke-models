"""変異の門: 変異なしの selftest が全て通り、各変異で名指しの対照が赤になる（conditions.md D6）。"""
import json
import os
import sys

NAMED = {"e1": "V5", "e2": "V1", "e3": "V1", "e4": "V4"}


def main(mdir, base, run_id):
    b = json.load(open(base))
    bad = []
    if not b["passed"] or b["run_id"] != run_id:
        bad.append("base")
    for m, ctl in NAMED.items():
        p = os.path.join(mdir, m + ".json")
        if not os.path.exists(p):
            bad.append(m + ":missing")
            continue
        r = json.load(open(p))
        if r["run_id"] != run_id or r[ctl]["passed"]:
            bad.append(m)
    print(json.dumps(dict(bad=bad)))
    return 0 if not bad else 4


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:4]))
