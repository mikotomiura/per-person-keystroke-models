"""Hold out 30% of the UB writers before any symbol is made (conditions.md U1).

Usage:
  python3 -I holdout.py make <UB_keystroke_dataset.zip> <seed> <out_holdout.json>
  python3 -I holdout.py --selftest

The roster is drawn from the writer IDs only: baseline = 001-075, rotation = 076-148, and
round(0.3 * n) writers per group (22 and 22). The zip is opened only to list its file names
(to check that every writer has 3 sessions x 2 tasks); no file content is read.
stdout carries counts and the SHA-256 of the roster file only (no IDs).
"""
import hashlib
import json
import random
import re
import sys
import zipfile

FRAC = 0.3
GROUPS = {"baseline": range(1, 76), "rotation": range(76, 149)}
NAME = re.compile(r"^UB_keystroke_dataset/s([012])/(baseline|rotation)/(\d{3})([012])(\d)([01])\.txt$")


def roster(seed):
    """{group: sorted list of 3-digit IDs}. baseline uses Random(seed), rotation Random(seed + 1)."""
    out = {}
    for i, (g, ids) in enumerate(GROUPS.items()):
        ids = ["%03d" % x for x in ids]
        out[g] = sorted(random.Random(seed + i).sample(ids, round(FRAC * len(ids))))
    return out


def blob_of(rec):
    return json.dumps(rec, sort_keys=True).encode()


def parse_names(names):
    """File names -> {(id, session, task): (group, keyboard)}. Other names are ignored."""
    out = {}
    for n in names:
        m = NAME.match(n)
        if not m:
            continue
        s, g, uid, s2, kb, task = m.groups()
        if s != s2:
            raise SystemExit("session folder and file name disagree")
        out[(uid, int(s), int(task))] = (g, int(kb))
    return out


def check_listing(units):
    ids = {u for u, _, _ in units}
    want = {"%03d" % x for r in GROUPS.values() for x in r}
    missing = [(u, s, t) for u in want for s in range(3) for t in range(2) if (u, s, t) not in units]
    wrong_group = [k for k, (g, _) in units.items() if int(k[0]) not in GROUPS[g]]
    return dict(writers=len(ids), files=len(units), missing=len(missing), wrong_group=len(wrong_group),
                ok=(ids == want and not missing and not wrong_group))


def make(zpath, seed, out):
    with zipfile.ZipFile(zpath) as z:
        units = parse_names(z.namelist())
    ck = check_listing(units)
    if not ck["ok"]:
        raise SystemExit("zip listing is not 148 writers x 3 sessions x 2 tasks: %r" % ck)
    rec = roster(seed)
    blob = blob_of(rec)
    with open(out, "wb") as f:
        f.write(blob)
    print(json.dumps(dict(listing=ck, held_out={g: len(v) for g, v in rec.items()},
                          sha256=hashlib.sha256(blob).hexdigest())))


def selftest():
    a, b = roster(2026122301), roster(2026122301)
    ok = a == b and len(a["baseline"]) == 22 and len(a["rotation"]) == 22
    ok = ok and all(1 <= int(u) <= 75 for u in a["baseline"]) and all(76 <= int(u) <= 148 for u in a["rotation"])
    ok = ok and roster(2026122302) != a
    names = ["UB_keystroke_dataset/s%d/%s/%03d%d%d%d.txt" % (s, "baseline" if u <= 75 else "rotation", u, s,
                                                            0 if u <= 75 else s, t)
             for u in range(1, 149) for s in range(3) for t in range(2)]
    ok = ok and check_listing(parse_names(names))["ok"] and not check_listing(parse_names(names[1:]))["ok"]
    print(json.dumps(dict(passed=bool(ok))))
    return 0 if ok else 3


if __name__ == "__main__":
    if sys.argv[1] == "--selftest":
        sys.exit(selftest())
    make(sys.argv[2], int(sys.argv[3]), sys.argv[4])
