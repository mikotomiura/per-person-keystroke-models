"""Behavior of the seconds behind each group of symbols (conditions.md). Aggregates only.

usage: python -X utf8 -I behavior.py --selftest | behavior.py <coauthor_work_obs> <out.json>
"""
import glob
import json
import os
import statistics
import sys
from bisect import bisect_right

FEATURE = {"alphabetic", "numeric", "punctuation", "sentence_punctuation", "tab", "backspace",
           "delete", "space", "enter"}
DELETION = {"backspace", "delete"}
WIN, PAUSE, RUN = 30000, 2000, 300
NAMES = ("del_share", "pauses", "run_len", "since_last_s")
GROUPS = "ABCDE"
EXPECT = {"A": {"del_share": -1, "pauses": -1, "run_len": 1},
          "B": {"del_share": 1, "run_len": 1},
          "C": {"del_share": -1, "run_len": -1},
          "D": {"del_share": 1, "pauses": 1, "run_len": -1}}


def group(sym):
    if sym == 25:
        return "E"
    x, y = divmod(sym, 5)
    if y >= 3:
        return "A" if x <= 1 else "B"
    return "C" if x <= 1 else "D"


def measures(times, dels, t):
    """times: sorted press times; dels: deletion flags. Window (t - 30 s, t]."""
    hi = bisect_right(times, t)
    lo = bisect_right(times, t - WIN)
    since = (t - times[hi - 1]) / 1000.0 if hi > 0 else None
    n = hi - lo
    if n == 0:
        return (None, None, None, since)
    gaps = [times[i] - times[i - 1] for i in range(lo + 1, hi)]
    pauses = sum(g >= PAUSE for g in gaps) + (t - times[hi - 1] >= PAUSE)
    runs = 1 + sum(g >= RUN for g in gaps)
    return (sum(dels[lo:hi]) / n, pauses, n / runs, since)


def add(acc, g, m):
    a = acc.setdefault(g, [0, [0.0] * 4, [0] * 4])
    a[0] += 1
    for i, v in enumerate(m):
        if v is not None:
            a[1][i] += v
            a[2][i] += 1


def direction(writers, g, name, sign):
    """writers: list of {group: [n, sums, counts]}. Returns (writers counted, writers in direction)."""
    i = NAMES.index(name)
    cnt = hit = 0
    for acc in writers:
        if g not in acc or acc[g][0] < 60:
            continue
        s0, n0 = acc[g][1][i], acc[g][2][i]
        rest = [acc[h] for h in acc if h not in (g, "E")]
        s1, n1 = sum(a[1][i] for a in rest), sum(a[2][i] for a in rest)
        if n0 == 0 or n1 == 0:
            continue
        cnt += 1
        hit += sign * (s0 / n0 - s1 / n1) > 0
    return cnt, hit


def judge(cnt, hit):
    if cnt < 10:
        return "not judged"
    return "agrees" if hit >= 0.8 * cnt else "does not agree"


def summarize(writers, pool, repeats):
    total = sum(len(pool[g][0]) for g in pool)
    out = {"writers": len(writers), "seconds": total,
           "repeat_share_median_over_writers": round(statistics.median(repeats), 4), "groups": {}}
    for g in GROUPS:
        if g not in pool:
            continue
        d = {"share_of_seconds": round(len(pool[g][0]) / total, 4),
             "pooled_medians": {}}
        for i, nm in enumerate(NAMES):
            v = [x for x in pool[g][i] if x is not None]
            d["pooled_medians"][nm] = round(statistics.median(v), 4) if v else None
        if g in EXPECT:
            d["directions"] = {}
            for nm, sg in EXPECT[g].items():
                c, h = direction(writers, g, nm, sg)
                d["directions"][nm] = {"expected": "more" if sg > 0 else "less", "writers": c,
                                       "in_direction": h, "reading": judge(c, h)}
        out["groups"][g] = d
    return out


def selftest():
    ok = {}
    times = [1000, 1200, 1400, 5000, 5100]
    dels = [0, 0, 1, 0, 1]
    m = measures(times, dels, 8000)
    # gaps 200 200 3600 100: one pause inside, plus 2.9 s to t; runs {3, 2}
    ok["hand"] = m == (0.4, 2, 2.5, 2.9)
    ok["window_edge"] = measures(times, dels, 31000)[0] == 0.5  # the press at 1000 leaves the window
    ok["empty"] = measures(times, dels, 90000)[:3] == (None, None, None) and measures(times, dels, 500)[3] is None
    ok["groups"] = [group(s) for s in (4, 8, 14, 23, 0, 7, 10, 22, 25)] == list("AABBCCDDE")

    def w(lo, hi):
        acc = {}
        for _ in range(60):
            add(acc, "A", (lo, 1, 5, 1))
            add(acc, "D", (hi, 1, 5, 1))
        return acc
    pos = [w(0.1, 0.5)] * 12
    ok["positive"] = judge(*direction(pos, "A", "del_share", -1)) == "agrees"
    ok["negative"] = judge(*direction(pos, "A", "del_share", 1)) == "does not agree"
    ok["tie"] = judge(*direction(pos, "A", "pauses", -1)) == "does not agree"
    mixed = [w(0.1, 0.5)] * 9 + [w(0.5, 0.1)] * 3
    ok["below_80"] = judge(*direction(mixed, "A", "del_share", -1)) == "does not agree"
    ok["few"] = judge(*direction(pos[:9], "A", "del_share", -1)) == "not judged"
    print(json.dumps(ok))
    return all(ok.values())


def main(work, out):
    s2w = json.load(open(os.path.join(work, "sessions.json")))
    by = {}
    n_sess = 0
    for f in sorted(glob.glob(os.path.join(work, "s[0-9]*.json"))):
        sid = os.path.basename(f)[1:-5]
        if sid not in s2w:
            continue
        d = json.load(open(f))
        if len(d["observed_intervals"]) != 1 or not d["feat"]:
            continue
        n_sess += 1
        ks = sorted((k[0], k[1] in DELETION) for k in d["keys"] if k[1] in FEATURE)
        times, dels = [k[0] for k in ks], [k[1] for k in ks]
        w = by.setdefault(s2w[sid], dict(n=0, acc={}, pool={}, rep=0, pairs=0))
        w["n"] += 1
        prev = None
        for r in d["feat"]:
            s = int(r[6])
            g = group(s)
            m = measures(times, dels, r[0])
            add(w["acc"], g, m)
            p = w["pool"].setdefault(g, [[], [], [], []])
            for i in range(4):
                p[i].append(m[i])
            if prev is not None:
                w["pairs"] += 1
                w["rep"] += s == prev
            prev = s
    p15 = [w for w in by.values() if w["n"] >= 20]
    if (len(by), len(p15), n_sess) != (43, 17, 875):
        sys.exit(f"counts differ from the conditions: {len(by)} writers, {len(p15)} in the panel, {n_sess} sessions")
    res = {}
    for name, ws in (("panel15", p15), ("all43", list(by.values()))):
        pool = {}
        for w in ws:
            for g, cols in w["pool"].items():
                q = pool.setdefault(g, [[], [], [], []])
                for i in range(4):
                    q[i].extend(cols[i])
        res[name] = summarize([w["acc"] for w in ws], pool, [w["rep"] / w["pairs"] for w in ws])
    json.dump(res, open(out, "w", encoding="utf-8", newline="\n"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "--selftest":
        sys.exit(0 if selftest() else 1)
    main(*sys.argv[1:3])
