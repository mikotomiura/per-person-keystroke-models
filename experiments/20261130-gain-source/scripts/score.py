"""S: 持ち越す（P）・持ち越さない（I）セッションの違いを植えた合成の書き手の複製（conditions D2）。

使い方（HP Z2）:
  python3 -I score.py repro-w <m0.npz> <out_dir> <jobs> [--run-id ID]   P-REPRO-W（ρ = 1・g* = 3e-2・種 0 を保存済みの W と照らす）
  python3 -I score.py run     <m0.npz> <out_dir> <jobs> [--run-id ID] [--budget-hours 24]
当てはめは sens の run_synth の fit_full・fit_excl・writer_job を、同じ種・同じ段の W の複製の番号を渡して呼ぶ（P-SAME）。
複製の値はこのスクリプトでは要約も表示もしない（時間だけを見て削りを決める）。
変異（GS_MUT）: n9 当てはめに保存の名（400〜）を渡す。drift.py の n4・n5・n10。
"""
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import base  # noqa: E402
from base import DR, DT, NL, RS, SY, ml  # noqa: E402

MUT = set(m for m in os.environ.get("GS_MUT", "").split(",") if m)
SHAPE, K = "coauthor", 3
RHO = {"P": 0.9, "I": 0.0}
LEVELS = [1e-2, 3e-2]
SEEDS = list(range(10))
CUT_SEEDS = list(range(5))
SAVE0 = {("P", 1e-2): 400, ("P", 3e-2): 410, ("I", 1e-2): 420, ("I", 3e-2): 430}
REPRO_W_TOL = 1e-12
EXIT_REPRO_W, EXIT_ASK, EXIT_REP_FAIL = 3, 6, 7


def w_numbers():
    """保存済みの W の番号: {(g, 種): 番号}（pins.json の g > 0 の行）。"""
    return {(float(d["g"]), int(d["seed"])): int(d["no"]) for d in base.saved_pins().values() if d["g"] > 0}


def plan():
    """40 行（P・1e-2 → P・3e-2 → I・1e-2 → I・3e-2、各 種 0〜9）。"""
    wn = w_numbers()
    rows = []
    for c in ("P", "I"):
        for g in LEVELS:
            for s in SEEDS:
                rows.append(dict(c=c, rho=RHO[c], g=g, seed=s, no=SAVE0[(c, g)] + s, w_no=wn[(g, s)], shape=SHAPE, K=K))
    return rows


def fit_no(row):
    """当てはめに渡す番号（W の番号）。n9 は保存の名を渡す。"""
    return row["no"] if "n9" in MUT else row["w_no"]


def lam_of(g, cal):
    return float(cal["cal"]["3"][str(g)]["lam"])


def load_cal():
    C = json.load(open(base.NULL_CAL, encoding="utf-8"))
    if C.get("seed") != base.NULL_SEED or C.get("alpha") != base.ALPHA:
        sys.exit("第 2 の null の calibration.json の seed か α が条件と違う")
    return C


def load_m0(npz):
    m0s, m0_sha = NL.load_m0(npz, base.NULL_M0_FIT)
    m0 = m0s[base.ALPHA]
    if not NL.m0_ok(m0):
        sys.exit("P-M0: 読んだ m0 の形か行の和が条件と違う")
    return m0, m0_sha


# ---------------------------------------------------------------- 1 複製
def eval_units(n):
    return DT.split(n, 1, SY.SHAPES[SHAPE]["H"])[1]


def shared_fraction(units, srcs, k, H_):
    """評価の単位の D を共有する訓練の記号の割合（評価の単位の記号の数で重み付け）。"""
    n = len(units)
    train, test = DT.split(n, int(k), H_)
    tl = {i: sum(len(s) for s in units[i]["seqs"]) for i in train}
    tot = sum(tl.values())
    num, den = 0.0, 0
    for e in test:
        ne = sum(len(s) for s in units[e]["seqs"])
        num += ne * sum(tl[i] for i in train if srcs[i] == srcs[e]) / tot
        den += ne
    return num / den


def realized(units, models, m0, H_):
    """実現した違いの大きさ: 評価の単位ごとの真の母数 − m0 の評価の値（sens の gain と同じ量）を記号の数で合わせたもの。"""
    _, test = DT.split(len(units), 1, H_)
    a, n = 0.0, 0
    for e in test:
        seqs = units[e]["seqs"]
        ev = ml.Eval(list(seqs), [np.ones(len(s), dtype=bool) for s in seqs])
        x, nx = ev.sum_ll(models[e])
        y, _ = ev.sum_ll(m0)
        a += x - y
        n += nx
    return a / n


def run_rep(row, lam, m0, jobs, shape=SHAPE):
    """1 複製（RS.run_rep を単位ごとの D に広げたもの）。返り値: パネルの書き手ごとの値と時間。"""
    t0 = time.time()
    sh = SY.SHAPES[shape]
    assert sh["H"] == ml.DATASETS[sh["ds"]]["H"]
    writers, models, kept, P, srcs, Ds = DR.build_drift(shape, K, row["seed"], lam, row["rho"], m0, base.NULL_SEED)
    ds, H_ = sh["ds"], sh["H"]
    no = fit_no(row)
    ex = ProcessPoolExecutor(jobs, initializer=RS._init, initargs=(ds, writers, [], []))
    fj = [dict(si=si, seed=base.NULL_SEED, no=no, H=H_) for si in range(len(ml.STRUCTS))]
    full = list(ex.map(RS.fit_full, fj))
    pj = [dict(ds=ds, w=w, start=full[si][0]) for w in range(P) for si in range(len(ml.STRUCTS))]
    pres = list(ex.map(RS.fit_excl, pj, chunksize=1))
    pools, it = {}, iter(pres)
    for w in range(P):
        pools[w] = {}
        for s in ml.STRUCTS:
            m, sb, _ = next(it)
            pools[w][ml.sname(s)] = (m, sb)
    t1 = time.time()
    wj = [dict(w=w, H=H_, ks=sh["ks"], pools=pools[w], seed=base.NULL_SEED, no=no,
               model=models[w][eval_units(len(writers[w]))[0]], m0=m0) for w in range(P)]
    res = list(ex.map(RS.writer_job, wj, chunksize=1))
    ex.shutdown()
    for w in range(P):
        r = res[w]
        r["g_first_eval_unit"] = r.pop("g")
        r["realized"] = realized(writers[w], models[w], m0, H_)
        r["shared_fraction"] = {str(k): shared_fraction(writers[w], srcs[w], k, H_) for k in sh["ks"]}
    kp = [x for w in range(len(kept)) for x in kept[w]]
    passed_no = dict(fit_full=sorted({j["no"] for j in fj}), writer_job=sorted({j["no"] for j in wj}),
                     fit_excl_has_no=any("no" in j for j in pj))   # 実際に RS へ渡した仕事の番号（P-SAME が照らす）
    return dict(rep=row, lam=lam, lams=[lam] * P, planted=[bool(lam > 0)] * P, writers=res, fit_no=no, passed_no=passed_no,
                kept=dict(n=len(kp), kept=int(sum(kp))),
                pool_full_diag={ml.sname(s): dict(winner=d["winner"], nonconv=d["nonconv"]) for s, (_, d) in zip(ml.STRUCTS, full)},
                seconds=dict(pools=t1 - t0, writers=time.time() - t1, total=time.time() - t0))


def leaves(x, path=""):
    if isinstance(x, dict):
        for k in sorted(x):
            yield from leaves(x[k], path + "/" + str(k))
    else:
        yield path, x


def compare_w(new, old):
    """P-REPRO-W: 書き手ごとの pool・k の値の全部が 1e-12 以内。返り値: (通ったか, 葉の数, 最大の差, 合わない葉の数)。"""
    if len(new["writers"]) != len(old["writers"]):
        return False, 0, None, None
    n, worst, bad = 0, 0.0, 0
    for a, b in zip(new["writers"], old["writers"]):
        la = dict(leaves(dict(pool=a["pool"], k=a["k"])))
        lb = dict(leaves(dict(pool=b["pool"], k=b["k"])))
        if set(la) != set(lb):
            return False, n, None, None
        for p in la:
            x, y = la[p], lb[p]
            n += 1
            if x is None or y is None:
                d = 0.0 if x == y else math.inf
            elif not (math.isfinite(x) and math.isfinite(y)):
                d = math.inf                      # NaN・Inf は外れ（比べの NaN で門を素通りさせない）
            else:
                d = abs(x - y)
            worst = max(worst, d)
            bad += not (d <= REPRO_W_TOL)
    return bad == 0 and n > 0, n, worst, bad


def repro_w(npz, out, jobs, run_id):
    m0, m0_sha = load_m0(npz)
    cal = load_cal()
    wn = w_numbers()
    row = dict(c="W-rho1", rho=1.0, g=3e-2, seed=0, no="repro_w", w_no=wn[(3e-2, 0)], shape=SHAPE, K=K)
    R = run_rep(row, lam_of(3e-2, cal), m0, jobs)
    old = json.load(open(os.path.join(base.NULL_REPS, "%02d.json" % row["w_no"]), encoding="utf-8"))
    ok, n, worst, bad = compare_w(R, old)
    res = dict(run_id=run_id, passed=bool(ok), leaves=n, max_abs_diff=worst, mismatched=bad, w_no=row["w_no"],
               seconds=R["seconds"]["total"], m0_sha256=m0_sha, code_hash=base.code_hash())
    base.write_json(res, os.path.join(out, "repro_w.json"))
    print("P-REPRO-W %s（%.0f 秒）" % ("通った" if ok else "外れた", R["seconds"]["total"]), flush=True)
    if not ok:
        sys.exit(EXIT_REPRO_W)


def run(npz, out, jobs, run_id, budget):
    m0, m0_sha = load_m0(npz)
    cal = load_cal()
    if cal.get("m0_sha256") != m0_sha:
        sys.exit("calibration.json の m0 が読んだ m0 と違う")
    ch = base.code_hash()
    rd = os.path.join(out, "replicates")
    os.makedirs(rd, exist_ok=True)
    rows = plan()
    P = dict(run_id=run_id, seed=base.NULL_SEED, code_hash=ch, m0_sha256=m0_sha, budget_hours=budget, rows=rows,
             reused=[], seconds={})

    def do(r):
        p = os.path.join(rd, "%d.json" % r["no"])
        if os.path.exists(p):  # 再開: 種・コード・行・m0 を照らす（値は読まない・表示しない）
            old = json.load(open(p, encoding="utf-8"))
            if old.get("seed") != base.NULL_SEED or old.get("code_hash") != ch or old["rep"] != r or old.get("m0_sha256") != m0_sha:
                sys.exit("複製 %d の seed・コード・行・m0 が今回と違う（消してからやり直す）" % r["no"])
            P["reused"].append(r["no"])
            return old["seconds"]["total"]
        try:
            R = run_rep(r, lam_of(r["g"], cal), m0, jobs)
        except Exception as e:  # D7: S を止める（部分の集計をしない）
            P["failed"] = dict(no=r["no"], error="%s: %s" % (type(e).__name__, e))
            base.write_json(P, os.path.join(out, "plan.json"))
            print("複製 %d で例外。S を止める" % r["no"], flush=True)
            sys.exit(EXIT_REP_FAIL)
        R.update(run_id=run_id, seed=base.NULL_SEED, code_hash=ch, m0_sha256=m0_sha)
        base.write_json(R, p)
        print("複製 %d（%s・g* %g・種 %d）%.0f 秒" % (r["no"], r["c"], r["g"], r["seed"], R["seconds"]["total"]), flush=True)
        return R["seconds"]["total"]

    first = rows[0]
    assert (first["c"], first["g"], first["seed"]) == ("P", 1e-2, 0)
    t1 = do(first)
    P["first_rep_seconds"] = t1
    P["estimate_hours_full"] = t1 * len(rows) / 3600
    seeds = SEEDS
    if P["estimate_hours_full"] > budget:
        seeds = CUT_SEEDS
    keep = [r for r in rows if r["seed"] in seeds]
    P.update(seeds=seeds, cut=seeds != SEEDS, estimate_hours=t1 * len(keep) / 3600, kept=[r["no"] for r in keep])
    base.write_json(P, os.path.join(out, "plan.json"))
    print("見積もり %.1f 時間（種 %d 個）" % (P["estimate_hours"], len(seeds)), flush=True)
    if P["estimate_hours"] > budget:
        print("種 0〜4 に削っても見積もりが %.1f 時間。止めて研究者に聞く" % P["estimate_hours"], flush=True)
        sys.exit(EXIT_ASK)
    P["seconds"][str(first["no"])] = t1
    t0 = time.time()
    for r in keep[1:]:
        P["seconds"][str(r["no"])] = do(r)
        base.write_json(P, os.path.join(out, "plan.json"))
    P["seconds_total_after_first"] = time.time() - t0
    P["done"] = True
    base.write_json(P, os.path.join(out, "plan.json"))


def main():
    argv = sys.argv[1:]
    run_id, budget = None, 24.0
    if "--run-id" in argv:
        i = argv.index("--run-id"); run_id = argv[i + 1]; argv = argv[:i] + argv[i + 2:]
    if "--budget-hours" in argv:
        i = argv.index("--budget-hours"); budget = float(argv[i + 1]); argv = argv[:i] + argv[i + 2:]
    base.check()
    if argv[0] == "repro-w":
        repro_w(argv[1], argv[2], int(argv[3]), run_id)
    elif argv[0] == "run":
        run(argv[1], argv[2], int(argv[3]), run_id, budget)
    else:
        sys.exit("使い方: score.py repro-w|run ...")


if __name__ == "__main__":
    main()
