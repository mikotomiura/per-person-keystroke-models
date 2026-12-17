"""合成の門（conditions.md D6）。実データを読まない。

使い方: python -I ratio.py --selftest <out.json> [--mutate z1..z5] [--run-id ID]
返り値: 0 = すべて通った・3 = 通らない門がある。
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ratio as RT  # noqa: E402

H, ml, SM, CP = RT.H, RT.ml, RT.SM, RT.CP
FSEED = RT.FSEED
NAMES = ["P-HASH", "P-REPLAY", "P-REPLAY-SYM", "P-REPLAY03", "P-EXCL", "P-SELW", "P-RATIO"]


def unit_of(seq):
    return dict(start=0, seqs=[seq], pflag=[np.ones(len(seq), dtype=bool)], probes=[], probes_all=[])


def synth_writers(tag, n_units):
    rng = np.random.default_rng([FSEED, tag])
    A = 0.95 * np.eye(2) + 0.05 * rng.dirichlet(np.ones(2), 2)
    m = dict(kind="ar", pi=np.ones(2) / 2, A=A / A.sum(1, keepdims=True), H=rng.dirichlet(np.ones(H.NSYM), 2),
             C=np.stack([rng.dirichlet(np.full(H.NSYM, 0.3), H.NSYM) for _ in range(2)]))
    return [[unit_of(s) for s in H.sample(m, [80] * n_units, rng)] for _ in range(4)]


def mode_pools(writers, w):
    full = {ml.sname(s): ml.fit_pool_full(dict(ds="coauthor", si=ml.SEQ_NO[s], seed=FSEED, writers=writers))[0]
            for s in ml.STRUCTS}
    pools = {}
    for s in ml.STRUCTS:
        pm, sb, _ = ml.fit_pool_excl(dict(ds="coauthor", writers=writers, w=w, start=full[ml.sname(s)]))
        pools[ml.sname(s)] = (pm, sb)
    return pools


def p_hash():
    return dict(passed=True, sym=RT.SYM_PINNED, mode=RT.pinned4.hashes())


def p_replay():
    """α = 1 で hmm3 と ar3 を当てはめる引き直しが mode の em_writer とビットまで同じで、乱数の終わりの状態も同じ。"""
    writers = synth_writers(31, 10)
    ok, n = True, 0
    for w in (0, 2):
        pools = mode_pools(writers, w)
        ks = [k for k in ml.DATASETS["coauthor"]["grid"] if k <= len(writers[w]) - 5]
        r1 = np.random.default_rng([FSEED + 10, w])
        res = ml.em_writer(writers[w], 5, ks, pools, r1)
        r2 = np.random.default_rng([FSEED + 10, w])
        mine = RT.replay(writers[w], 5, ks, [2, 5], {RT.HMM3: pools["hmm3"], RT.AR3: pools["ar3"]}, r2, 1.0)
        for name in ("hmm3", "ar3"):
            for k in ("2", "5"):
                for t in map(str, ml.TAUS_FIT):
                    ok = ok and mine["self"][name][k][t] == res["k"][k]["self"][name][t]
                    n += 1
        for k in ("2", "5"):
            ok = ok and mine["r1"][k] == res["k"][k]["r1"]
        ok = ok and r1.bit_generator.state == r2.bit_generator.state
    return dict(passed=bool(ok), compared=n)


def p_replay_sym():
    """α = 0.03 の引き直しの ar3 が対称版の replay_writer とビットまで同じ。"""
    writers = synth_writers(32, 9)
    pools = mode_pools(writers, 1)
    ks = [k for k in ml.DATASETS["coauthor"]["grid"] if k <= len(writers[1]) - 5]
    mine = RT.replay(writers[1], 5, ks, [3], {RT.HMM3: pools["hmm3"], RT.AR3: pools["ar3"]},
                     np.random.default_rng([FSEED + 10, 1]), 0.03)
    ref = SM.replay_writer(writers[1], 5, ks, [3], pools["ar3"][0], pools["ar3"][1], np.random.default_rng([FSEED + 10, 1]), 0.03)
    ok = all(mine["self"]["ar3"]["3"][t] == ref["3"][t] for t in map(str, ml.TAUS_FIT))
    return dict(passed=bool(ok))


def p_replay03():
    """α = 0.03 の hmm3 が、mode の em_writer の基を 0.03 倍に差し替えた参照と同じで、α = 1 とは違う。"""
    writers = synth_writers(33, 9)
    pools = mode_pools(writers, 1)
    ks = [k for k in ml.DATASETS["coauthor"]["grid"] if k <= len(writers[1]) - 5]
    orig = H.base_prior
    H.base_prior = lambda kind, K: {k: v * 0.03 for k, v in orig(kind, K).items()}
    try:
        ref = ml.em_writer(writers[1], 5, ks, pools, np.random.default_rng([FSEED + 10, 1]))
    finally:
        H.base_prior = orig
    pl = {RT.HMM3: pools["hmm3"], RT.AR3: pools["ar3"]}
    mine = RT.replay(writers[1], 5, ks, [3], pl, np.random.default_rng([FSEED + 10, 1]), 0.03)
    one = RT.replay(writers[1], 5, ks, [3], pl, np.random.default_rng([FSEED + 10, 1]), 1.0)
    ts = list(map(str, ml.TAUS_FIT))
    ok = all(mine["self"]["hmm3"]["3"][t] == ref["k"]["3"]["self"]["hmm3"][t] for t in ts)
    ok = ok and any(mine["self"]["hmm3"]["3"][t] != one["self"]["hmm3"]["3"][t] for t in ts)
    return dict(passed=bool(ok))


def p_excl():
    """w を除く共通（ar3・α = 0.03）の母数・S̄・評価が対称版の job_excl_sb とビットまで同じ。"""
    writers = synth_writers(34, 8)
    full = CP.job_full(dict(ds="coauthor", s=RT.AR3, alpha=0.03, seed=FSEED, writers=writers))
    mine = RT.job_excl(dict(ds="coauthor", w=2, s=RT.AR3, start=full, alpha=0.03, writers=writers))
    ref = SM.job_excl_sb(dict(ds="coauthor", w=2, start=full, alpha=0.03, writers=writers))
    ok = mine["ll"] == ref["ll"]
    ok = ok and all(np.array_equal(mine["sb"][k], ref["sb"][k]) for k in ref["sb"])
    ok = ok and all(np.array_equal(np.asarray(mine["m"][k]), np.asarray(ref["m"][k])) for k in ref["m"] if k != "kind")
    return dict(passed=bool(ok))


def p_selw():
    """得の選びに w = 0 の本人と共通を書き換えて渡しても、w = 0 の τ が変わらない（乱数 200 回）。"""
    rng = np.random.default_rng([FSEED, 35])
    ws = list(range(8))
    flips = 0
    for _ in range(200):
        Sv = {v: {"5": {t: [float(rng.normal()), None] for t in ml.TAU_KEYS}} for v in ws}
        P = {v: [float(rng.normal()), None] for v in ws}
        a = RT.gain_picks(ws, 5, Sv, P)
        Sv[0] = {"5": {t: [float(rng.normal() * 10), None] for t in ml.TAU_KEYS}}
        P[0] = [float(rng.normal() * 10), None]
        b = RT.gain_picks(ws, 5, Sv, P)
        flips += a[0] != b[0]
    return dict(passed=bool(flips == 0), flips=int(flips))


def p_ratio():
    rng = np.random.default_rng([FSEED, 36])
    den = list(rng.uniform(1e-3, 1e-2, 17))
    num = [40 * d for d in den]
    r = RT.ratio_ci(num, den, np.random.default_rng(0))
    ok = abs(r["point"] - 40) < 1e-12 and all(abs(x - 40) < 1e-12 for x in r["ci"])
    r2 = RT.ratio_ci([0.1] * 17, [0.0] * 17, np.random.default_rng(0))
    ok = ok and r2["point"] == np.inf and r2["n_pos_inf"] == RT.B_RATIO and r2["ci"] == [np.inf, np.inf]
    # (iii) 同時の抽出は別々の抽出と違う区間を出す（分子と分母が書き手で強く連動する例）
    a = np.asarray(num)
    b = np.asarray(den)
    g = np.random.default_rng(1)
    i1, i2 = g.integers(0, 17, (RT.B_RATIO, 17)), g.integers(0, 17, (RT.B_RATIO, 17))
    ind = np.quantile(np.median(a[i1], axis=1) / np.median(b[i2], axis=1), [0.025, 0.975], method="inverted_cdf")
    ok = ok and (ind[1] - ind[0]) > 1.0 and (r["ci"][1] - r["ci"][0]) < 1e-9
    ok = ok and [RT.reading(0.1, 31), RT.reading(0.1, 29), RT.reading(0.1, 9.9), RT.reading(0.0, 50)] == \
        ["over_30", "over_10", "below_10", "no_gain"]
    ok = ok and RT.headline(["over_30", "over_10"]) == "over_10" and RT.headline(["over_30", "over_30"]) == "over_30"
    return dict(passed=bool(ok))


FUNCS = {"P-HASH": p_hash, "P-REPLAY": p_replay, "P-REPLAY-SYM": p_replay_sym, "P-REPLAY03": p_replay03,
         "P-EXCL": p_excl, "P-SELW": p_selw, "P-RATIO": p_ratio}


def main(argv):
    mut, run_id = [], None
    while "--mutate" in argv:
        i = argv.index("--mutate"); mut.append(argv[i + 1]); argv = argv[:i] + argv[i + 2:]
    if "--run-id" in argv:
        i = argv.index("--run-id"); run_id = argv[i + 1]; argv = argv[:i] + argv[i + 2:]
    RT.MUT.clear()
    RT.MUT.update(mut)
    S = dict(run_id=run_id, mutate=mut)
    for n in NAMES:
        S[n] = FUNCS[n]()
        print(n, S[n]["passed"], flush=True)
    S["passed"] = all(S[n]["passed"] for n in NAMES)
    with open(argv[0], "w", newline="\n", encoding="utf-8") as f:
        json.dump(S, f, indent=1, default=str)
    return 0 if S["passed"] else 3
