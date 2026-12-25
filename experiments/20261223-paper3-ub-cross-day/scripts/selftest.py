"""陽性対照（合成のデータだけ・conditions.md の V）。ml.py --selftest から呼ぶ。

返り値: 0 = すべて通った・3 = 通らない対照がある（変異の門は 3 を「赤」と読む）。例外は Python の既定（1）。
判定の数は合成の正しさの門で、実データの判定の閾値ではない。
tau-extend の selftest.py から、計算する行に当たる対照を写した（P-SUBSET は前の試験との照らしなので外した・
P-INF の折り目の部分は折り目を計算しないので外した）。split の selftest_sym.py の対称の当て直しの対照
（P-REPLAY・P-REPLAY03・P-SYMPRIOR・P-SELW・P-SYMCELL）を UB の形に写し、P-ALPHAW（α の選びに w を入れない・
split の P-ALPHAW の形）と UB の P-UBMAP・P-UBSPLIT・P-UBHOLD を足した。
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import hmm2 as H
import ml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import build_obs as BO  # noqa: E402
import holdout as HO  # noqa: E402
import ub_adapter as AD  # noqa: E402

NAMES = ["P-XI", "P-BATCH", "P-EM3", "P-AR1", "P-PRIOR", "P-CH", "P-POOL", "P-AR", "P-LEAK", "P-EM2", "P-S", "P-OTH",
         "P-INF", "P-TAU", "P-JOINT", "P-PR1",
         "P-REPLAY", "P-REPLAY03", "P-SYMPRIOR", "P-SELW", "P-SYMCELL", "P-ALPHAW",
         "P-UBMAP", "P-UBSPLIT", "P-UBHOLD", "P-MAINQ", "P-SELA", "P-RUN"]
STICKY = 0.9
NPROC = 12


def set_all(mut):
    ml.set_mut(mut)
    for mod in (AD, BO):
        mod.MUT.clear()
        mod.MUT.update(mut)


# ---------------------------------------------------------------- 合成の部品（tau-extend と同じ）
def common_model(rng):
    m = H.random_model("hmm", 3, rng)
    m["A"] = STICKY * np.eye(3) + (1 - STICKY) * m["A"]
    return m


def perturb(m, rng):
    q = dict(m)
    A = np.clip(m["A"] + np.diag(rng.uniform(-0.05, 0.05, 3)), 1e-6, None)
    q["A"] = A / A.sum(1, keepdims=True)
    q["B"] = np.stack([rng.dirichlet(200 * r + 1e-3) for r in m["B"]])
    return q


def ar_model(rng, K=2):
    A = 0.95 * np.eye(K) + 0.05 * rng.dirichlet(np.ones(K), K)
    return dict(kind="ar", pi=np.ones(K) / K, A=A / A.sum(1, keepdims=True), H=rng.dirichlet(np.ones(H.NSYM), K),
                C=np.stack([rng.dirichlet(np.full(H.NSYM, 0.3), H.NSYM) for _ in range(K)]))


def unit_of(seq, session=0):
    return dict(start=session, session=session, seqs=[np.asarray(seq)], pflag=[np.ones(len(seq), dtype=bool)])


def honest_ll(m, seqs):
    tot, n = 0.0, 0
    for s in seqs:
        s = np.asarray(s)
        a = None
        for t, o in enumerate(s):
            e = m["B"][:, o] if m["kind"] == "hmm" else (m["H"][:, o] if t == 0 else m["C"][:, s[t - 1], o])
            pred = m["pi"] if t == 0 else a @ m["A"]
            v = pred * e
            c = v.sum()
            tot += np.log(c)
            a = v / c
        n += len(s)
    return tot, n


def em_job(args):
    mut, units, Hh, ks, pools, seed, w, structs, full, keep = args
    set_all(mut)
    rng = np.random.default_rng([seed + 10, w])
    return ml.em_writer(units, Hh, ks, pools, rng, structs=structs, full=full, keep_fits=keep)


def ch_job(args):
    mut, seed, r = args
    set_all(mut)
    rng = np.random.default_rng([seed, 77, r])
    cm = common_model(rng)
    seqs = H.sample(cm, [20_000] * 5, rng)
    pr = H.base_prior("hmm", 3)
    mc, _, _, _, _ = H.em_from(cm, H.Data(seqs, chunk=H.CHUNK), pr)
    mu, _, _, _, _ = H.em_from(cm, H.Data(seqs), pr)
    return float(max(np.abs(mc["A"] - mu["A"]).max(), np.abs(mc["B"] - mu["B"]).max()))


def decs_of(r):
    return sum(dd["decreases"] for rk in r["k"].values() for v in rk["diag"].values() for dd in v.values())


# ---------------------------------------------------------------- 引き継ぐ対照（tau-extend と同じ中身）
def p_xi(seed):
    rng = np.random.default_rng([seed, 1])
    worst = 0.0
    for kind, K in [("hmm", 3), ("ar", 1), ("ar", 3)]:
        seqs = H.sample(common_model(rng), [700, 1200, 300, 2500] * 3, rng)
        D = H.Data(seqs, chunk=H.CHUNK)
        _, h, T = H.r0_r1(seqs)
        m = H.random_model(kind, K, rng, r1=T, r0=h)
        al, c, E = H.forward(m, D)
        be = H.backward(m, D, E, c)
        a, b = H.xi_counts_loop(m["A"], al, be, E, c, D.M), H.xi_counts(m["A"], al, be, E, c, D.M)
        worst = max(worst, float(np.abs(a - b).max() / np.abs(a).max()))
    return dict(passed=worst < 1e-9, worst_rel=worst)


def p_batch(seed):
    rng = np.random.default_rng([seed, 2])
    worst = 0.0
    for kind, K in [("hmm", 3), ("ar", 2)]:
        seqs = H.sample(common_model(rng), [900] * 40 + [2000] * 5, rng)
        _, h, T = H.r0_r1(seqs)
        m = H.random_model(kind, K, rng, r1=T, r0=h)
        S1, l1 = H.counts(m, H.Data(seqs, chunk=H.CHUNK))
        S2, l2 = H.counts(m, H.Batched(seqs, chunk=H.CHUNK, size=7))
        for k in S1:
            worst = max(worst, float(np.abs(S1[k] - S2[k]).max() / max(np.abs(S1[k]).max(), 1e-300)))
        worst = max(worst, abs(l1 - l2) / abs(l1))
        pr = H.base_prior(kind, K)
        o1 = H.objective(m, H.Data(seqs, chunk=H.CHUNK), pr)
        o2 = H.objective(m, H.Batched(seqs, chunk=H.CHUNK, size=7), pr)
        worst = max(worst, abs(o1 - o2) / abs(o1))
    return dict(passed=worst < 1e-9, worst_rel=worst)


def p_em3(seed):
    rng = np.random.default_rng([seed, 3])
    seqs = H.sample(common_model(rng), [700, 1500, 300], rng)
    _, h, T = H.r0_r1(seqs)
    sum_dev, at_dev = 0.0, 0.0
    for kind, K in [("hmm", 3), ("ar", 2)]:
        m = H.random_model(kind, K, rng, r1=T, r0=h)
        for D in (H.Data(seqs, chunk=H.CHUNK), H.Data(seqs)):
            dist, at, c = H.pred_dist(m, D)
            sum_dev = max(sum_dev, float(np.abs(dist.sum(2) - 1)[D.M].max()))
            at_dev = max(at_dev, float(np.abs(np.exp(np.log(c)) - at)[D.M].max()))
    return dict(passed=sum_dev < 1e-9 and at_dev < 1e-12, sum_dev=sum_dev, at_dev=at_dev)


def p_ar1(seed):
    rng = np.random.default_rng([seed, 4])
    worst = 0.0
    for _ in range(3):
        tr = H.sample(ar_model(rng), [1500, 2500, 700], rng)
        te = H.sample(ar_model(rng), [800, 1200], rng)
        _, h, T = H.r0_r1(tr)
        m, _ = H.fit([("rand", H.random_model("ar", 1, rng, r1=T, r0=h))], H.Data(tr, chunk=H.CHUNK), H.base_prior("ar", 1))
        ev = ml.Eval(te, [np.ones(len(s), dtype=bool) for s in te])
        worst = max(worst, abs(ev.ll(m)[0] - ev.ll_r1(h, T)[0]))
    return dict(passed=worst < 1e-9, worst=worst)


def p_prior(seed):
    rng = np.random.default_rng([seed, 5])
    cm = common_model(rng)
    pool = H.sample(cm, [900] * 120, rng)
    Dp = H.Batched(pool, chunk=H.CHUNK)
    mp, _ = H.fit([("cm", cm)], Dp, H.base_prior("hmm", 3))
    S, _ = H.counts(mp, Dp)
    sb = H.sbar_of(S, Dp.nobs)
    own = H.sample(perturb(cm, rng), [700] * 3, rng)
    m, _ = H.fit([("pool", mp)], H.Data(own, chunk=H.CHUNK), H.make_prior("hmm", 3, 1e8, sb))
    diff = float(max(np.abs(m["A"] - mp["A"]).max(), np.abs(m["B"] - mp["B"]).max()))
    base_same = all(np.array_equal(H.make_prior("hmm", 3, 0, sb)[k], H.base_prior("hmm", 3)[k]) for k in ("pi", "A", "B"))
    sums = [float(sb["pi"].sum() + sb["A"].sum()), float(sb["B"].sum())]
    ok = diff < 1e-3 and base_same and all(abs(x - 1) < 1e-9 for x in sums)
    return dict(passed=ok, max_abs_diff_AB=diff, tau0_equals_base=base_same, sbar_sums=sums)


def p_ch(seed, mut, ex):
    d = list(ex.map(ch_job, [(mut, seed, r) for r in range(10)]))
    return dict(passed=float(np.median(d)) < 0.02, median=float(np.median(d)), runs=len(d))


def synth_writers(rng, cm, n_w=17, n_u=20, L=650, perturbed=True):
    truths, writers = [], []
    for _ in range(n_w):
        tm = perturb(cm, rng) if perturbed else cm
        truths.append(tm)
        writers.append([unit_of(s, i) for i, s in enumerate(H.sample(tm, [L] * n_u, rng))])
    return truths, writers


def pools_for(writers, Hh, structs, start):
    out, decs = [], 0
    for w in range(len(writers)):
        P = {}
        for s in structs:
            m, sb, d, _ = ml.fit_pool_excl(dict(writers=writers, H=Hh, w=w, start=start[ml.sname(s)]))
            P[ml.sname(s)] = (m, sb)
            decs += d["decreases"]
        out.append(P)
    return out, decs


def p_pool_leak(seed, mut, ex):
    """P-POOL・P-LEAK・P-INF・P-PR1（K = 3 のふつうの HMM・全 τ（∞ を含む））。"""
    rng = np.random.default_rng([seed, 6])
    cm = common_model(rng)
    truths, writers = synth_writers(rng, cm)
    Hh, ks, s = 5, [1, 15], ("hmm", 3)
    pools, pdecs = pools_for(writers, Hh, [s], {"hmm3": cm})
    res = list(ex.map(em_job, [(mut, wu, Hh, ks, pools[w], seed, w, [s], None, False) for w, wu in enumerate(writers)]))
    results = {w: dict(em=r) for w, r in enumerate(res)}
    medk = {}
    for k in ks:
        vals = ml.em_values(results, list(results), k, s)
        d = []
        for w in results:
            t_o = ml.select_other(vals, w, ml.tau_cands())
            rk = results[w]["em"]["k"][str(k)]["self"]["hmm3"]
            d.append(rk[t_o][0] - rk["0"][0])
        medk[k] = float(np.median(d))
    pool_ok = medk[1] > 0 and medk[15] < medk[1]
    leak = {}
    for k in ks:
        for t in ml.TAU_KEYS:
            d = []
            for w in results:
                tl, tn = honest_ll(truths[w], [u["seqs"][0] for u in writers[w][-Hh:]])
                d.append(results[w]["em"]["k"][str(k)]["self"]["hmm3"][t][0] - tl / tn)
            leak["k%d_tau%s" % (k, t)] = float(np.median(d))
    decs = pdecs + sum(decs_of(r) for r in res)
    pr1_dev, pr1_med_dev = 0.0, 0.0
    for k in ks:
        ws = list(results)
        for j in (0, 1):
            got = ml.pool_r1_values(results, ws, k, "hmm3", j)
            want = [results[w]["em"]["pool"]["hmm3"][j] - results[w]["em"]["k"][str(k)]["r1"][j] for w in ws]
            pr1_dev = max(pr1_dev, float(np.max(np.abs(np.array(got) - np.array(want)))))
            st = ml.delta_stats(got, np.random.default_rng(0))
            pr1_med_dev = max(pr1_med_dev, abs(st["median"] - float(np.quantile(np.array(want), 0.5, method="inverted_cdf"))))
    pr1 = dict(passed=bool(pr1_dev < 1e-12 and pr1_med_dev < 1e-12), max_abs_dev=pr1_dev, median_dev=pr1_med_dev)
    # P-INF: τ = ∞ は w を除く共通（全員の共通ではない）
    full_m, _, dfull, _ = ml.fit_pool_excl(dict(writers=writers, H=Hh, w=None, start=cm))
    decs += dfull["decreases"]
    wi = list(range(4))
    rinf = list(ex.map(em_job, [(mut, writers[w], Hh, [3], pools[w], seed, w, [s], {"hmm3": full_m}, False) for w in wi]))
    decs += sum(decs_of(r) for r in rinf)
    eq_eval, full_diff = True, []
    for w, r in zip(wi, rinf):
        eq_eval = eq_eval and r["k"]["3"]["self"]["hmm3"][ml.INF] == r["pool"]["hmm3"]
        ev = ml.eval_of(writers[w], Hh)
        full_diff.append(abs(ev.ll(full_m)[0] - ev.ll(pools[w]["hmm3"][0])[0]))
    pinf = dict(passed=bool(eq_eval and min(full_diff) > 0), eval_equal_to_excl_pool=bool(eq_eval),
                min_abs_full_minus_excl=min(full_diff))
    return (dict(passed=pool_ok, median_other_minus_tau0=medk), dict(leak_medians=leak), decs, pr1, pinf)


def pool_full_job(args):
    mut, job = args
    set_all(mut)
    return ml.fit_pool_full(job)


def pool_excl_job(args):
    mut, job = args
    set_all(mut)
    return ml.fit_pool_excl(job)


def p_ar_leak(seed, mut, ex):
    """P-AR・P-LEAK・P-TAU（AR の合成・本計算と同じ経路: 全員の共通 10 開始点 → w を除く共通 → 本人）。"""
    rng = np.random.default_rng([seed, 7])
    structs = [("ar", 2), ("ar", 1)]
    out, leak, decs, tau_med, mode_med = {}, {}, 0, None, None
    for ci, case in enumerate(("A", "B")):
        tm = ar_model(rng, 2) if case == "A" else ar_model(rng, 1)
        writers = [[unit_of(s, i) for i, s in enumerate(H.sample(tm, [650] * 10, rng))] for _ in range(17)]
        full = list(ex.map(pool_full_job, [(mut, dict(writers=writers, H=5, s=s, seed=seed + 100 * (ci + 1))) for s in structs]))
        decs += sum(d["decreases"] for _, d in full)
        jobs = [(mut, dict(writers=writers, H=5, w=w, start=full[j][0])) for w in range(17) for j in range(len(structs))]
        pres = list(ex.map(pool_excl_job, jobs, chunksize=1))
        pools = [{ml.sname(s): pres[w * len(structs) + j][:2] for j, s in enumerate(structs)} for w in range(17)]
        decs += sum(p[2]["decreases"] for p in pres)
        res = list(ex.map(em_job, [(mut, writers[w], 5, [5], pools[w], seed + 100 * (ci + 1), w, structs, None, case == "A")
                                   for w in range(17)]))
        d_ar = []
        for w, r in enumerate(res):
            rk = r["k"]["5"]
            d_ar.append(rk["self"]["ar2"]["0"][0] - rk["r1"][0])
            tl, tn = honest_ll(tm, [u["seqs"][0] for u in writers[w][-5:]])
            for s in structs:
                for t in ml.TAU_KEYS:
                    leak.setdefault("%s_%s_tau%s" % (case, ml.sname(s), t), []).append(rk["self"][ml.sname(s)][t][0] - tl / tn)
            decs += decs_of(r)
        out[case] = float(np.median(d_ar))
        if case == "A":
            tau_med, mode_med = {}, {}
            for t in [t for t in ml.TAUS_FIT if t >= 1000]:
                d, dm = [], []
                for w, r in enumerate(res):
                    m, pm = r["fits"]["ar2"]["5"][str(t)], pools[w]["ar2"][0]
                    d.append(float(max(np.abs(m["A"] - pm["A"]).max(), np.abs(m["C"] - pm["C"]).max())))
                    mode = H.normalize("ar", pools[w]["ar2"][1])
                    dm.append(float(max(np.abs(m["A"] - mode["A"]).max(), np.abs(m["C"] - mode["C"]).max())))
                tau_med[str(t)] = float(np.median(d))
                mode_med[str(t)] = float(np.median(dm))
            # 床: w を除く共通の母数と事前分布の最頻値の差（共通は基の擬似度数を含むので 0 にならない・tau-extend の判断 6）
            floor = float(np.median([max(np.abs(pools[w]["ar2"][0]["A"] - H.normalize("ar", pools[w]["ar2"][1])["A"]).max(),
                                         np.abs(pools[w]["ar2"][0]["C"] - H.normalize("ar", pools[w]["ar2"][1])["C"]).max())
                                     for w in range(17)]))
    ok = out["A"] > 0 and out["B"] <= 0.002
    tv = [mode_med[str(t)] for t in ml.TAUS_FIT if t >= 1000]
    # 判断 44: 共通との差の上限は「床 + 0.02」（tau-extend の 0.02 は床 0.0064 の合成での値。UB の SEED の合成では床が 0.0265）
    tau_ok = all(b <= a for a, b in zip(tv, tv[1:])) and tv[-1] < 0.02 and tau_med[str(ml.TAUS_FIT[-1])] < floor + 0.02
    return (dict(passed=ok, median_ar2_minus_r1=out), {k: float(np.median(v)) for k, v in leak.items()}, decs,
            dict(passed=bool(tau_ok), median_max_abs_diff_AC=tau_med, median_max_abs_diff_AC_to_prior_mode=mode_med,
                 median_pool_vs_prior_mode=floor))


def p_s():
    """分け方と共通の単位（tau-extend の P-S を UB の n = 3・H = 1・k ∈ {1, 2} と一般の範囲で）。"""
    ok = True
    for Hh in (1, 5):
        for n in range(Hh + 1, 40):
            for k in range(1, n - Hh + 1):
                ok = ok and ml.check_split(n, k, Hh)
    ok = ok and all(ml.check_split(3, k, ml.H_UB) for k in ml.KS)
    for Hh in (1, 5):
        writers = [[dict(tag=(w, i)) for i in range(n)] for w, n in enumerate([3, 8, 12, Hh, Hh + 1, 30])]
        for w in range(len(writers)):
            tags = {u["tag"] for u in ml.pool_units(writers, Hh, exclude=w)}
            ok = ok and all(t[0] != w for t in tags)
            for v, ss in enumerate(writers):
                if len(ss) >= Hh + 1:
                    ok = ok and not any((v, i) in tags for i in range(len(ss) - Hh, len(ss)))
    return dict(passed=bool(ok))


def p_oth(seed):
    rng = np.random.default_rng([seed, 11])
    vals = {0: {"a": 1.0, "b": 0.0}, 1: {"a": 0.0, "b": 1.0}, 2: {"a": 0.3, "b": 0.3}}
    base = ml.select_other(vals, 2, ["a", "b"])
    ok = ml.select_other({**vals, 2: {"a": -10.0, "b": 10.0}}, 2, ["a", "b"]) == base
    for _ in range(200):
        n = int(rng.integers(3, 8))
        v = {i: {c: float(rng.normal()) for c in "abcd"} for i in range(n)}
        w = int(rng.integers(0, n))
        b = ml.select_other(v, w, list("abcd"))
        v[w] = {c: float(rng.normal() * 100) for c in "abcd"}
        ok = ok and ml.select_other(v, w, list("abcd")) == b
    return dict(passed=bool(ok))


def separate_select(values, w, snames, taus):
    vs = [v for v in values if v != w]
    best, bv = None, None
    for s in snames:
        xs = []
        for v in vs:
            others = [u for u in values if u != v]
            tb, tbv = None, None
            for t in taus:
                m = float(np.median([values[u][(s, t)] for u in others]))
                if tbv is None or m > tbv:
                    tb, tbv = t, m
            xs.append(values[v][(s, tb)])
        m = float(np.median(xs))
        if bv is None or m > bv:
            best, bv = (s, None), m
    return best[0]


def brute_joint(values, w, cands):
    vs = [v for v in values if v != w]
    meds = np.array([np.median([values[v][c] for v in vs]) for c in cands])
    return cands[int(np.argmax(meds))]


def p_joint(seed):
    rng = np.random.default_rng([seed, 15])
    snames, taus = ["a", "b"], ["t2", "t1", "t0"]
    cands = [(s, t) for t in taus for s in snames]
    ok, found = True, None
    for _ in range(2000):
        v = {i: {c: float(rng.normal()) for c in cands} for i in range(7)}
        if separate_select(v, 0, snames, taus) != ml.select_joint(v, 0, cands)[0]:
            found = v
            break
    if found is not None:
        b = ml.select_joint(found, 0, cands)
        ok = ok and b == brute_joint(found, 0, cands)
        ok = ok and ml.select_joint({**found, 0: {c: float(rng.normal() * 100) for c in cands}}, 0, cands) == b
    for _ in range(200):
        n = int(rng.integers(3, 9))
        v = {i: {c: float(rng.normal()) for c in cands} for i in range(n)}
        w = int(rng.integers(0, n))
        b = ml.select_joint(v, w, cands)
        ok = ok and b == brute_joint(v, w, cands)
        v[w] = {c: float(rng.normal() * 100) for c in cands}
        ok = ok and ml.select_joint(v, w, cands) == b
    jc = ml.joint_cands()
    order_ok = ([c[0] for c in jc[:4]] == ["hmm3", "ar1", "ar2", "ar3"] and all(c[1] == ml.INF for c in jc[:4])
                and jc[-1] == ("ar3", "0") and len(jc) == 36)
    return dict(passed=bool(ok and found is not None and order_ok), made_example_found=found is not None, cand_order_ok=bool(order_ok))


# ---------------------------------------------------------------- 対称の当て直し（split の selftest_sym を UB の形に）
def sym_setup(seed, tag, n_u=9):
    rng = np.random.default_rng([seed, tag])
    m = ar_model(rng, 2)
    writers = [[unit_of(s, i) for i, s in enumerate(H.sample(m, [80] * n_u, rng))] for _ in range(4)]
    full = {ml.sname(s): ml.fit_pool_full(dict(writers=writers, H=5, s=s, seed=seed))[0] for s in ml.STRUCTS}
    return writers, full


def pools_one(writers, full, w, alpha=1.0, H_=5):
    out = {}
    for s in ml.STRUCTS:
        pm, sb, _, _ = ml.fit_pool_excl(dict(writers=writers, H=H_, w=w, start=full[ml.sname(s)], alpha=alpha))
        out[ml.sname(s)] = (pm, sb)
    return out


def p_replay(seed):
    """合成の書き手で、倍率 1 の対称の当て直しの本人 ar3 が本計算の em_writer の ar3 とビットまで同じ（同じ開始点を使う）。"""
    writers, full = sym_setup(seed, 21, n_u=10)
    ok, n = True, 0
    for w in (0, 2):
        pools = pools_one(writers, full, w)
        ks = [1, 2, 5]
        res, starts = ml.em_writer(writers[w], 5, ks, pools, np.random.default_rng([seed + 10, w]), keep_starts=True)
        mine = ml.sym_writer(writers[w], 5, ks, ["1"], {"1": pools["ar3"]}, starts, seed_alt=[seed + 12, w])
        for k in ks:
            for t in map(str, ml.TAUS_FIT):
                ok = ok and mine["1"][str(k)][t] == res["k"][str(k)]["self"]["ar3"][t]
                n += 1
    return dict(passed=bool(ok), compared=n)


def p_replay03(seed):
    """倍率 0.03 の当て直しが、本計算の em_writer の基を 0.03 倍に差し替えた独立の参照と同じで、倍率 1 とは違う。"""
    writers, full = sym_setup(seed, 24)
    pools = pools_one(writers, full, 1)
    ks = [3]
    _, starts = ml.em_writer(writers[1], 5, ks, pools, np.random.default_rng([seed + 10, 1]), keep_starts=True)
    orig = H.base_prior
    H.base_prior = lambda kind, K: {k: v * 0.03 for k, v in orig(kind, K).items()}
    try:
        ref = ml.em_writer(writers[1], 5, ks, pools, np.random.default_rng([seed + 10, 1]))
    finally:
        H.base_prior = orig
    pa = {"0.03": pools["ar3"], "1": pools["ar3"]}
    mine = ml.sym_writer(writers[1], 5, ks, ["0.03"], pa, starts, seed_alt=[seed + 12, 1])
    one = ml.sym_writer(writers[1], 5, ks, ["1"], pa, starts, seed_alt=[seed + 12, 1])
    ts = list(map(str, ml.TAUS_FIT))
    ok = all(mine["0.03"]["3"][t] == ref["k"]["3"]["self"]["ar3"][t] for t in ts) and \
        any(mine["0.03"]["3"][t] != one["1"]["3"][t] for t in ts)
    return dict(passed=bool(ok))


def p_symprior(seed):
    rng = np.random.default_rng([seed, 22])
    ok = True
    for kind, K in (("ar", 3), ("hmm", 3)):
        base = H.base_prior(kind, K)
        sb = {k: rng.random(v.shape) for k, v in base.items()}
        p = ml.prior_sym(kind, K, 1e5, sb, 0.03)
        ok = ok and all(np.array_equal(p[k], base[k] * 0.03 + 1e5 * sb[k]) for k in base)
        p1, q1 = ml.prior_sym(kind, K, 1e5, sb, 1.0), H.make_prior(kind, K, 1e5, sb)
        ok = ok and all(np.array_equal(p1[k], q1[k]) for k in base)
        ok = ok and all(np.array_equal(ml.prior_sym(kind, K, 0, None, 0.03)[k], base[k] * 0.03) for k in base)
        ok = ok and all(np.array_equal(ml.prior_alpha(kind, K, 1.0)[k], base[k]) for k in base)
        ok = ok and all(np.array_equal(ml.prior_alpha(kind, K, 0.3)[k], base[k] * 0.3) for k in base)
    return dict(passed=bool(ok))


def fake_results(ws, rng, scale=1.0):
    """選びと集計の対照用の値（書き手ごと）。"""
    R = {}
    for v in ws:
        R[v] = dict(em=dict(k={str(k): dict(r1=[float(rng.normal()), None]) for k in ml.KS}),
                    sym={a: {str(k): {t: [float(rng.normal() * scale), None] for t in map(str, ml.TAUS_FIT)} for k in ml.KS}
                         for a in ml.ALPHAS})
    PA = {v: {a: [float(rng.normal()), None] for a in ml.ALPHAS} for v in ws}
    return R, PA


def p_selw(seed):
    """対称の選び（2 段と τ 他人）に、w = 0 の本人' と共通(α) を書き換えて渡しても w = 0 の選びが変わらない（乱数 200 回・α* は書き手で分かれる）。"""
    rng = np.random.default_rng([seed, 23])
    ws = list(range(8))
    flips = 0
    for _ in range(200):
        R, PA = fake_results(ws, rng)
        astar = {v: ml.ALPHAS[int(rng.integers(0, 5))] for v in ws}
        a = ml.sym_picks(R, PA, ws, 1, astar)
        R2, PA2 = fake_results([0], rng, scale=10.0)
        R[0]["sym"] = R2[0]["sym"]
        PA[0] = {x: [y[0] * 10, None] for x, y in PA2[0].items()}
        b = ml.sym_picks(R, PA, ws, 1, astar)
        flips += (a[0][0] != b[0][0]) + (a[1][0] != b[1][0])
    return dict(passed=bool(flips == 0), flips=int(flips))


def p_alphaw(seed):
    """α の選びに、w = 0 の共通(α) を書き換えて渡しても w = 0 の α* が変わらない（乱数 200 回）。同点は 1 倍が先。"""
    rng = np.random.default_rng([seed, 25])
    ws = list(range(8))
    flips = 0
    for _ in range(200):
        PA = {v: {a: [float(rng.normal()), None] for a in ml.ALPHAS} for v in ws}
        a = ml.alpha_star(PA, ws)[0]
        PA[0] = {x: [float(rng.normal() * 100), None] for x in ml.ALPHAS}
        flips += a != ml.alpha_star(PA, ws)[0]
    tie = ml.alpha_star({v: {a: [0.0, None] for a in ml.ALPHAS} for v in ws}, ws)
    return dict(passed=bool(flips == 0 and set(tie.values()) == {"1"}), flips=int(flips))


def p_symcell():
    """手の例（書き手 6 人・k = 1・α* はすべて 0.03）: 本人' は有限の τ で共通(0.03) − 1e-3（10^6 だけ +2e-3）、共通(0.03) は −1.0、
    r1 は −1.1、共通(1) は −1.0005。対称 2 段は 10^6 を選び、本人' − 共通(α*) = +2e-3、本人' − r1 = +0.102、本人' − 共通(1) = +2.5e-3。
    有限の τ をすべて悪くすると ∞ が選ばれ、本人' − 共通(α*) はちょうど 0。主の量の取り出しと読みの言葉も手の値で照らす。"""
    ws = list(range(6))
    def build(good):
        R = {v: dict(em=dict(k={str(k): dict(r1=[-1.1, None]) for k in ml.KS}),
                     sym={"0.03": {str(k): {t: [((-1.0 + 2e-3) if t == "1000000" else (-1.0 - 1e-3)) if good else -1.5, None]
                                            for t in map(str, ml.TAUS_FIT)} for k in ml.KS}}) for v in ws}
        PA = {v: {"0.03": [-1.0, None], "1": [-1.0005, None]} for v in ws}
        return R, PA
    astar = {v: "0.03" for v in ws}
    R, PA = build(True)
    C = ml.sym_cell(R, PA, ws, 1, astar, np.random.default_rng(0))
    j = C["all"]["joint"]
    ok = abs(j["self_minus_poolA"]["median"] - 2e-3) < 1e-12 and abs(j["self_minus_r1"]["median"] - 0.102) < 1e-12
    ok = ok and abs(j["self_minus_pool1"]["median"] - 2.5e-3) < 1e-12 and C["chosen_tau_joint_region"]["high_finite_end"] == 6
    ok = ok and abs(C["all"]["tau_other"]["self_minus_poolA"]["median"] - 2e-3) < 1e-12
    Rb, PAb = build(False)
    Cb = ml.sym_cell(Rb, PAb, ws, 1, astar, np.random.default_rng(0))
    ok = ok and Cb["all"]["joint"]["self_minus_poolA"]["median"] == 0.0 and Cb["chosen_tau_joint_region"]["inf"] == 6
    # 読みの言葉（conditions U4）
    st = lambda m, neg=0.0: dict(median=m, worse_share=neg)  # noqa: E731
    ok = ok and ml.word_q1(st(-1e-3, 0.8)) == "再現した" and ml.word_q1(st(-1e-3, 0.79)) == "部分"
    ok = ok and ml.word_q1(st(0.0, 1.0)) == "再現しなかった" and ml.word_q1(st(-1e-3, 0.49)) == "再現しなかった"
    ok = ok and ml.word_q2(1e-2, 1e-3, 1e-3) == "再現した" and ml.word_q2(1e-2, 1e-3, 2e-3) == "部分"
    ok = ok and ml.word_q2(1e-2, 4e-3, 0.0) == "再現しなかった" and ml.word_q2(0.0, -1.0, -1.0).startswith("再現しなかった（")
    ok = ok and ml.word_q2(1e-2, -5e-3, -1e-3) == "再現した" and ml.word_q2(1e-2, 3e-3, 0.0) == "部分"
    ok = ok and ml.panel_word("部分", "部分") == "部分" and ml.panel_word("部分", "再現した") == "k で分かれる"
    return dict(passed=bool(ok))


# ---------------------------------------------------------------- UB の対照
def lines_of(evs):
    return ["%s %s %d\n" % (n, "KeyDown" if d else "KeyUp", t) for n, d, t in evs]


def p_ubmap():
    """adapter の写しが U1 の表の全部の枝で、作った行と一致する（m-ub1: Shift の判定を外す・m-ub2: KeyUp も押下にする）。"""
    E = [("LButton,", False, 500),  # 最初の行（KeyUp）: 時刻の 0 点
         ("A", True, 700), ("A", False, 760),
         ("LShiftKey", True, 800), ("D1", True, 820), ("D1", False, 830), ("Oemcomma", True, 840), ("Oemcomma", False, 845),
         ("OemPeriod", True, 850), ("B", True, 855), ("LShiftKey", False, 860),
         ("D1", True, 870), ("Oemcomma", True, 880), ("OemPeriod", True, 890),
         ("LControlKey", True, 900), ("C", True, 910), ("D5", True, 915), ("LControlKey", False, 920), ("C", True, 930),
         ("LMenu", True, 940), ("F", True, 945), ("LMenu", False, 950), ("RMenu", True, 951), ("Space", True, 952),
         ("RMenu", False, 953), ("LWin", True, 955), ("D", True, 960), ("LWin", False, 965),
         ("RShiftKey", True, 966), ("RControlKey", True, 967), ("D2", True, 968), ("RControlKey", False, 969),
         ("D2", True, 970), ("RShiftKey", False, 971),
         ("E", True, 1000), ("E", True, 1030), ("E", True, 1060), ("E", False, 1070),
         ("NumPad3", True, 1100), ("F5", True, 1110), ("Escape", True, 1120), ("Return", True, 1130), ("Back", True, 1140),
         ("Delete", True, 1150), ("Tab", True, 1160), ("Space", True, 1170), ("Next", True, 1180), ("Left", True, 1190),
         ("VolumeMute", True, 1200), ("BrowserBack", True, 1205), ("LButton,", True, 1210), ("Decimal", True, 1220),
         ("Oem7", True, 1230), ("Add", True, 1240), ("Capital", True, 1250), ("NumLock", True, 1260), ("Insert", True, 1270),
         ("PageUp", True, 1280), ("Home", True, 1290), ("End", True, 1300), ("Up", True, 1310), ("Down", True, 1320),
         ("Right", True, 1330), ("Apps", True, 1340), ("Divide", True, 1350), ("OemQuestion", True, 1360),
         ("Oemtilde", True, 1370), ("Subtract", True, 1380), ("PrintScreen", True, 1390), ("Pause", True, 1400),
         ("Clear", True, 1410), ("Scroll", True, 1420), ("RWin", True, 1430), ("RWin", False, 1440), ("D0", True, 1450)]
    want = [(200, "alphabetic"),
            (300, "modifier"), (320, "punctuation"), (340, "punctuation"), (350, "punctuation"), (355, "alphabetic"),
            (370, "numeric"), (380, "sentence_punctuation"), (390, "sentence_punctuation"),
            (400, "modifier"), (410, "other"), (415, "other"), (430, "alphabetic"),
            (440, "modifier"), (445, "other"), (451, "modifier"), (452, "other"), (455, "modifier"), (460, "other"),
            (466, "modifier"), (467, "modifier"), (468, "other"), (470, "punctuation"),
            (500, "alphabetic"), (530, "alphabetic"), (560, "alphabetic"),
            (600, "numeric"), (610, "function"), (620, "escape"), (630, "enter"), (640, "backspace"), (650, "delete"),
            (660, "tab"), (670, "space"), (680, "navigation"), (690, "navigation"), (700, "other"), (705, "other"),
            (710, "other"), (720, "sentence_punctuation"), (730, "punctuation"), (740, "punctuation"), (750, "modifier"),
            (760, "modifier"), (770, "other"), (780, "navigation"), (790, "navigation"), (800, "navigation"),
            (810, "navigation"), (820, "navigation"), (830, "navigation"), (840, "other"), (850, "punctuation"),
            (860, "punctuation"), (870, "punctuation"), (880, "punctuation"), (890, "other"), (900, "other"), (910, "other"),
            (920, "modifier"), (930, "modifier"), (950, "numeric")]
    st = {}
    t0, got = AD.presses_from_lines(lines_of(E), st)
    ok = t0 == 200 and got == want
    # 集計の数（規則には使わない・build_check.json に出す）: Ctrl・Alt・Win の押下中に other になった押下 6 つ・終わりに何も押下中でない
    ok = ok and st == dict(other_by_ctrl_alt_win=6, held_cawin_at_end=False, held_shift_at_end=False)
    st2 = {}
    AD.presses_from_lines(lines_of([("LShiftKey", True, 0), ("LControlKey", True, 1), ("A", True, 2)]), st2)
    ok = ok and st2 == dict(other_by_ctrl_alt_win=1, held_cawin_at_end=True, held_shift_at_end=True)
    stops = 0
    for bad in (("Foo", True, 1), ("Browse", True, 1), ("Fx", True, 1)):
        try:
            AD.presses_from_lines(lines_of([("A", True, 0), bad]))
        except ValueError:
            stops += 1
    try:
        AD.presses_from_lines(lines_of([("A", True, 0), ("LControlKey", True, 1), ("Foo", True, 2)]))
    except ValueError:
        stops += 1
    try:
        AD.presses_from_lines(["A KeyPress 3\n", "A KeyDown 4\n"])
    except ValueError:
        stops += 1
    known = set(BO.symbolizer.load_constants()["key_categories"]["feature"]) | \
        set(BO.symbolizer.load_constants()["key_categories"]["ignored"])
    cats_ok = all(c in known for _, c in got)
    return dict(passed=bool(ok and stops == 5 and cats_ok), rows_equal=bool(got == want), t0_ok=t0 == 200,
                stops=stops, categories_known=bool(cats_ok))


def p_ubsplit():
    """合成の書き手（3 セッション）で、評価はセッション 2 だけ、k = 1 はセッション 1、k = 2 はセッション 0 と 1、
    共通に w とすべての書き手のセッション 2 が入らない（m-ub3: 共通にセッション 2 を入れる）。"""
    writers = [[dict(tag=(w, s), session=s) for s in range(3)] for w in range(6)]
    ok = True
    for w in range(6):
        tr1, te = ml.split(3, 1, ml.H_UB)
        tr2, _ = ml.split(3, 2, ml.H_UB)
        ok = ok and [writers[w][i]["session"] for i in te] == [2]
        ok = ok and [writers[w][i]["session"] for i in tr1] == [1] and [writers[w][i]["session"] for i in tr2] == [0, 1]
        pu = ml.pool_units(writers, ml.H_UB, exclude=w)
        ok = ok and all(u["tag"][0] != w for u in pu) and all(u["session"] != 2 for u in pu) and len(pu) == 10
    # 本計算の経路（em_writer）: 評価の単位の記号の数がセッション 2 の長さ、学習の記号の数が k の単位の和
    rng = np.random.default_rng(5)
    units = [unit_of(rng.integers(0, 26, L), s) for s, L in enumerate((300, 200, 150))]
    pools = {"hmm3": (common_model(rng), None)}
    pools["hmm3"] = (pools["hmm3"][0], {k: v / 1.0 for k, v in H.base_prior("hmm", 3).items()})
    r = ml.em_writer(units, ml.H_UB, ml.KS, pools, np.random.default_rng(1), structs=[("hmm", 3)])
    ok = ok and r["n_eval"] == 150 and r["k"]["1"]["n_train"] == 200 and r["k"]["2"]["n_train"] == 500
    return dict(passed=bool(ok))


def p_ubhold():
    """名簿の書き手のファイルが記号化の入力に 1 つも入らない。名簿は SEED で決まり、群ごとに 22 人（m-ub4: 名簿を読まずに全員）。"""
    seed = int(open(os.path.join(HERE, "..", "SEED")).read().strip())
    r1, r2 = HO.roster(seed), HO.roster(seed)
    names = ["%03d%d%d%d.txt" % (u, s, 0 if u <= 75 else s, t) for u in range(1, 149) for s in range(3) for t in range(2)]
    keep, present = BO.select_files(names + ["GenderInfo.txt"], r1)
    held = {u for v in r1.values() for u in v}
    ok = r1 == r2 and len(r1["baseline"]) == 22 and len(r1["rotation"]) == 22
    ok = ok and all(1 <= int(u) <= 75 for u in r1["baseline"]) and all(76 <= int(u) <= 148 for u in r1["rotation"])
    ok = ok and not any(f[1] in held for f in keep) and len(keep) == (148 - 44) * 6 and len(present) == 44 * 6
    return dict(passed=bool(ok), kept=len(keep), held_files_present=len(present))


# ---------------------------------------------------------------- レビューの後に足した対照（判断 45）
def p_mainq():
    """主の量の取り出し（main_quantities）と読み（readings）を、手で作ったセルで照らす（y7: G に hmm3 − r1 を取る）。"""
    def st(m, neg=0.0):
        return dict(median=m, q25=m, q75=m, n=10, better_share=0.0, worse_share=neg, ci=None)

    def cell(G, R, Rs, C1, C2, neg):
        return dict(structs={"hmm3": {"tau_other": {"all/self_minus_pool_same": st(G), "all/self_minus_r1": st(C1, neg)}}},
                    two_stage={"other": {"two_stage_other": {"all/self_minus_pool_same": st(R), "all/self_minus_r1": st(C2)}}},
                    sym={"all": {"joint": {"self_minus_poolA": st(Rs)}}})
    mq = ml.main_quantities(cell(1.0, 2.0, 3.0, 4.0, 5.0, 0.0))
    ok = [mq[x]["median"] for x in ("G", "R", "Rs", "C_hmm3", "C_two_stage")] == [1.0, 2.0, 3.0, 4.0, 5.0]
    S = {"a": {"1": cell(1e-2, 1e-4, 1e-4, -1e-3, -1e-3, 0.9), "2": cell(-1e-3, 1e-4, 1e-4, 1e-3, 1e-3, 0.1)},
         "b": {"1": cell(1e-3, 5e-4, 0.0, -1e-3, -1e-3, 0.6), "2": cell(-1.0, 0.0, 0.0, -1e-3, -1e-3, 0.6)},
         "c": {"1": cell(1e-2, 2e-3, 0.0, -1e-3, -1e-3, 0.85), "2": cell(1e-2, 2e-3, 0.0, -1e-3, -1e-3, 0.95)}}
    rd = ml.readings(S)
    want = {"a": ("再現した", "再現した", "再現しなかった", "再現しなかった（比べの前提が無い）", "k で分かれる", "k で分かれる"),
            "b": ("部分", "再現しなかった", "部分", "再現しなかった（比べの前提が無い）", "部分", "再現しなかった"),
            "c": ("再現した", "部分", "再現した", "部分", "再現した", "部分")}
    got = {p: (r["cells"]["1"]["Q1"], r["cells"]["1"]["Q2"], r["cells"]["2"]["Q1"], r["cells"]["2"]["Q2"], r["Q1"], r["Q2"])
           for p, r in rd.items()}
    return dict(passed=bool(ok and got == want), extract_ok=bool(ok), readings_ok=got == want)


def p_sela():
    """α* が書き手で分かれる手の例（6 人・k = 1）: w = 0 だけ α* = 0.03、他は 1。倍率 0.03 では全員 τ = 100 が良く、倍率 1 では
    全員 τ = 10^6 が良い。w = 0 の対称の選びは v の「w の α*（0.03）での値」を使うので 100、w = 1 は 10^6
    （y8: v 自身の α* を使うと w = 0 も 10^6 になる）。"""
    ws = list(range(6))
    def vals(best):
        return {t: [(-1.0 + 2e-3) if t == best else (-1.0 - 1e-3), None] for t in map(str, ml.TAUS_FIT)}
    R = {v: dict(em=dict(k={"1": dict(r1=[-1.1, None])}), sym={"0.03": {"1": vals("100")}, "1": {"1": vals("1000000")}})
         for v in ws}
    PA = {v: {"0.03": [-1.0, None], "1": [-1.0, None]} for v in ws}
    astar = {v: ("0.03" if v == 0 else "1") for v in ws}
    pj, pt = ml.sym_picks(R, PA, ws, 1, astar)
    ok = pj[0] == "100" and pt[0] == "100" and pj[1] == "1000000" and pt[1] == "1000000"
    return dict(passed=bool(ok), picks_w0=[pj[0], pt[0]], picks_w1=[pj[1], pt[1]])


def p_run(seed):
    """run() を合成の obs.pkl（2 課題 × 群ごとに 6 人 × 3 セッション・1 単位 60 記号）で最後まで通す（形と書き出しだけを見る・値は見ない）。"""
    import pickle
    import tempfile
    rng = np.random.default_rng([seed, 31])
    m = ar_model(rng, 2)
    obs = {}
    for u in list(range(1, 7)) + list(range(76, 82)):
        for ti in range(2):
            for s, seq in enumerate(H.sample(m, [60] * 3, rng)):
                obs[("%03d" % u, s, ti)] = dict(group="baseline" if u <= 75 else "rotation", keyboard=0 if u <= 75 else s,
                                                seq=seq.astype(np.int8), pflag=rng.random(60) < 0.7)
    old = os.environ.get("GSE_ML_RAW")
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "obs.pkl")
        pickle.dump(obs, open(p, "wb"))
        os.environ["GSE_ML_RAW"] = os.path.join(td, "raw")
        try:
            ml.run(p, seed, td, NPROC, run_id="p-run")
        finally:
            if old is None:
                os.environ.pop("GSE_ML_RAW", None)
            else:
                os.environ["GSE_ML_RAW"] = old
        S = json.load(open(os.path.join(td, "summary.json"), encoding="utf-8"))
        raw = json.load(open(os.path.join(td, "raw.json")))
        tables = os.path.exists(os.path.join(td, "tables.md"))
    panels = sorted(S["panels"])
    ok = panels == ["copy_rot", "copy_same", "free_rot", "free_same"] and tables
    ok = ok and all(sorted(S["panels"][p]) == ["1", "2"] and S["panels"][p]["1"]["writers"] == 6 for p in panels)
    ok = ok and all(ml.main_quantities(S["panels"][p][k])["G"]["n"] == 6 for p in panels for k in ("1", "2"))
    ok = ok and sorted(S["readings"]) == panels and sorted(raw) == ["copy", "free"] and all(len(raw[t]) == 12 for t in raw)
    ok = ok and all(set(raw[t]["0"]["sym"]) >= {"1"} for t in raw)
    return dict(passed=bool(ok), panels=panels)


# ---------------------------------------------------------------- 入口
def main(seed, out, only, mut, run_id):
    set_all(mut)
    t0 = time.time()
    want = set(only) if only else set(NAMES)
    R = dict(run_id=run_id, mutate=mut)
    simple = {"P-XI": p_xi, "P-BATCH": p_batch, "P-EM3": p_em3, "P-AR1": p_ar1, "P-PRIOR": p_prior, "P-OTH": p_oth,
              "P-JOINT": p_joint, "P-REPLAY": p_replay, "P-REPLAY03": p_replay03, "P-SYMPRIOR": p_symprior,
              "P-SELW": p_selw, "P-ALPHAW": p_alphaw, "P-RUN": p_run}
    for nm, f in simple.items():
        if nm in want:
            R[nm] = f(seed)
    for nm, f in (("P-S", p_s), ("P-SYMCELL", p_symcell), ("P-UBMAP", p_ubmap), ("P-UBSPLIT", p_ubsplit),
                  ("P-UBHOLD", p_ubhold), ("P-MAINQ", p_mainq), ("P-SELA", p_sela)):
        if nm in want:
            R[nm] = f()
    decs = 0
    if want & {"P-CH", "P-POOL", "P-AR", "P-LEAK", "P-EM2", "P-INF", "P-PR1", "P-TAU"}:
        with ProcessPoolExecutor(NPROC) as ex:
            if "P-CH" in want:
                R["P-CH"] = p_ch(seed, mut, ex)
            if want & {"P-POOL", "P-LEAK", "P-EM2", "P-INF", "P-PR1"}:
                pool, leak_pool, d1, pr1, pinf = p_pool_leak(seed, mut, ex)
                decs += d1
                for nm, v in (("P-POOL", pool), ("P-PR1", pr1), ("P-INF", pinf)):
                    if nm in want:
                        R[nm] = v
            if want & {"P-AR", "P-LEAK", "P-EM2", "P-TAU"}:
                ar, leak_ar, d2, ptau = p_ar_leak(seed, mut, ex)
                decs += d2
                for nm, v in (("P-AR", ar), ("P-TAU", ptau)):
                    if nm in want:
                        R[nm] = v
    if "P-LEAK" in want:
        allv = dict(leak_pool["leak_medians"], **leak_ar)
        R["P-LEAK"] = dict(passed=max(allv.values()) <= 0.002, medians=allv)
    if "P-EM2" in want:
        R["P-EM2"] = dict(passed=decs == 0, decreases=int(decs))
    R["seconds"] = time.time() - t0
    R["all_passed"] = all(R[n]["passed"] for n in NAMES if n in R)
    json.dump(R, open(out, "w", newline="\n"), indent=1, default=float)
    print(json.dumps({n: R[n]["passed"] for n in NAMES if n in R}))
    return 0 if R["all_passed"] else 3
