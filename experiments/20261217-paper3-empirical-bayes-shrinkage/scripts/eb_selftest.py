"""合成だけの門 V1〜V5（conditions.md D6）。実データを読まない。"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vb as V  # noqa: E402
import eb  # noqa: E402
import hmm2 as H  # noqa: E402

SEED = int(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "SEED")).read())
DECS = []


def _fit(kind, D, a, starts):
    F, u, d = V.vb_fit(kind, D, a, starts)
    DECS.append(d["decreases"])
    return F, u, d


def sbar_from(m, seqs):
    D = H.Batched(seqs, chunk=H.CHUNK)
    S, _ = H.counts(m, D)
    return H.sbar_of(S, D.nobs)


def sticky_ar1(rng):
    C = np.empty((1, H.NSYM, H.NSYM))
    for j in range(H.NSYM):
        e = np.zeros(H.NSYM)
        e[j] = 1.0
        C[0, j] = 0.8 * e + 0.2 * rng.dirichlet(np.ones(H.NSYM))
    return dict(kind="ar", pi=np.ones(1), A=np.ones((1, 1)), H=rng.dirichlet(np.ones(H.NSYM))[None, :], C=C)


def hmm3_common(rng):
    A = np.full((3, 3), 0.025)
    np.fill_diagonal(A, 0.95)
    return dict(kind="hmm", pi=np.full(3, 1 / 3), A=A, B=rng.dirichlet(np.full(H.NSYM, 0.3), size=3))


def draw_writer(kind, a, rng):
    m = dict(kind=kind)
    for k, x in a.items():
        if k == "pi":
            m[k] = rng.dirichlet(x) if len(x) > 1 else np.ones(1)
        else:
            flat = x.reshape(-1, x.shape[-1])
            m[k] = np.array([rng.dirichlet(r) if len(r) > 1 else np.ones(1) for r in flat]).reshape(x.shape)
    return m


def v1(rng):
    m = sticky_ar1(rng)
    seqs = H.sample(m, [600] * 5, rng)
    D = H.Data(seqs, chunk=H.CHUNK)
    sb = sbar_from(m, H.sample(m, [600] * 20, rng))
    diffs = []
    for tau in (0.0, 100.0, 1e4):
        a = V.prior_a("ar", 1, tau, sb)
        F, _, _ = _fit("ar", D, a, [("m", m)])
        diffs.append(abs(F - V.exact_ar1(D, a)))
    return dict(passed=bool(max(diffs) <= 1e-6), max_abs_diff=float(max(diffs)))


def v2(rng):
    m = dict(kind="hmm", pi=np.array([0.6, 0.4]), A=np.array([[0.8, 0.2], [0.3, 0.7]]),
             B=rng.dirichlet(np.ones(H.NSYM), size=2))
    seqs = [np.array(s) for s in H.sample(m, [6, 6], rng)]
    D = H.Data(seqs)
    sb = sbar_from(m, H.sample(m, [200] * 5, rng))
    out = []
    for tau in (0.0, 50.0):
        a = V.prior_a("hmm", 2, tau, sb)
        F, _, _ = _fit("hmm", D, a, [("m", m), ("u", dict(kind="hmm", pi=np.full(2, .5), A=np.full((2, 2), .5),
                                                         B=rng.dirichlet(np.ones(H.NSYM), size=2)))])
        ex = V.exact_hmm_brute(seqs, 2, a)
        out.append((F, ex))
    gaps = [ex - F for F, ex in out]
    return dict(passed=bool(all(F <= ex + 1e-9 for F, ex in out)), gap=[float(g) for g in gaps])


def v4(rng):
    res = {}
    ok = True
    # ar1
    m = sticky_ar1(rng)
    sb = sbar_from(m, H.sample(m, [600] * 200, rng))
    for ts in (300.0, 1e4):
        a = V.prior_a("ar", 1, ts, sb)
        Ds = [H.Data(H.sample(draw_writer("ar", a, rng), [600] * 5, rng), chunk=H.CHUNK) for _ in range(17)]
        tot = np.zeros(len(V.GRID))
        for D in Ds:
            tot += [_fit("ar", D, V.prior_a("ar", 1, t, sb), [("m", m)])[0] for t in V.GRID]
        th = eb.tau_hat(tot)
        r = th / ts if th > 0 else 0.0
        good = 1 / 3.2 <= r <= 3.2
        ok &= good
        res["ar1_%g" % ts] = dict(tau_hat=th, ratio=r, passed=bool(good))
    # hmm3（粗い門）
    m = hmm3_common(rng)
    sb = sbar_from(m, H.sample(m, [600] * 100, rng))
    ts = 3000.0
    a = V.prior_a("hmm", 3, ts, sb)
    tot = np.zeros(len(V.GRID))
    for _ in range(17):
        D = H.Data(H.sample(draw_writer("hmm", a, rng), [600] * 5, rng), chunk=H.CHUNK)
        m0, _ = H.fit([("m", m)], D, H.base_prior("hmm", 3))
        tot += [_fit("hmm", D, V.prior_a("hmm", 3, t, sb), [("m", m), ("self0", m0)])[0] for t in V.GRID]
    th = eb.tau_hat(tot)
    r = th / ts if th > 0 else 0.0
    good = 1 / 10 <= r <= 10
    ok &= good
    res["hmm3_3000"] = dict(tau_hat=th, ratio=r, passed=bool(good))
    res["passed"] = bool(ok)
    return res


def v5():
    bad = 0
    for n in range(20, 40):
        for k in (1, 5, 15):
            tr, te = eb.train_test(n, k)
            bad += int(not eb.check_disjoint(tr, te, n))
    return dict(passed=bad == 0, bad=bad)


def main(out, mut, run_id):
    eb.set_mut(mut)  # __main__ として走る eb とは別の module なので、ここで変異を入れる
    rng = np.random.default_rng([SEED, 1])
    R = dict(run_id=run_id, mutate=mut, V1=v1(rng), V2=v2(rng), V4=v4(rng), V5=v5())
    R["V3"] = dict(passed=sum(DECS) == 0, decreases=int(sum(DECS)), fits=len(DECS))
    R["passed"] = all(R[k]["passed"] for k in ("V1", "V2", "V3", "V4", "V5"))
    json.dump(R, open(out, "w"), indent=1)
    print(json.dumps({k: R[k]["passed"] for k in ("V1", "V2", "V3", "V4", "V5")}))
    return 0 if R["passed"] else 3
