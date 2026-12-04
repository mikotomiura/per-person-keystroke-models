"""Mac の門（conditions D6）。偽の m0・作ったデータ・保存済みの合成の複製だけを使う（実データ・本物の m0 は読まない）。

使い方: python3 -I selftest.py <out.json> [--jobs N]            門を全部回す（変異は環境変数 GS_MUT）
        python3 -I selftest.py --mutations <out_dir> [--jobs N]  変異 n1〜n12 を別のプロセスで回し、赤の門を確かめた一覧と照らす
"""
import json
import os
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze as AZ  # noqa: E402
import base  # noqa: E402
import fcore as FC  # noqa: E402
import rd  # noqa: E402
import score as SC  # noqa: E402
from base import DR, DT, H, RS, SY, ml  # noqa: E402

MUT = set(m for m in os.environ.get("GS_MUT", "").split(",") if m)
JOBS = 4
TINY = dict(i=7, ds="coauthor", H=5, P=6, Pu=8, O=2, Ou=3, nseq=1, L=(200, 200), ks=[1, 3])
PERSIST = dict(i=8, ds="coauthor", H=5, P=100, Pu=21, O=0, Ou=0, nseq=1, L=(3, 3), ks=[1])
SY.SHAPES.setdefault("tiny", TINY)
SY.SHAPES.setdefault("persist", PERSIST)
FAKE_SEED = 7

# 変異 → 名指しの門と、ほかに赤になる門（確かめた一覧・D6 の最後の規則）
MUTS = {
    "n1": ("P-SEL", ["P-G3NULL"]),
    "n2": ("P-CLOSED", []),
    "n3": ("P-TILT", ["P-TILTRUN"]),  # 1 回で止めると「解けない」の例も解けた扱いになる
    "n4": ("P-PERSIST", []),
    "n5": ("P-STREAM", []),
    "n6": ("P-NULL", ["P-SMOKE"]),  # 通しの中でも P-NULL を照らす
    "n7": ("P-READ", []),
    "n8": ("P-G3", []),
    "n9": ("P-SAME", ["P-SMOKE"]),  # 通しが当てはめの番号を W の番号と照らす
    "n10": ("P-PERSIST", []),
    "n11": ("P-G3NULL", []),
    "n12": ("P-TILTRUN", []),
}


def fake_m0():
    return SY.make_m0(3, FAKE_SEED)


# ---------------------------------------------------------------- P-SAME
def g_same(smoke):
    names = set(SC.run_rep.__code__.co_names)
    ok = {"fit_full", "fit_excl", "writer_job", "RS"} <= names and SC.RS is RS
    ok = ok and os.path.realpath(RS.__file__) == os.path.realpath(os.path.join(base.SENS, "scripts", "run_synth.py"))
    rows = SC.plan()
    wn = SC.w_numbers()
    ok = ok and len(rows) == 40 and all(SC.fit_no(r) == wn[(r["g"], r["seed"])] != r["no"] for r in rows)
    ok = ok and sorted(r["no"] for r in rows) == list(range(400, 440))
    for R in smoke["reps"].values():
        pn = R["passed_no"]
        ok = ok and pn["fit_full"] == [R["rep"]["w_no"]] and pn["writer_job"] == [R["rep"]["w_no"]] and not pn["fit_excl_has_no"]
    return bool(ok)


# ---------------------------------------------------------------- P-NULL
def g_null():
    saved = AZ.load_saved(list(range(15)))
    chk = AZ.null_check(saved, list(range(15)))
    fin = all(np.isfinite(AZ.g3null(R, k)["g"]).all() for R in saved.values() for k in rd.KS)  # N と W の読み直しの試し（値は表示しない）
    return bool(chk["passed"] and fin and len(saved) == 35)


# ---------------------------------------------------------------- P-PERSIST
def g_persist():
    m0 = fake_m0()
    ok = True
    for rho, want in ((0.0, "diff"), (1.0, "same")):
        _, _, kept, _, srcs, _ = DR.build_drift("persist", 3, 0, 0.3, rho, m0, base.NULL_SEED)
        adj = [(a[u - 1] == a[u]) for a in srcs for u in range(1, len(a))]
        ok = ok and (not any(adj) if want == "diff" else all(adj))
    _, _, kept, _, srcs9, _ = DR.build_drift("persist", 3, 0, 0.3, 0.9, m0, base.NULL_SEED)
    kp = [x for k in kept for x in k]
    ok = ok and all((s[u - 1] == s[u]) == k[u - 1] for s, k in zip(srcs9, kept) for u in range(1, len(s)))
    ok = ok and len(kp) == 2000 and abs(np.mean(kp) - 0.9) <= 0.03
    _, models, _, _, _, _ = DR.build_drift("tiny", 3, 0, 0.0, 0.0, m0, base.NULL_SEED)
    ok = ok and all(all(np.array_equal(mu[k], m0[k]) for k in ("pi", "A", "H", "C")) for ms in models for mu in ms)
    # 引く順: ρ = 0 で書き手 0 の単位 1 の D は rng7 の添字 0、書き手 1 の単位 1 の D は添字 19（CoAuthor の形）
    _, _, _, _, srcs, Ds = DR.build_drift("coauthor", 3, 0, 0.3, 0.0, m0, base.NULL_SEED)
    sh = SY.SHAPES["coauthor"]
    rng7 = np.random.default_rng([base.NULL_SEED + 1, 3, sh["i"], 0, 7])
    ref = [SY.draw_D(m0, rng7) for _ in range(20)]
    ok = ok and np.array_equal(Ds[0][1], ref[0]) and np.array_equal(Ds[1][1], ref[19])
    return bool(ok)


# ---------------------------------------------------------------- P-STREAM
def g_stream():
    m0 = fake_m0()
    lam = 0.4
    ok = True
    for seed in (0, 3):
        W, M, _, _, _, _ = DR.build_drift("tiny", 3, seed, lam, 1.0, m0, base.NULL_SEED)
        W2, M2, _, _ = SY.build("tiny", 3, seed, SY.lam_rule("dose", lam), m0, base.NULL_SEED)
        ok = ok and len(W) == len(W2)
        for a, b, ma, mb in zip(W, W2, M, M2):
            ok = ok and len(a) == len(b)
            for ua, ub, mu in zip(a, b, ma):
                ok = ok and all(np.array_equal(x, y) for x, y in zip(ua["seqs"], ub["seqs"]))
                ok = ok and all(np.array_equal(mu[k], mb[k]) for k in ("pi", "A", "H", "C"))
    return bool(ok)


# ---------------------------------------------------------------- P-TILT・P-TILTRUN
def fake_shared(rng, zero_sym=None):
    K = 3
    B = rng.dirichlet(np.ones(H.NSYM) * 0.7, K)
    if zero_sym is not None:
        B[:, zero_sym] = 0.0
        B /= B.sum(1, keepdims=True)
    A = rng.dirichlet(np.ones(K) * 3, K) + np.eye(K) * 2
    A /= A.sum(1, keepdims=True)
    return dict(kind="hmm", pi=rng.dirichlet(np.ones(K)), A=A, B=B)


def naive_tilt(B, q, p):
    K, S = len(B), len(B[0])
    v = [1.0] * S
    for _ in range(FC.TILT_MAX):
        Bt = [[B[k][s] * v[s] / sum(B[k][j] * v[j] for j in range(S)) for s in range(S)] for k in range(K)]
        marg = [sum(q[k] * Bt[k][s] for k in range(K)) for s in range(S)]
        if max(abs(marg[s] - p[s]) for s in range(S)) < FC.TILT_TOL:
            return np.array(Bt)
        v = [v[s] * p[s] / marg[s] for s in range(S)]
    return None


def naive_ll(m, seqs):
    tot, n = 0.0, 0
    for s in seqs:
        a = [m["pi"][k] * m["B"][k][s[0]] for k in range(len(m["pi"]))]
        c = sum(a)
        tot += np.log(c)
        a = [x / c for x in a]
        for o in s[1:]:
            b = [sum(a[j] * m["A"][j][k] for j in range(len(a))) * m["B"][k][o] for k in range(len(a))]
            c = sum(b)
            tot += np.log(c)
            a = [x / c for x in b]
        n += len(s)
    return tot / n


def g_tilt():
    rng = np.random.default_rng(FAKE_SEED)
    m = fake_shared(rng)
    tr = [rng.integers(0, H.NSYM, size=L) for L in (300, 250, 280)]
    ev_seqs = [rng.integers(0, H.NSYM, size=L) for L in (120, 90)]
    q = FC.state_marginal(m["pi"], m["A"], [len(s) for s in tr])
    # q の素朴な計算
    qn = np.zeros(3)
    for s in tr:
        v = m["pi"].copy()
        for _ in range(len(s)):
            qn += v
            v = v @ m["A"]
    qn /= sum(len(s) for s in tr)
    ok = np.allclose(q, qn, atol=1e-12, rtol=0)
    mb = FC.mbar(m["B"], q)
    ok = ok and np.std(mb) > 1e-3                                   # 非一様な m̄
    n_w = FC.sym_counts(tr)
    ev = ml.Eval(ev_seqs, [np.ones(len(s), dtype=bool) for s in ev_seqs])
    for t in ml.TAUS_FIT:
        mt, solved, _ = FC.tilt_model(m, q, n_w, mb, float(t))
        p = FC.target(n_w, mb, float(t))
        ok = ok and solved and np.abs(q @ mt["B"] - p).max() < 1e-10                     # (i)
        Bn = naive_tilt(m["B"].tolist(), q.tolist(), p.tolist())
        ok = ok and Bn is not None and np.abs(Bn - mt["B"]).max() < 1e-10                # (ii) 放出
        ok = ok and abs(ev.ll(mt)[0] - naive_ll(mt, ev_seqs)) < 1e-10                     # (ii) 評価
        ok = ok and np.abs(mt["B"].sum(1) - 1).max() <= 1e-12                             # (v)
    mi, s_i, _ = FC.tilt_model(m, q, n_w, mb, float("inf"))
    ok = ok and mi is m and s_i                                                          # (iii)
    m9, s9, _ = FC.tilt_model(m, q, n_w, mb, 1e9)
    ok = ok and s9 and np.abs(m9["B"] - m["B"]).max() <= 1e-6                           # (iv)
    # p の閉じた形
    ok = ok and np.allclose(FC.target(n_w, mb, 100.0), (n_w + 0.5 + 100 * mb) / (n_w.sum() + 13 + 100), atol=1e-15, rtol=0)
    return bool(ok)


def fake_writer_units(rng, n_u=20, L=150, avoid=None):
    out = []
    for _ in range(n_u):
        s = rng.integers(0, H.NSYM, size=L)
        if avoid is not None:
            s[s == avoid] = (avoid + 1) % H.NSYM
        out.append(dict(seqs=[s], pflag=[np.ones(L, dtype=bool)]))
    return out


def g_tiltrun():
    rng = np.random.default_rng(FAKE_SEED + 1)
    ok = True
    # 有限でない値が出る例: 共有の放出がどの状態でも 0 の記号を、本人の訓練が使う
    m = fake_shared(rng, zero_sym=4)
    units = fake_writer_units(rng)
    for u in units[-5:]:
        u["seqs"][0][u["seqs"][0] == 4] = 5
    u0 = np.full((1, H.NSYM), 1 / H.NSYM)
    p0 = (dict(kind="hmm", pi=np.ones(1), A=np.ones((1, 1)), B=u0), dict(pi=np.ones(1), A=np.ones((1, 1)), B=u0), 1)
    with np.errstate(all="ignore"):
        res = {0: FC.f_writer(units, m, p0)}
    ok = ok and len(FC.unsolved_list(res, [0])) > 0 and not FC.tiltrun_gate(res, [0])["passed"]
    # 反復の上限に届く例: 上限を 2 回にする
    keep = FC.TILT_MAX
    try:
        FC.TILT_MAX = 2
        m2 = fake_shared(rng)
        res2 = {0: FC.f_writer(fake_writer_units(rng), m2, p0)}
        ok = ok and len(FC.unsolved_list(res2, [0])) > 0
    finally:
        FC.TILT_MAX = keep
    m3 = fake_shared(rng)
    res3 = {0: FC.f_writer(fake_writer_units(rng), m3, p0)}
    ok = ok and len(FC.unsolved_list(res3, [0])) == 0 and FC.tiltrun_gate(res3, [0])["passed"]
    return bool(ok)


# ---------------------------------------------------------------- P-G3NULL
def fake_replicate(rng, n=7):
    W = []
    for _ in range(n):
        w = dict(pool={s: float(rng.normal(-2.5, 0.1)) for s in ("hmm3", "ar1", "ar2", "ar3")}, k={}, g=0.0)
        for k in rd.KS:
            w["k"][k] = dict(r1=-2.6, n_train=3000, self={s: {t: w["pool"][s] + float(rng.normal(0.0 if s == "ar3" else 0.1, 0.05))
                                                             for t in ml.TAU_KEYS} for s in w["pool"]})
            for s in w["pool"]:
                w["k"][k]["self"][s][ml.INF] = w["pool"][s]
        W.append(w)
    return dict(writers=W, planted=[False] * n, rep=dict(g=0.0))


def g_g3null():
    rng = np.random.default_rng(FAKE_SEED + 2)
    ok = True
    for _ in range(3):
        R = fake_replicate(rng)
        for k in rd.KS:
            got = AZ.g3null(R, k)["g"]
            W = R["writers"]
            want = []
            for w in range(len(W)):
                best, bv = None, None
                for t in FC.TAUS_DESC:
                    xs = sorted(W[v]["k"][k]["self"]["hmm3"][t] - W[v]["pool"]["hmm3"] for v in range(len(W)) if v != w)
                    mm = (xs[len(xs) // 2] + xs[(len(xs) - 1) // 2]) / 2
                    if bv is None or mm > bv:
                        best, bv = t, mm
                want.append(W[w]["k"][k]["self"]["hmm3"][best] - W[w]["pool"]["hmm3"])
            ok = ok and np.allclose(got, want, atol=1e-15, rtol=0)
    return bool(ok)


# ---------------------------------------------------------------- P-CLOSED
def closed(seqs, extra=None):
    c = np.full(H.NSYM, 0.5)
    for s in seqs:
        np.add.at(c, np.asarray(s), 1)
    if extra is not None:
        c = c + extra
    return c / c.sum()


def g_closed():
    rng = np.random.default_rng(FAKE_SEED + 3)
    Wr = [fake_writer_units(rng, n_u=n, L=120) for n in (20, 22, 8, 3)]
    ok = True
    for w in (0, 1):
        pm, sb, nobs = FC.fit_pool0(Wr, w)
        pool_seqs = [s for j, u in enumerate(Wr) if j != w for x in ml.non_eval(u, FC.H_CO) for s in x["seqs"]]
        ok = ok and nobs == sum(len(s) for s in pool_seqs)
        ref = closed(pool_seqs)
        ok = ok and np.abs(pm["B"][0] - ref).max() < 1e-10
        ok = ok and np.abs(sb["B"][0] - FC.sym_counts(pool_seqs) / nobs).max() < 1e-10
        for k in ("5", "15"):
            train, _ = DT.split(len(Wr[w]), int(k), FC.H_CO)
            tr = [s for i in train for s in Wr[w][i]["seqs"]]
            fits = FC.fit_self0(tr, sb)
            for t in ("0", "1000", "1000000"):
                ok = ok and np.abs(fits[t]["B"][0] - closed(tr, float(t) * sb["B"][0])).max() < 1e-10
    return bool(ok)


# ---------------------------------------------------------------- P-SEL
def g_sel():
    T = FC.TAUS_DESC
    ok = True
    # w を除くと "1000000"（他人の中央値 1.0 > 0.75）、w を入れると "0"（中央値 1.5 > 1.0）になる例
    vals = {0: {t: (10.0 if t == "0" else 0.0) for t in T},
            1: {t: (1.0 if t == "1000000" else 0.0) for t in T},
            2: {t: (1.5 if t == "0" else (1.0 if t == "1000000" else 0.0)) for t in T}}
    ok = ok and FC.select_tau(vals, 0) == "1000000"
    vals2 = {v: {t: 0.0 for t in T} for v in range(3)}
    ok = ok and FC.select_tau(vals2, 0) == ml.INF
    vals3 = {0: {t: (5.0 if t == "100" else -1.0) for t in T}, 1: {t: (2.0 if t in ("inf", "100") else 0.0) for t in T},
             2: {t: (2.0 if t in ("inf", "100") else 0.0) for t in T}}
    ok = ok and FC.select_tau(vals3, 0) == ml.INF
    return bool(ok)


# ---------------------------------------------------------------- P-G3
def g_g3():
    g = FC.read_g3_summary()
    return bool(round(g["5"]["median"], 4) == 0.1881 and round(g["15"]["median"], 4) == 0.1649
                and g["5"]["n"] == 17 and g["15"]["n"] == 17)


# ---------------------------------------------------------------- P-READ
def g_read():
    W, F = rd.S_WORDS, rd.F_WORDS
    ok = rd.s_band(3.0) == 0 and rd.s_band(2.999) == 1 and rd.s_band(1.0) == 1 and rd.s_band(0.999) == 2
    ok = ok and rd.s_band(1e-9) == 2 and rd.s_band(0.0) == 3 and rd.s_band(-0.5) == 3
    ok = ok and rd.f_band(1.0, 0.2) == 1 and rd.f_band(0.5, 0.2) == 2 and rd.f_band(0.1, 0.2) == 3 and rd.f_band(0.0999, 0.2) == 4
    ok = ok and rd.f_band(0.0, 0.2) == 5 and rd.f_band(-0.01, 0.2) == 6 and rd.f_band(0.7, 0.0) == 0 and rd.f_band(0.7, -0.1) == 0
    ok = ok and rd.combine(W[0], W[0]) == W[0]
    c = rd.combine(W[1], W[2])
    ok = ok and W[1] in c and W[2] in c and "$k=5$" in c and "$k=15$" in c and c.index(W[1]) < c.index(W[2])
    ok = ok and rd.combine(F[2], F[3]).startswith(F[2] + " at $k=5$")
    ok = ok and rd.seed_stable([2.0] * 8 + [5.0] * 2, 2.0)[0] and not rd.seed_stable([2.0] * 7 + [5.0] * 3, 2.0)[0]
    ok = ok and rd.seed_stable([2.0] * 4 + [5.0], 2.0)[0] and not rd.seed_stable([2.0] * 3 + [5.0] * 2, 2.0)[0]
    ok = ok and rd.median_ic([1, 2, 3, 4]) == 2.0 and rd.median_ic([4, 1, 3]) == 3.0
    ok = ok and rd.top_end_mark(["inf"] * 5 + ["0"] * 5) and not rd.top_end_mark(["inf"] * 4 + ["0"] * 6)
    return bool(ok)


# ---------------------------------------------------------------- P-TEXT
def fakeF(sign=1.0, g3=(0.188, 0.165), phi=(0.3, 0.7)):
    return {"5": dict(GF=sign * 0.0123, phi=phi[0], D=sign * 0.0004, n_pos=12, g3=g3[0]),
            "15": dict(GF=sign * 0.0456, phi=phi[1], D=sign * 0.0111, n_pos=13, g3=g3[1])}


def fakeS(u=((1.5, 2.5), (0.4, 0.6))):
    return {"W": {"5": u[0][0], "15": u[0][1]}, "P": {"5": u[1][0], "15": u[1][1]}}


def g_text():
    ok = True
    T = rd.compose(fakeF(), fakeS(), 10, False)
    txt = T["p2"] + " " + T["p3"]
    ok = ok and "<" not in txt and ">" not in txt and "0.188 / 0.165" in txt and "ten seeds" in txt
    ok = ok and "0.012 / 0.046 nats" in T["p3"] and "$4.0\\times10^{-4}$ / 0.011" in T["p3"] and "12 and 13 of 17 writers" in T["p3"]
    ok = ok and rd.MARK_SENT not in T["p3"] and T["words"]["p2"] == 219 and T["words"]["other_total"] == 62
    ok = ok and T["words"]["other"]["contribution (1)"] == 24 and T["words"]["other"]["list of supplement sections (main.tex)"] == 11
    T5 = rd.compose(fakeF(-1.0, phi=(-0.2, -0.3)), fakeS(((-1.2, -0.5), (-0.1, 0.2))), 5, True)
    ok = ok and "five seeds" in T5["p3"] and "$-$0.012 / $-$0.046" in T5["p3"] and "$-$1.20 / $-$0.50" in T5["p3"]
    ok = ok and "$-4.0\\times10^{-4}$" in T5["p3"] and T5["p3"].endswith(rd.MARK_SENT)
    ok = ok and rd.fgain(5.53e-4) == "$5.5\\times10^{-4}$" and rd.fgain(9.996e-4) == "$1.0\\times10^{-3}$" and rd.fgain(0.0) == "0.000"
    ok = ok and rd.fgain(0.188) == "0.188" and rd.fratio(-0.05) == "$-$0.05" and rd.fratio(2.0) == "2.00"
    Tnc = rd.compose(fakeF(g3=(0.1, -0.01)), fakeS(), 10, False)
    ok = ok and "the ratio is not reported because the per-person gain was not positive" in Tnc["p3"]
    # 門で止まった 3 つの場合
    Tf = rd.compose(None, fakeS(), 10, False, f_ok=False)
    ok = ok and Tf["p3"].startswith(rd.F_STOPPED) and "First," not in Tf["p2"] and "one of which stopped at its gate" in Tf["p2"]
    ok = ok and "in synthetic writers (a frequency check stopped at its gate)" in Tf["other_edits"][0]["new"]
    ok = ok and Tf["other_edits"][-1]["new"] == rd.ABSTRACT_ONE and any(e["where"] == "limitations, synthetic item" for e in Tf["other_edits"])
    Ts = rd.compose(fakeF(), None, 10, True, s_ok=False)
    ok = ok and Ts["p3"].startswith(rd.S_STOPPED) and "Second," not in Ts["p2"] and rd.MARK_SENT not in Ts["p3"]
    ok = ok and "against a frequency tilt (a synthetic check stopped at its gate)" in Ts["other_edits"][0]["new"]
    ok = ok and Ts["other_edits"][-1]["new"] == rd.ABSTRACT_ONE and not any(e["where"] == "limitations, synthetic item" for e in Ts["other_edits"])
    Tb = rd.compose(None, None, 10, False, f_ok=False, s_ok=False)
    ok = ok and Tb["p2"] == rd.BOTH_STOPPED and Tb["p3"] == "" and len(Tb["other_edits"]) == 2
    ok = ok and Tb["other_edits"][0]["new"] == rd.CONTRIB_BASE
    # 最も長くなる場合（語がすべて割れる・数がすべて負・印の文）と 400・70 の規則
    longF = {"5": dict(GF=-0.0123, phi=0.3, D=-0.0234, n_pos=12, g3=0.188), "15": dict(GF=-0.0456, phi=0.05, D=-0.0111, n_pos=13, g3=0.165)}
    Tl = rd.compose(longF, fakeS(((-0.2, 3.5), (-0.3, 1.5))), 10, True)
    ok = ok and Tl["words"]["p23"] <= rd.WORD_MAX_P23 and Tl["within"]["other"] and Tl["moved_to_s16"] == []
    long_n = Tl["words"]["p23"]
    bump = lambda extra: (lambda t: rd.texcount(t) + (extra if "post hoc" in t else 0))  # noqa: E731
    Tm1 = rd.compose(longF, fakeS(), 10, True, count=bump(rd.WORD_MAX_P23 - 219 - Tl["words"]["p3"] + 25))
    ok = ok and Tm1["moved_to_s16"] == ["F"] and "ratio of medians over" not in Tm1["p3"] and "paired by generator" in Tm1["p3"]
    Tm2 = rd.compose(longF, fakeS(), 10, True, count=bump(400))
    ok = ok and Tm2["moved_to_s16"] == ["F", "S"] and "paired by generator" not in Tm2["p3"] and "(not above" not in Tm2["p3"]
    ok = ok and "(one to three times the planted size)" in Tm2["p3"]
    g_text.longest = long_n
    C = open(os.path.join(base.EXP, "conditions.md"), encoding="utf-8").read()
    fixed = [rd.P2_HEAD + " " + rd.P2_FIRST + " " + rd.P2_SECOND, rd.MARK_SENT, rd.BOTH_STOPPED, rd.F_STOPPED, rd.S_STOPPED,
             rd.CONTRIB_OLD, rd.CONTRIB_BASE, rd.CONTRIB_TAIL.split("%s")[0], rd.CONTRIB_TAIL.split("%s")[1], rd.CONTRIB_BOTH,
             rd.CONTRIB_F_STOPPED, rd.CONTRIB_S_STOPPED, rd.DISC[0], rd.DISC[1], rd.LIMIT_LIST[0],
             rd.LIMIT_SYNTH[0], rd.LIMIT_SYNTH[1], rd.ABSTRACT_TWO, rd.ABSTRACT_ONE, rd.HEADING, rd.S16_TITLE,
             rd.P2_HEAD_ONE_STOPPED[1].split(", after")[0].replace("We added ", ""), rd.F_PAREN.split("%s")[0],
             rd.S_PAREN.split("%s")[0], rd.P1_MOVE["first_sentence_new"], rd.P1_MOVE["first_sentence_old"]]
    fixed += rd.S_WORDS + rd.F_WORDS + [n for _, n in rd.CODE_AV] + [n for o, n in rd.SEC35[:4]]
    lim_new = ", the ratios to the smoothing effect and the checks of Section~\\ref{sec:res-source}"
    missing = [t for t in fixed if t not in C]
    if lim_new not in C or rd.LIMIT_LIST[1] != rd.LIMIT_LIST[0].replace(" and the ratios to the smoothing effect", lim_new):
        missing.append("limitations, post hoc list")
    g_text.missing = missing
    ok = ok and not missing
    return bool(ok)


# ---------------------------------------------------------------- P-SMOKE
def smoke(jobs):
    """偽の m0・小さな形（パネル 6 人 × 8 単位 × 200 記号）で、P と I の複製 1 本ずつと F の偽の実データの流れ。"""
    m0 = fake_m0()
    reps = {}
    for c, rho in (("P", 0.9), ("I", 0.0)):
        row = dict(c=c, rho=rho, g=1e-2, seed=0, no=SC.SAVE0[(c, 1e-2)], w_no=SC.w_numbers()[(1e-2, 0)], shape="tiny", K=3)
        reps[c] = SC.run_rep(row, 0.4, m0, jobs, shape="tiny")
    # F の偽の実データ: 共有 hmm3 を作った書き手で当て、w を除く共有から傾ける
    rng = np.random.default_rng(FAKE_SEED + 4)
    Wr = [fake_writer_units(rng, n_u=n, L=150) for n in (20, 20, 20, 21, 20, 20, 9, 4)]
    ml._W["coauthor"] = Wr
    full = ml.fit_pool_full(dict(ds="coauthor", si=0, seed=base.SEED, writers=Wr))[0]
    ws = FC.panel_of([len(u) for u in Wr])
    F = {}
    for w in ws:
        pm = ml.fit_pool_excl(dict(ds="coauthor", w=w, start=full, writers=Wr))[0]
        F[w] = FC.f_writer(Wr[w], pm, FC.fit_pool0(Wr, w))
    return dict(reps=reps, F=F, ws=ws)


def e2e_analyze():
    """集計から英文までの通し: 作った P・I の複製 40 本（17 人）と作った F の書き手ごとの値で analyze の summary と read を回す。
    保存済みの N・W は読むが値は表示しない。返り値: 鍵がそろったか。"""
    import shutil
    import tempfile
    rng = np.random.default_rng(FAKE_SEED + 5)
    d = tempfile.mkdtemp(prefix="gs-e2e-")
    try:
        ch = base.code_hash()
        rows = SC.plan()
        os.makedirs(os.path.join(d, "replicates"))
        for r in rows:
            R = fake_replicate(rng, n=17)
            for w in R["writers"]:
                w["g_first_eval_unit"] = w.pop("g")
                w["realized"] = 0.01
                w["shared_fraction"] = {k: 0.5 for k in rd.KS}
            R.update(rep=r, planted=[True] * 17, code_hash=ch, m0_sha256="fake")
            base.write_json(R, os.path.join(d, "replicates", "%d.json" % r["no"]))
        base.write_json(dict(rows=rows, kept=[r["no"] for r in rows], seeds=SC.SEEDS, code_hash=ch, m0_sha256="fake", done=True),
                        os.path.join(d, "plan.json"))
        base.write_json(dict(passed=True, code_hash=ch), os.path.join(d, "repro_w.json"))
        ws = list(range(17))
        raw = dict(panel=ws, writers={})
        for w in ws:
            Fk = {}
            for k in rd.KS:
                Fk[k] = dict(GF={t: float(rng.normal(0.05, 0.02)) for t in ml.TAU_KEYS}, solved={t: True for t in ml.TAU_KEYS},
                             zero={t: float(rng.normal(0.01, 0.01)) for t in ml.TAU_KEYS},
                             eval_marginal_diff={t: 0.001 for t in ml.TAU_KEYS})
                Fk[k]["GF"][ml.INF] = 0.0
            g3s = FC.read_g3_summary()
            raw["writers"][str(w)] = dict(F=dict(k=Fk), G3={k: {t: g3s[k]["median"] for t in ml.TAU_KEYS} for k in rd.KS})
        rp = os.path.join(d, "raw.json")
        base.write_json(raw, rp)
        base.write_json(dict(stopped=None, code_hash=ch, raw_sha256=base.sha(rp)), os.path.join(d, "f_status.json"))
        AZ.run(d, rp, "e2e")
        AZ.read(d, "e2e")
        S = json.load(open(os.path.join(d, "summary.json"), encoding="utf-8"))
        Rd = json.load(open(os.path.join(d, "readings.json"), encoding="utf-8"))
        ok = S["s_ok"] and S["f_ok"] and S["gates"]["P-NULL"]["passed"]
        ok = ok and all({"W_0.03", "P_0.03", "W_0.01", "P_0.01", "control_loss_0.03"} <= set(S["S"][k]["U"]) for k in rd.KS)
        ok = ok and all({"N_0", "W_0.03", "P_0.03", "I_0.03"} <= set(S["S"][k]["cells"]) for k in rd.KS)
        ok = ok and all({"GF", "phi", "D", "n_pos", "order_axis", "ci_phi"} <= set(S["F"][k]) for k in rd.KS)
        ok = ok and {"F", "S_W", "S_P", "s16_marks"} <= set(Rd["words"]) and Rd["text"]["p2"] and Rd["text"]["p3"]
        ok = ok and "<" not in Rd["text"]["p3"] and os.path.exists(os.path.join(d, "tables.md"))
        return bool(ok)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def nan_gates():
    """比べの NaN・Inf が門（P-REPRO-W・P-REPRO・P-G3）を素通りしないこと。"""
    nan = float("nan")
    w = dict(pool={"hmm3": -2.0}, k={"5": dict(r1=-2.1, n_train=1, self={"hmm3": {"0": -2.0}})})
    bad = dict(writers=[dict(w, pool={"hmm3": nan})])
    ok = SC.compare_w(dict(writers=[w]), dict(writers=[w]))[0]
    ok = ok and not SC.compare_w(bad, dict(writers=[w]))[0] and not SC.compare_w(dict(writers=[w]), bad)[0]
    ok = ok and FC.all_within([0.0, 1e-13], 1e-12) and not FC.all_within([1e-13, nan], 1e-12) and not FC.all_within([], 1e-12)
    ok = ok and not FC.all_within([float("inf")], 1e-12)
    return ok


def g_smoke(sm):
    ok = e2e_analyze() and nan_gates()
    for c, R in sm["reps"].items():
        ok = ok and len(R["writers"]) == 6 and R["fit_no"] == R["rep"]["w_no"]
        for w in R["writers"]:
            ok = ok and {"pool", "k", "realized", "shared_fraction", "g_first_eval_unit", "n_eval"} <= set(w)
            ok = ok and set(w["k"]) == {"1", "3"} and all(set(w["k"][k]["self"]["hmm3"]) == set(ml.TAU_KEYS) for k in w["k"])
            ok = ok and set(w["pool"]) == {"hmm3", "ar1", "ar2", "ar3"} and np.isfinite(w["realized"])
        ok = ok and np.isfinite(AZ.g3null(R, "3")["g"]).all() and np.isfinite(AZ.main_quantity(R, "3"))
    sf = [w["shared_fraction"]["3"] for w in sm["reps"]["I"]["writers"]]
    ok = ok and max(sf) == 0.0
    ok = ok and len(sm["ws"]) == 6 and len(FC.unsolved_list(sm["F"], sm["ws"])) == 0
    for w in sm["ws"]:
        f = sm["F"][w]
        ok = ok and set(f["k"]) == set(rd.KS) and all(set(f["k"][k]["GF"]) == set(ml.TAU_KEYS) for k in rd.KS)
        ok = ok and all(f["k"][k]["GF"][ml.INF] == 0.0 and f["k"][k]["zero"][ml.INF] == 0.0 for k in rd.KS)
    return bool(ok)


# ---------------------------------------------------------------- 実行
def run_gates(jobs):
    res, sec = {}, {}

    def one(name, f):
        t0 = time.time()
        try:
            res[name] = bool(f())
        except Exception as e:  # 門の中の例外は赤として数える（変異で起きる）
            res[name] = False
            res[name + "_error"] = "%s: %s" % (type(e).__name__, e)
        sec[name] = round(time.time() - t0, 2)

    one("P-PIN", lambda: base.check(False)["pin_ok"])
    sm = {}

    def do_smoke():
        sm.update(smoke(jobs))
        return g_smoke(sm)
    one("P-SMOKE", do_smoke)
    one("P-SAME", lambda: g_same(sm) if sm else False)
    for name, f in (("P-NULL", g_null), ("P-PERSIST", g_persist), ("P-STREAM", g_stream), ("P-TILT", g_tilt),
                    ("P-TILTRUN", g_tiltrun), ("P-G3NULL", g_g3null), ("P-CLOSED", g_closed), ("P-SEL", g_sel),
                    ("P-G3", g_g3), ("P-READ", g_read), ("P-TEXT", g_text)):
        one(name, f)
    return res, sec


def main():
    argv = sys.argv[1:]
    jobs = JOBS
    if "--jobs" in argv:
        i = argv.index("--jobs"); jobs = int(argv[i + 1]); argv = argv[:i] + argv[i + 2:]
    if argv[0] == "--mutations":
        out = argv[1]
        os.makedirs(out, exist_ok=True)
        R = {}
        for m, (gate, also) in MUTS.items():
            env = dict(os.environ, GS_MUT=m)
            p = os.path.join(out, m + ".json")
            t0 = time.time()
            if os.path.exists(p):
                os.remove(p)                          # 前回の結果を読まない
            with open(os.path.join(out, m + ".log"), "w") as lg:
                subprocess.run([sys.executable, "-I", "-X", "utf8", os.path.abspath(__file__), p, "--jobs", str(jobs)],
                               env=env, check=False, stdout=lg, stderr=subprocess.STDOUT)
            if not os.path.exists(p):
                R[m] = dict(named=gate, named_red=False, red=None, expected_red=sorted([gate] + also), hit=False,
                            error="selftest が結果を書かずに落ちた")
                continue
            g = json.load(open(p, encoding="utf-8"))["gates"]
            red = sorted(k for k, v in g.items() if v is False)
            want = sorted([gate] + also)
            R[m] = dict(named=gate, named_red=not g[gate], red=red, expected_red=want, hit=(not g[gate]) and red == want,
                        seconds=round(time.time() - t0, 1))
            print("%s: 名指し %s %s・赤 %s" % (m, gate, "赤" if not g[gate] else "緑のまま", ",".join(red)), flush=True)
        ok = all(r["hit"] for r in R.values()) and len(R) == 12
        base.write_json(dict(all_hit=ok, code_hash=base.code_hash(), mutations=R), os.path.join(out, "summary.json"))
        sys.exit(0 if ok else 1)
    t0 = time.time()
    res, sec = run_gates(jobs)
    ok = all(v for k, v in res.items() if not k.endswith("_error"))
    base.write_json(dict(mut=sorted(MUT), code_hash=base.code_hash(), gates=res, all_passed=ok, seconds=sec, seconds_total=round(time.time() - t0, 1),
                         longest_p23_words=getattr(g_text, "longest", None)), argv[0])
    print("門: %s（%.0f 秒）" % ("全部通った" if ok else "赤: " + ",".join(k for k, v in res.items() if v is False), time.time() - t0),
          flush=True)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
