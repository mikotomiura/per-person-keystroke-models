"""平滑をそろえた比べを合成の書き手で確かめる（conditions.md）。合成の値だけを出す。

  python -I matched.py selftest [--mutate NAME]
  python -I matched.py run <m0.npz> <m0_fit.json> <out_dir> <jobs>
  python -I matched.py report <out_dir>
"""
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.realpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(EXP, "20261113-null-from-shared", "scripts"))
from pinned6 import DT, H, SY, ml  # noqa: E402

SEED = 2026111001
AR3 = ("ar", 3)
SI = ml.STRUCTS.index(AR3)
ALPHAS = ["0.03", "0.1", "0.3", "1", "3"]
KS = [5, 15]
TAUS = [str(t) for t in ml.TAUS_FIT] + [ml.INF]
REAL = {"5": (3.38e-3, 16 / 17), "15": (5.17e-3, 15 / 17)}
CAL = {"G1": os.path.join(EXP, "20261110-per-person-sensitivity", "results", "calibration.json"),
       "G2": os.path.join(EXP, "20261113-null-from-shared", "results", "calibration.json")}
SH = SY.SHAPES["coauthor"]
HO = SH["H"]
P = SH["P"]
MUT = set()  # prior: 基に倍率を掛けない・self: 本人に倍率を渡さない・selw: 選びに w を入れる・sign: 主の量の符号を逆にする
_C = {}


def rows():
    out, no = [], 0
    for g, seeds in ((0.0, 15), (3e-2, 10), (1e-2, 10)):
        for gen in ("G1", "G2"):
            for s in range(seeds):
                out.append(dict(no=no, gen=gen, g=g, seed=s))
                no += 1
    return out


# ---------------------------------------------------------------- 当てはめ
def prior(alpha, tau=0, sb=None):
    pr = H.base_prior(*AR3)
    a = 1.0 if "prior" in MUT else float(alpha)
    pr = {k: v * a for k, v in pr.items()}
    if tau > 0:
        pr = {k: v + tau * sb[k] for k, v in pr.items()}
    return pr


def fit_self(D, pool_m, sb, rng, h, T, alpha):
    """ml.fit_self_all と同じ開始点で、事前分布だけを「倍率 α の基 + τ S̄」にする。"""
    a = "1" if "self" in MUT else alpha
    out = {}
    out[0], _ = H.fit([("pool", pool_m), ("rand", H.random_model(*AR3, rng, r1=T, r0=h))], D, prior(a))
    for tau in ml.TAUS_FIT[1:]:
        out[tau], _ = H.fit([("pool", pool_m), ("self0", out[0])], D, prior(a, tau, sb))
    return out


def _init(writers, no, mut):
    MUT.clear()
    MUT.update(mut)
    _C.update(w=writers, no=no, full=None)


def _full_data():
    if _C["full"] is None:
        seqs = ml.seqs_of(ml.pool_units(_C["w"], HO))
        _C["full"] = (seqs, H.Batched(seqs, chunk=H.CHUNK))
    return _C["full"]


def job_start(job):
    """全員の共通の 1 つの開始点。開始点は H.fit にまとめて渡すときと同じ乱数で作る。"""
    alpha, i = job
    seqs, D = _full_data()
    st = ml.pool_starts(*AR3, np.random.default_rng([SEED + 11, _C["no"], SI]), seqs)
    r = H.em_from(st[i][1], D, prior(alpha))
    return r[0], r[1]


def best_of(parts):
    """H.fit と同じ採り方（argsort の逆順の先頭）。"""
    return parts[np.argsort([o for _, o in parts])[::-1][0]][0]


def ev_of(units):
    te = [units[i] for i in DT.split(len(units), 1, HO)[1]]
    return ml.Eval(ml.seqs_of(te), ml.pflags_of(te))


def job_excl(job):
    alpha, w, start = job
    D = H.Batched(ml.seqs_of(ml.pool_units(_C["w"], HO, exclude=w)), chunk=H.CHUNK)
    m, _ = H.fit([("full_pool", start)], D, prior(alpha))
    S, _ = H.counts(m, D)
    return m, H.sbar_of(S, D.nobs), ev_of(_C["w"][w]).ll(m)[0]


def job_self(job):
    w, k, alpha, m, sb = job
    units = _C["w"][w]
    tr = ml.seqs_of([units[i] for i in DT.split(len(units), k, HO)[0]])
    _, h, T = H.r0_r1(tr)
    rng = np.random.default_rng([SEED + 10, _C["no"], w, k])
    ev = ev_of(units)
    fits = fit_self(H.Data(tr, chunk=H.CHUNK), m, sb, rng, h, T, alpha)
    out = {str(t): ev.ll(f)[0] for t, f in fits.items()}
    out[ml.INF] = ev.ll(m)[0]
    return out, ev.ll_r1(h, T)[0]


# ---------------------------------------------------------------- 選びと規則
def pick(vals, w, cands):
    """vals {v: {候補: 値}}。w を除く v の中央値が最大の候補。同点は cands の先。"""
    vs = [v for v in vals if v != w or "selw" in MUT]
    med = [float(np.median([vals[v][c] for v in vs])) for c in cands]
    return cands[int(np.argmax(med))]


ALPHA_ORDER = ["1", "3", "0.3", "0.1", "0.03"]
TAU_ORDER = TAUS[::-1]


def pick_alpha(pool):
    vals = {v: {a: pool[v][a] - pool[v]["1"] for a in ALPHAS} for v in pool}
    return {w: pick(vals, w, ALPHA_ORDER) for w in pool}


def remainder(selfs, r1, pool, astar):
    """selfs {(v, α): {τ: 値}}。返り値: 書き手ごとの主の量と選ばれた τ。"""
    d, tau = [], []
    for w in sorted(pool):
        a = astar[w]
        t = pick({v: {t: selfs[(v, a)][t] - r1[v] for t in TAUS} for v in pool}, w, TAU_ORDER)
        x = selfs[(w, a)][t] - pool[w][a]
        d.append(-x if "sign" in MUT else x)
        tau.append(t)
    return d, tau


def detected(med, share, U):
    return bool(med > U and share >= 0.8)


# ---------------------------------------------------------------- 1 複製
def run_rep(r, m0, lam, jobs):
    t0 = time.time()
    writers, models, _, n = SY.build("coauthor", 3, r["seed"], SY.lam_rule("dose", lam), m0, SEED)
    assert n == P
    with ProcessPoolExecutor(jobs, initializer=_init, initargs=(writers, r["no"], sorted(MUT))) as ex:
        js = [(a, i) for a in ALPHAS for i in range(ml.POOL_STARTS)]
        st = dict(zip(js, ex.map(job_start, js, chunksize=1)))
        full = {a: best_of([st[(a, i)] for i in range(ml.POOL_STARTS)]) for a in ALPHAS}
        je = [(a, w, full[a]) for a in ALPHAS for w in range(P)]
        exc = {(a, w): v for (a, w, _), v in zip(je, ex.map(job_excl, je, chunksize=1))}
        pool = {w: {a: exc[(a, w)][2] for a in ALPHAS} for w in range(P)}
        astar = pick_alpha(pool)
        js = [(w, k, a) + exc[(a, w)][:2] for a in sorted(set(astar.values())) for k in KS[::-1] for w in range(P)]
        res = {(w, k, a): v for (w, k, a, _, _), v in zip(js, ex.map(job_self, js, chunksize=1))}
    out = dict(rep=r, lam=lam, alpha=[astar[w] for w in range(P)],
               smoothing=[pool[w]["0.03"] - pool[w]["1"] for w in range(P)],
               g=[SY.gain(models[w], m0, ml.seqs_of([writers[w][i] for i in DT.split(len(writers[w]), 1, HO)[1]]))
                  for w in range(P)] if lam else [0.0] * P, k={})
    for k in KS:
        d, tau = remainder({(w, a): v[0] for (w, kk, a), v in res.items() if kk == k},
                           {w: v[1] for (w, kk, a), v in res.items() if kk == k}, pool, astar)
        out["k"][str(k)] = dict(d=d, tau=tau, median=float(np.median(d)), share=float(np.mean(np.array(d) > 0)))
    out["seconds"] = time.time() - t0
    return out


def code_hash():
    return hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()


def run(npz, m0_json, out, jobs):
    J = json.load(open(m0_json))
    if hashlib.sha256(open(npz, "rb").read()).hexdigest() != J["npz_sha256"]:
        sys.exit("npz の SHA-256 が m0_fit.json と違う")
    Z = np.load(npz)
    m0 = {"G1": SY.make_m0(3, SEED), "G2": dict(kind="ar", **{k: np.array(Z["a0.03_" + k]) for k in ("pi", "A", "H", "C")})}
    lam = {g: {float(x): c["lam"] for x, c in json.load(open(p))["cal"]["3"].items()} for g, p in CAL.items()}
    os.makedirs(os.path.join(out, "replicates"), exist_ok=True)
    keep, ch, spent = rows(), code_hash(), []
    n0 = sum(r["g"] == 0 for r in keep)
    for r in list(keep):
        if r not in keep:
            continue
        p = os.path.join(out, "replicates", "%02d.json" % r["no"])
        if os.path.exists(p):
            old = json.load(open(p))
            if old["code_hash"] != ch or old["rep"] != r or old["m0_sha256"] != J["npz_sha256"]:
                sys.exit("複製 %02d のコード・行・m0 が今回と違う" % r["no"])
            spent.append(old["seconds"])
            continue
        R = run_rep(r, m0[r["gen"]], lam[r["gen"]][r["g"]] if r["g"] else 0.0, jobs)
        R.update(code_hash=ch, m0_sha256=J["npz_sha256"])
        with open(p + ".tmp", "w", newline="\n") as f:
            json.dump(R, f)
        os.replace(p + ".tmp", p)
        spent.append(R["seconds"])
        print("%02d %s g=%g 種 %d: %.0f 秒" % (r["no"], r["gen"], r["g"], r["seed"], R["seconds"]), flush=True)
        if len(spent) == 1:
            h = spent[0] / 3600
            print("見積もり: 差 0 の %d 本 %.1f 時間・全部 %.1f 時間" % (n0, h * n0, h * len(keep)), flush=True)
            if h * n0 > 10:
                sys.exit("差 0 の見積もりが 10 時間を超えた。止めて研究者に聞く")
            if h * len(keep) > 14:
                keep = [x for x in keep if x["g"] != 1e-2]
                print("1e-2 の段を落とした（conditions の規則）", flush=True)
    json.dump(dict(kept=[r["no"] for r in keep], seconds=sum(spent), jobs=jobs, code_hash=ch, m0_sha256=J["npz_sha256"],
                   python=sys.version.split()[0], numpy=np.__version__), open(os.path.join(out, "plan.json"), "w"), indent=1)


def report(out):
    pl = json.load(open(os.path.join(out, "plan.json")))
    R = [json.load(open(os.path.join(out, "replicates", "%02d.json" % n))) for n in pl["kept"]]
    S = dict(plan=pl, cells={}, smoothing={}, alpha={})
    L = ["# 平滑をそろえた比べ・合成の書き手（合成の値だけ。実データは残りの中央値と割合だけ）", "",
         "| 生成器 | k | 差 0 の中央値 [最小, 中央, 最大] | U | FA | DR 0.01 | DR 0.03 | 実データ | 実データが U を超え割合 0.8 以上 | 実データを超えた差 0 |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    ok, above = {}, {}
    for gen in ("G1", "G2"):
        G = [r for r in R if r["rep"]["gen"] == gen]
        null = sorted((r for r in G if r["rep"]["g"] == 0), key=lambda r: r["rep"]["seed"])
        S["smoothing"][gen] = [float(np.median(r["smoothing"])) for r in null]
        S["alpha"][gen] = {a: sum(r["alpha"].count(a) for r in null) for a in ALPHAS}
        for k in ("5", "15"):
            c = [(r["k"][k]["median"], r["k"][k]["share"]) for r in null]
            U = max(m for m, _ in c[:5])
            fa = float(np.mean([detected(m, s, U) for m, s in c[5:]]))
            dr = {}
            for g in (1e-2, 3e-2):
                x = [r["k"][k] for r in G if r["rep"]["g"] == g]
                dr[str(g)] = float(np.mean([detected(q["median"], q["share"], U) for q in x])) if x else None
            med = [m for m, _ in c]
            ok[gen, k], above[gen, k] = fa <= 0.2, detected(*REAL[k], U)
            S["cells"][gen + " k=" + k] = dict(U=U, FA=fa, DR=dr, null=med, null_share=[s for _, s in c], real=REAL[k],
                                               real_detected=above[gen, k], null_above_real=sum(m > REAL[k][0] for m in med),
                                               planted={str(g): [r["k"][k]["median"] for r in G if r["rep"]["g"] == g] for g in (1e-2, 3e-2)},
                                               tau={t: sum(r["k"][k]["tau"].count(t) for r in null) for t in TAUS})
            L.append("| %s | %s | %.2e, %.2e, %.2e | %.2e | %.1f | %s | %s | %.2e (%.2f) | %s | %d / %d |" % (
                gen, k, min(med), np.median(med), max(med), U, fa, dr["0.01"], dr["0.03"], *REAL[k], above[gen, k],
                S["cells"][gen + " k=" + k]["null_above_real"], len(med)))
    if all(ok.values()) and all(above.values()):
        S["reading"] = "N1"
    elif any(all(REAL[k][0] <= S["cells"][g + " k=" + k]["U"] for k in REAL) for g in ("G1", "G2")):
        S["reading"] = "N2"
    else:
        S["reading"] = "N3"
    L += ["", "読みの形: **%s**" % S["reading"], "",
          "平滑の効き（共通(0.03) − 共通(1) の中央値・差 0 の種ごと・実データ 1.6e-3）: " +
          "・".join("%s %.2e〜%.2e" % (g, min(v), max(v)) for g, v in S["smoothing"].items()),
          "選ばれた倍率（差 0 の書き手の数）: %s" % S["alpha"]]
    json.dump(S, open(os.path.join(out, "summary.json"), "w", newline="\n"), indent=1)
    open(os.path.join(out, "tables.md"), "w", newline="\n", encoding="utf-8").write("\n".join(L) + "\n")
    print("\n".join(L))


# ---------------------------------------------------------------- 門
def same(a, b):
    return all(np.array_equal(a[k], b[k]) for k in ("pi", "A", "H", "C"))


def selftest():
    G = {}
    m0 = SY.make_m0(3, SEED)
    w0, _, _, _ = SY.build("coauthor", 3, 0, SY.lam_rule("dose", 0.0), m0, SEED)
    units = [[dict(seqs=[s[:120] for s in u["seqs"]], pflag=[p[:120] for p in u["pflag"]]) for u in us[:8]] for us in w0[:4]]
    _init(units, 0, sorted(MUT))
    seqs, D = _full_data()
    st = ml.pool_starts(*AR3, np.random.default_rng([SEED + 11, 0, SI]), seqs)
    whole, _ = H.fit(st, D, H.base_prior(*AR3))
    full = best_of([job_start(("1", i)) for i in range(ml.POOL_STARTS)])
    G["P-FULL"] = same(whole, full)
    m, sb, _ = job_excl(("1", 0, full))
    pa, pb = prior("1", 1000, sb), H.make_prior(*AR3, 1000, sb)
    G["P-PRIOR"] = all(np.array_equal(pa[k], pb[k]) for k in pa) and np.array_equal(prior("0.03")["C"], 0.03 * H.base_prior(*AR3)["C"])
    tr = ml.seqs_of(units[0][:3])
    _, h, T = H.r0_r1(tr)
    Dt = H.Data(tr, chunk=H.CHUNK)
    a = fit_self(Dt, m, sb, np.random.default_rng(1), h, T, "1")
    b, _ = ml.fit_self_all(*AR3, Dt, m, sb, np.random.default_rng(1), h, T)
    c = fit_self(Dt, m, sb, np.random.default_rng(1), h, T, "0.03")
    ref, _ = H.fit([("pool", m), ("rand", H.random_model(*AR3, np.random.default_rng(1), r1=T, r0=h))], Dt,
                   {k: 0.03 * v for k, v in H.base_prior(*AR3).items()})
    G["P-SELF"] = all(same(a[t], b[t]) for t in ml.TAUS_FIT) and same(c[0], ref)
    rng = np.random.default_rng(3)
    pool = {v: {x: float(rng.normal()) for x in ALPHAS} for v in range(5)}
    selfs = {(v, x): {t: float(rng.normal()) for t in TAUS} for v in range(5) for x in ALPHAS}
    r1 = {v: 0.0 for v in range(5)}
    a0 = pick_alpha(pool)
    t0 = remainder(selfs, r1, pool, a0)[1]
    good = True
    for w in range(5):
        for x in ALPHAS:
            p2 = {v: dict(q) for v, q in pool.items()}
            p2[w][x] += 100.0
            good &= pick_alpha(p2)[w] == a0[w]
        for t in TAUS:
            s2 = {q: dict(z) for q, z in selfs.items()}
            s2[(w, a0[w])][t] += 100.0
            good &= remainder(s2, r1, pool, a0)[1][w] == t0[w]
    G["P-SELW"] = good
    s = {(v, "1"): {t: (0.5 if t == "100" else 0.0) for t in TAUS} for v in range(3)}
    d, tau = remainder(s, {v: 0.0 for v in range(3)}, {v: {x: 0.2 for x in ALPHAS} for v in range(3)}, {v: "1" for v in range(3)})
    G["P-SIGN"] = np.allclose(d, 0.3) and tau == ["100"] * 3 and detected(.2, .8, .1) and not detected(.1, 1, .1) and not detected(.2, .79, .1)
    return {k: bool(v) for k, v in G.items()}


def main():
    a = sys.argv[1:]
    if a[0] == "selftest":
        if "--mutate" in a:
            MUT.add(a[a.index("--mutate") + 1])
        G = selftest()
        print(json.dumps(dict(mut=sorted(MUT), gates=G)))
        sys.exit(0 if all(G.values()) else 1)
    if a[0] == "run":
        run(a[1], a[2], a[3], int(a[4]))
    elif a[0] == "report":
        report(a[1])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
