"""τ を周辺尤度（変分の下界）で推す経験ベイズの行を、tau-extend の当て直しと並べる（conditions.md）。

使い方:
  python -I eb.py --selftest <out.json> [--mutate eX]
  python -I eb.py <coauthor_work_obs> <tau_extend_summary.json> <out_dir> <jobs> [--run-id ID]
書き手ごとの値は環境変数 GSE_EB_RAW（repo の外）にだけ書く。repo に出すのは集計値だけ。
EM の状態に名前を付けない（ADR-046 D1）。検定をしない。
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vb as V  # noqa: E402  （tau-extend の scripts を sys.path に足す）
import data as DT  # noqa: E402
import hmm2 as H  # noqa: E402
import ml  # noqa: E402

DS = "coauthor"
H_ = 5
TE_SEED = 2026110401            # tau-extend の SEED（当て直し）
CELLS = [5, 15]
P15_MIN = 20
TOP = V.GRID[-1]
MUT = set()                     # e1: F に評価の 1 単位を混ぜる・e4: τ̂ を argmin で選ぶ
STRUCTS = ml.STRUCTS            # hmm3・ar1・ar2・ar3
SN = [ml.sname(s) for s in STRUCTS]


def set_mut(mut):
    MUT.clear()
    MUT.update(mut)
    V.MUT.clear()
    V.MUT.update(mut)


# ---------------------------------------------------------------- 分けと選び
def train_test(n, k):
    train, test = DT.split(n, k, H_)
    if "e1" in MUT:
        train = train + [test[0]]
    return train, test


def check_disjoint(train, test, n):
    """V5: 学習と評価が交わらず、評価は後ろの 5 単位。"""
    return not (set(train) & set(test)) and test == list(range(n - H_, n))


def tau_hat(fsum):
    """fsum: GRID と同じ長さの F の和。最大（同点は大きい τ）。e4 は最小。"""
    f = np.asarray(fsum, dtype=float)
    if "e4" in MUT:
        return V.GRID[int(np.argmin(f))]
    best = None
    for i in range(len(f)):
        if best is None or f[i] >= f[best]:
            best = i
    return V.GRID[best]


def struct_hat(fbest):
    """fbest: {構造名: F の和（その構造の τ̂ で）}。最大（同点は自由な母数の少ない構造）。"""
    order = sorted(STRUCTS, key=lambda s: H.n_free(*s))
    best, bv = None, None
    for s in order:
        v = fbest[ml.sname(s)]
        if bv is None or v > bv:
            best, bv = ml.sname(s), v
    return best


# ---------------------------------------------------------------- ワーカー
_W = {}


def _init(path, mut):
    set_mut(mut)
    ml.set_mut([])
    ml._init({DS: path}, TE_SEED, [])
    _W["w"] = ml._W[DS]


def writer_job(job):
    """tau-extend の eval_writer と同じ（keep_fits だけ足す・乱数に影響しない）。"""
    t0 = time.time()
    units = _W["w"][job["w"]]
    rng = np.random.default_rng([TE_SEED + 10, job["wseq"]])
    em = ml.em_writer(units, H_, job["ks"], job["pools"], rng, full=job["full"], keep_fits=True)
    fits = em.pop("fits")
    keep = {name: {str(k): {"0": fits[name][str(k)]["0"]} for k in CELLS} for name in fits}
    return dict(n=len(units), em=em, sec=time.time() - t0), keep


def _train_data(w, k):
    units = _W["w"][w]
    n = len(units)
    train, test = train_test(n, k)
    if not check_disjoint(train, test, n):
        raise AssertionError("V5: 学習と評価が交わる")
    return H.Data(ml.seqs_of([units[i] for i in train]), chunk=H.CHUNK), units, test


def f_job(job):
    """書き手 v・構造・k の F_v(τ)（GRID の全て）。"""
    t0 = time.time()
    kind, K = job["s"]
    D, _, _ = _train_data(job["w"], job["k"])
    pool_m, sb = job["pool"]
    starts = [("pool", pool_m), ("self0", job["self0"])]
    F, diag = [], []
    for tau in V.GRID:
        f, _, d = V.vb_fit(kind, D, V.prior_a(kind, K, tau, sb), starts)
        F.append(f)
        diag.append(d)
    return dict(F=F, nonconv=sum(d["nonconv"] for d in diag), decreases=sum(d["decreases"] for d in diag),
                winner_pool=sum(d["winner"] == "pool" for d in diag), sec=time.time() - t0)


def pred_job(job):
    """標的 w・構造・k: τ̂ の MAP（主）・τ̂ の変分の事後平均（副 1）・τ̂_{−w} の MAP（副 2）・τ = 10^7 の MAP（参照）。"""
    kind, K = job["s"]
    D, units, test = _train_data(job["w"], job["k"])
    ev = ml.Eval(ml.seqs_of([units[i] for i in test]), ml.pflags_of([units[i] for i in test]))
    pool_m, sb = job["pool"]
    starts = [("pool", pool_m), ("self0", job["self0"])]
    out = {}
    cache = {}
    for lab, tau in (("main", job["tau"]), ("excl", job["tau_excl"]), ("top", TOP)):
        if tau not in cache:
            m, d = H.fit(starts, D, H.make_prior(kind, K, tau, sb))
            cache[tau] = (ev.ll(m)[0], d)
        out[lab] = cache[tau][0]
    _, u, d = V.vb_fit(kind, D, V.prior_a(kind, K, job["tau"], sb), starts)
    out["vbmean"] = ev.ll(V.post_mean(kind, u))[0]
    out["vb_nonconv"], out["vb_decreases"] = d["nonconv"], d["decreases"]
    return out


# ---------------------------------------------------------------- P-REPRO
def compare(a, b, path="", out=None):
    """数の葉は差の最大、それ以外は完全一致。'ci' の下は照らさない。"""
    out = out if out is not None else dict(max_abs=0.0, mismatched=0, compared=0)
    if isinstance(a, dict) and isinstance(b, dict):
        for k in set(a) | set(b):
            if k == "ci":
                continue
            if k not in a or k not in b:
                out["mismatched"] += 1
                continue
            compare(a[k], b[k], path + "/" + str(k), out)
    elif isinstance(a, bool) or isinstance(b, bool) or a is None or b is None or isinstance(a, str) or isinstance(b, str):
        out["compared"] += 1
        out["mismatched"] += int(a != b)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        out["compared"] += 1
        if isinstance(a, int) and isinstance(b, int):
            out["mismatched"] += int(a != b)
        else:
            d = abs(float(a) - float(b))
            out["max_abs"] = max(out["max_abs"], d)
            out["mismatched"] += int(d > 1e-7)
    else:
        out["compared"] += 1
        out["mismatched"] += int(a != b)
    return out


# ---------------------------------------------------------------- 本計算
def run(path, te_summary, out_dir, jobs, run_id):
    raw = os.environ.get("GSE_EB_RAW")
    repo = os.path.realpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../.."))
    if not raw or os.path.realpath(raw).startswith(repo + os.sep):
        sys.exit("GSE_EB_RAW が無いか repo の中を指している（書き手ごとの値は repo の外だけ）")
    t0 = time.time()
    cfg = ml.DATASETS[DS]
    writers, _ = ml.load(DS, path, TE_SEED)
    ns = [len(ss) for ss in writers]
    elig = [i for i, n in enumerate(ns) if n >= H_ + 1]
    p15 = [w for w in elig if ns[w] >= P15_MIN]
    ex = ProcessPoolExecutor(jobs, initializer=_init, initargs=(path, sorted(MUT)))
    cache = raw + ".stage2.pkl"  # 当て直しの途中の保存（repo の外・後段で落ちたときの再開だけに使う）
    if os.path.exists(cache):
        import pickle
        pools, results, self0, t_saved = pickle.load(open(cache, "rb"))
        t1 = t2 = time.time()
    else:
        full = list(ex.map(ml.fit_pool_full, [dict(ds=DS, si=ml.SEQ_NO[s], seed=TE_SEED) for s in STRUCTS]))
        full_m = {ml.sname(s): full[i][0] for i, s in enumerate(STRUCTS)}
        pj = [dict(ds=DS, w=w, start=full[si][0]) for w in p15 for si in range(len(STRUCTS))]
        pres = list(ex.map(ml.fit_pool_excl, pj, chunksize=1))
        pools, it = {}, iter(pres)
        for w in p15:
            pools[w] = {}
            for s in STRUCTS:
                m, sb, _ = next(it)
                pools[w][ml.sname(s)] = (m, sb)
        t1 = time.time()
        jl = [dict(w=w, wseq=elig.index(w), ks=[k for k in cfg["grid"] if k <= ns[w] - H_], pools=pools[w], full=full_m)
              for w in p15]
        wres = list(ex.map(writer_job, jl, chunksize=1))
        results = {w: r for w, (r, _) in zip(p15, wres)}
        self0 = {w: f for w, (_, f) in zip(p15, wres)}
        t2 = time.time()
        import pickle
        pickle.dump((pools, results, self0, dict(pools=t1 - t0, writers=t2 - t1)), open(cache, "wb"))
    # P-REPRO
    S_new = ml.summarize_em(results, cfg, ns, np.random.default_rng(TE_SEED + 4))
    S_old = json.load(open(te_summary, encoding="utf-8"))["datasets"][DS]["em"]
    rep = compare(S_new["P15"], S_old["P15"])
    rep["passed"] = rep["mismatched"] == 0
    json.dump(dict(run_id=run_id, **rep), open(os.path.join(out_dir, "repro_check.json"), "w"), indent=1)
    if not rep["passed"]:
        ex.shutdown()
        print("P-REPRO が外れた: " + json.dumps(rep), file=sys.stderr)
        return 5
    # 変分の下界 F_v(τ)
    fj = [dict(w=v, s=s, k=k, pool=pools[v][ml.sname(s)], self0=self0[v][ml.sname(s)][str(k)]["0"])
          for v in p15 for s in STRUCTS for k in CELLS]
    fres = list(ex.map(f_job, fj, chunksize=1))
    F = {}
    fdiag = dict(nonconv=0, decreases=0, winner_pool=0, fits=0)
    for j, r in zip(fj, fres):
        F[(j["w"], ml.sname(j["s"]), j["k"])] = r["F"]
        fdiag["nonconv"] += r["nonconv"]
        fdiag["decreases"] += r["decreases"]
        fdiag["winner_pool"] += r["winner_pool"]
        fdiag["fits"] += len(V.GRID)
    t3 = time.time()
    # τ̂ と構造
    sel = {}
    for k in CELLS:
        sk = dict(tau={}, tau_excl={}, struct=None, struct_excl={})
        fbest = {}
        for name in SN:
            tot = np.sum([F[(v, name, k)] for v in p15], axis=0)
            sk["tau"][name] = tau_hat(tot)
            fbest[name] = float(tot[V.GRID.index(sk["tau"][name])])
            sk["tau_excl"][name] = {w: tau_hat(np.sum([F[(v, name, k)] for v in p15 if v != w], axis=0)) for w in p15}
        sk["struct"] = struct_hat(fbest)
        for w in p15:
            fb = {}
            for name in SN:
                tot = np.sum([F[(v, name, k)] for v in p15 if v != w], axis=0)
                fb[name] = float(tot[V.GRID.index(sk["tau_excl"][name][w])])
            sk["struct_excl"][w] = struct_hat(fb)
        sk["fsum_at_hat"] = fbest
        sel[k] = sk
    # 標的の予測
    pjobs = [dict(w=w, s=s, k=k, pool=pools[w][ml.sname(s)], self0=self0[w][ml.sname(s)][str(k)]["0"],
                  tau=sel[k]["tau"][ml.sname(s)], tau_excl=sel[k]["tau_excl"][ml.sname(s)][w])
             for w in p15 for s in STRUCTS for k in CELLS]
    pres2 = list(ex.map(pred_job, pjobs, chunksize=1))
    ex.shutdown()
    P = {(j["w"], ml.sname(j["s"]), j["k"]): r for j, r in zip(pjobs, pres2)}
    t4 = time.time()
    summary = summarize(results, p15, P, sel, fdiag, ns)
    summary.update(run_id=run_id, seconds=dict(pools=t1 - t0, writers=t2 - t1, vb=t3 - t2, pred=t4 - t3),
                   four_tuple=dict(writers=len(p15), units_per_writer=ml.q([ns[w] for w in p15]),
                                   eval_symbols=int(sum(results[w]["em"]["n_eval"] for w in p15)),
                                   questions="使わない", stall_episodes="使わない（0）"))
    json.dump(summary, open(os.path.join(out_dir, "summary.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    json.dump(dict(run_id=run_id, values={str(w): {"%s/%d" % (n, k): P[(w, n, k)] for n in SN for k in CELLS} for w in p15},
                   F={"%d/%s/%d" % key: v for key, v in F.items()}), open(raw, "w"))
    return 0


def _chosen(results, p15, k):
    """当て直した前の手順の選び（ml.summarize_em と同じ関数）: 構造ごとの τ 他人と 2 段（他人）。"""
    taus_desc = sorted(ml.TAU_KEYS, key=ml.tau_val, reverse=True)
    ch = {}
    for s in STRUCTS:
        vals = ml.em_values(results, p15, k, s)
        ch[ml.sname(s)] = {w: (ml.sname(s), ml.select_other(vals, w, taus_desc)) for w in p15}
    jv = ml.joint_values(results, p15, k)
    jc = ml.joint_cands()
    ch["two_stage"] = {w: ml.select_joint(jv, w, jc) for w in p15}
    return ch


def summarize(results, p15, P, sel, fdiag, ns):
    rng = np.random.default_rng(int(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "SEED")).read()) + 4)
    out = dict(cells={}, f_diag=fdiag, grid=V.GRID)

    def pool(w, name):
        return results[w]["em"]["pool"][name][0]

    def r1(w, k):
        return results[w]["em"]["k"][str(k)]["r1"][0]

    def chosen_ll(w, k, pick):
        name, t = pick
        return results[w]["em"]["k"][str(k)]["self"][name][t][0]

    for k in CELLS:
        ch = _chosen(results, p15, k)
        sk = sel[k]
        C = dict(tau_hat={n: sk["tau"][n] for n in SN}, struct_hat=sk["struct"],
                 tau_hat_excl={n: ml.count_vals(sk["tau_excl"][n].values()) for n in SN},
                 struct_hat_excl=ml.count_vals(sk["struct_excl"].values()),
                 grid_end=dict(low=sum(sk["tau"][n] == 0 for n in SN), high=sum(sk["tau"][n] == TOP for n in SN)),
                 fsum_at_hat=sk["fsum_at_hat"], rows={})
        rows = [("eb_hmm3", lambda w: "hmm3"), ("eb_ar1", lambda w: "ar1"), ("eb_ar3", lambda w: "ar3"),
                ("eb_two_stage", lambda w: sk["struct"])]
        for row, nm in rows:
            R = {}
            for var in ("main", "vbmean", "excl", "top"):
                def me(w, var=var, nm=nm):
                    name = nm(w)
                    if var == "excl" and row == "eb_two_stage":
                        name = sk["struct_excl"][w]
                    return P[(w, name, k)][var], name
                d_pool = [me(w)[0] - pool(w, me(w)[1]) for w in p15]
                d_r1 = [me(w)[0] - r1(w, k) for w in p15]
                R[var] = {"minus_pool_same": ml.delta_stats(d_pool, rng), "minus_r1": ml.delta_stats(d_r1, rng)}
            # 対の差: EB の主 − 並べる行（同じ構造の τ 他人・2 段どうし）
            key = "two_stage" if row == "eb_two_stage" else nm(None)
            d_pair = [P[(w, nm(w), k)]["main"] - chosen_ll(w, k, ch[key][w]) for w in p15]
            R["main_minus_chosen"] = ml.delta_stats(d_pair, rng)
            C["rows"][row] = R
        # 並べる行（当て直した前の手順）
        CR = {}
        for key in ("hmm3", "ar1", "ar3", "two_stage"):
            pick = ch[key]
            CR[key] = {"minus_pool_same": ml.delta_stats([chosen_ll(w, k, pick[w]) - pool(w, pick[w][0]) for w in p15], rng),
                       "minus_r1": ml.delta_stats([chosen_ll(w, k, pick[w]) - r1(w, k) for w in p15], rng),
                       "chosen": ml.count_vals("%s/%s" % pick[w] for w in p15)}
        C["chosen_rows"] = CR
        # 得と残りの比（主）と読み（D5）
        g = C["rows"]["eb_hmm3"]["main"]["minus_pool_same"]["median"]
        rem = C["rows"]["eb_two_stage"]["main"]["minus_pool_same"]["median"]
        C["R_EB"] = (g / rem) if rem > 0 else None
        share = C["rows"]["eb_hmm3"]["main"]["minus_r1"]["better_share"]
        C["reading"] = dict(
            L1="wins" if g > 0 else "does_not_win",
            L2="loses_all" if share == 0 else ("loses_most" if share <= 0.5 else "wins_most"),
            L3="no_positive_remainder" if rem <= 0 else ("below_1_30" if C["R_EB"] > 30 else "at_least_1_30"))
        C["pred_diag"] = dict(vb_nonconv=int(sum(P[(w, n, k)]["vb_nonconv"] for w in p15 for n in SN)),
                              vb_decreases=int(sum(P[(w, n, k)]["vb_decreases"] for w in p15 for n in SN)))
        out["cells"][str(k)] = C
    return out


if __name__ == "__main__":
    argv = sys.argv[1:]
    mut = []
    while "--mutate" in argv:
        i = argv.index("--mutate")
        mut.append(argv[i + 1])
        argv = argv[:i] + argv[i + 2:]
    set_mut(mut)
    run_id = None
    if "--run-id" in argv:
        i = argv.index("--run-id")
        run_id = argv[i + 1]
        argv = argv[:i] + argv[i + 2:]
    if argv[0] == "--selftest":
        import eb_selftest as selftest
        sys.exit(selftest.main(argv[1], sorted(mut), run_id))
    sys.exit(run(argv[0], argv[1], argv[2], int(argv[3]), run_id))
