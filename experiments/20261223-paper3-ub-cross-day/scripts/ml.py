"""論文 3 の所見を UB（28 日おきの 3 セッション・キーボードの交替）で確かめる（conditions.md・EM だけ）。
作業記録は .steering/20261125-paper3-next-venue/（判断 32〜42）。

手順は tau-extend（experiments/20261104-timeseries-tau-extend/scripts/ml.py）の D3 の行（τ 固定・τ 他人・2 段（他人））と、
split（experiments/20261112-selection-split-and-smoothing/scripts/sym.py・ab.py・compute.py）の対称の当て直しを写し、
データ・単位・パネル・読みだけを変えた（conditions U1〜U4）。変えた所は notes.md の「写したコードから変えた所」。

使い方:
  python3 -I ml.py --selftest <seed> <out.json> [--mutate mX] [--only NAME,...] [--run-id ID]
  python3 -I ml.py <obs.pkl> <seed> <out_dir> <jobs> [--run-id ID]
出力は集計値だけ。書き手の番号を書かない。範囲の端（最小・最大）を出さない。EM の状態に名前を付けない。
"""
import json
import os
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hmm2 as H  # noqa: E402
import hmm_b  # noqa: E402

STRUCTS = [("hmm", 3), ("ar", 1), ("ar", 2), ("ar", 3)]
SEQ_NO = {("hmm", 3): 0, ("ar", 1): 3, ("ar", 2): 4, ("ar", 3): 5}  # tau-extend の全員の共通の乱数の通し番号
TAUS_FIT = [0, 100, 1000, 10000, 30000, 100000, 300000, 1000000]
INF = "inf"
TAU_KEYS = [str(t) for t in TAUS_FIT] + [INF]
ALPHAS = ["0.03", "0.1", "0.3", "1", "3"]            # split の B1 と同じ倍率の格子
ALPHA_ORDER = ["1", "3", "0.3", "0.1", "0.03"]       # 同点は 1 倍、次に大きい倍率（split D4）
AR3 = ("ar", 3)
TASKS = ["copy", "free"]                              # task 0・task 1（conditions U2）
GROUPS = {"same": "baseline", "rot": "rotation"}
H_UB = 1                                              # 評価 = セッション 2 の 1 単位
KS = [1, 2]
B_BOOT = 2000
N_MIN = 6
OPPS = ("r1", "pool_same", "pool_hmm3")               # F-b は相手にしない（conditions U3 に無い）
MUT = set()  # m6: 学習に評価の単位を混ぜる・m8: τ 他人の選びに w を入れる・m11: τ = ∞ に全員の共通・
#              m12: 2 段（他人）に w を入れる・m13: 共通 − r1 を中央値どうしの差・m-ub3: 共通にセッション 2 を入れる・
#              y1: 対称の当て直しが本計算と別の乱数の開始点を使う・y2: 基に倍率を掛けない・y3: 対称の選びに w を入れる・
#              y4: 本人に倍率を渡さない・y5: 対称 2 段の τ = ∞ を共通(1) にする・y6: α の選びに w を入れる・
#              y7: G に hmm3 − r1 を取る・y8: 対称の選びに v 自身の α* を使う


def sname(s):
    return "%s%d" % s


def tau_val(t):
    return float("inf") if t == INF else float(t)


def set_mut(mut):
    H.MUT.clear()
    H.MUT.update(mut)
    MUT.clear()
    MUT.update(mut)


# ---------------------------------------------------------------- データ（conditions U2）
def unit_of(seq, pflag, session):
    return dict(start=session, session=session, seqs=[np.asarray(seq, dtype=np.int64)], pflag=[np.asarray(pflag, dtype=bool)])


def load_ub(obs_path):
    """obs.pkl → {課題: dict(writers=[[s0, s1, s2] の単位], groups=[群])}。書き手の並びは番号の昇順（番号そのものは返さない）。"""
    with open(obs_path, "rb") as f:
        obs = pickle.load(f)
    out = {}
    for ti, task in enumerate(TASKS):
        ids = sorted({u for (u, _, t) in obs if t == ti})
        writers, groups = [], []
        for u in ids:
            us = [obs.get((u, s, ti)) for s in range(3)]
            if any(x is None for x in us):
                raise SystemExit("3 セッションがそろわない書き手がいる")
            writers.append([unit_of(x["seq"], x["pflag"], s) for s, x in enumerate(us)])
            groups.append(us[0]["group"])
        out[task] = dict(writers=writers, groups=groups)
    return out


# ---------------------------------------------------------------- 分け方（tau-extend の data.py と同じ・H と k は UB の値）
def split(n, k, H_):
    """評価 = 後ろの H 単位、学習 = 評価の直前の k 単位。m6 は学習に評価の 1 単位を混ぜる。"""
    test = list(range(n - H_, n))
    train = list(range(n - H_ - k, n - H_))
    if "m6" in MUT:
        train = train[1:] + [test[0]]
    return train, test


def check_split(n, k, H_):
    tr, te = split(n, k, H_)
    return len(set(tr) & set(te)) == 0 and min(te) > max(tr) and len(tr) == k and len(te) == H_


def seqs_of(units):
    return [s for u in units for s in u["seqs"]]


def pflags_of(units):
    return [f for u in units for f in u["pflag"]]


def non_eval(units, H_):
    if "m-ub3" in MUT:
        return units
    return units[:len(units) - H_] if len(units) >= H_ + 1 else units


def pool_units(writers, H_, exclude=None):
    return [u for j, ss in enumerate(writers) if j != exclude for u in non_eval(ss, H_)]


# ---------------------------------------------------------------- EM の部品（tau-extend から写した）
def frozen_start():
    return dict(kind="hmm", pi=hmm_b.PI0.copy(), A=hmm_b.A0.copy(), B=hmm_b.B0.copy())


POOL_STARTS = 10


def pool_starts(kind, K, rng, seqs):
    _, h, T = H.r0_r1(seqs)
    st = []
    if (kind, K) == ("hmm", 3):
        st.append(("frozen", frozen_start()))
    while len(st) < POOL_STARTS:
        st.append(("rand%d" % len(st), H.random_model(kind, K, rng, r1=T, r0=h)))
    return st


def prior_alpha(kind, K, alpha):
    """基の擬似度数の全セル × α（split の compute.prior_alpha・α = 1 は base_prior と同じ）。"""
    pr = H.base_prior(kind, K)
    return {k: v * alpha for k, v in pr.items()}


def prior_sym(kind, K, tau, sbar, alpha):
    """倍率 α の基 + τ S̄（split の sym.prior_sym）。y2 は基に倍率を掛けない。"""
    pr = H.base_prior(kind, K)
    if "y2" not in MUT:
        pr = {k: v * alpha for k, v in pr.items()}
    if tau > 0:
        for key in H.keys_of(kind):
            pr[key] = pr[key] + tau * sbar[key]
    return pr


_W = {}


def writers_of(job):
    return job["writers"] if job.get("writers") is not None else _W[job["task"]]["writers"]


def fit_pool_full(job):
    """全員の共通（課題 × 構造 × α）。乱数は [SEED + 11, tau-extend の構造の通し番号, 課題]。開始点は tau-extend と同じ 10 個。"""
    writers = writers_of(job)
    kind, K = job["s"]
    seqs = seqs_of(pool_units(writers, job.get("H", H_UB)))
    rng = np.random.default_rng([job["seed"] + 11, SEQ_NO[job["s"]], job.get("ti", 0)])
    D = H.Batched(seqs, chunk=H.CHUNK)
    return H.fit(pool_starts(kind, K, rng, seqs), D, prior_alpha(kind, K, job.get("alpha", 1.0)))


class Eval:
    """評価の系列（切らない）。量は 1 歩先の対数尤度の 1 記号あたりの平均（全記号・窓に押下のある記号）。"""

    def __init__(self, seqs, pflags):
        keep = [i for i, s in enumerate(seqs) if len(s)]
        self.seqs = [seqs[i] for i in keep]
        self.D = H.Data(self.seqs)
        self.PF = np.zeros_like(self.D.M)
        for i, f in enumerate(pflags[j] for j in keep):
            self.PF[i, :len(f)] = f
        self.PF &= self.D.M

    def of_lp(self, lp):
        n, npf = self.D.M.sum(), self.PF.sum()
        return [float(lp[self.D.M].sum() / n), float(lp[self.PF].sum() / npf) if npf else None]

    def ll(self, m):
        return self.of_lp(H.pred_logprob(m, self.D))

    def ll_r1(self, h, T):
        lp = np.zeros(self.D.M.shape)
        for i, s in enumerate(self.seqs):
            s = np.asarray(s)
            lp[i, 0] = np.log(h[s[0]])
            lp[i, 1:len(s)] = np.log(T[s[:-1], s[1:]])
        return self.of_lp(lp)


def eval_of(units, H_):
    _, test = split(len(units), 1, H_)
    return Eval(seqs_of([units[i] for i in test]), pflags_of([units[i] for i in test]))


def fit_pool_excl(job):
    """w を除く共通（1 開始点 = 同じ α の全員の共通の解）。S̄ と、w の評価の単位での評価も返す（w = None は全員）。"""
    writers = writers_of(job)
    H_ = job.get("H", H_UB)
    seqs = seqs_of(pool_units(writers, H_, exclude=job["w"]))
    m0 = job["start"]
    kind, K = m0["kind"], len(m0["pi"])
    D = H.Batched(seqs, chunk=H.CHUNK)
    m, diag = H.fit([("full_pool", m0)], D, prior_alpha(kind, K, job.get("alpha", 1.0)))
    S, _ = H.counts(m, D)
    ll = eval_of(writers[job["w"]], H_).ll(m) if job["w"] is not None else None
    return m, H.sbar_of(S, D.nobs), diag, ll


def fit_self_all(kind, K, D, pool_m, sb, rng, h, T):
    """tau-extend と同じ。返り値に τ = 0 の乱数の開始点を足した（対称の当て直しが同じ開始点を使うため）。"""
    out, diag = {}, {}
    rand = H.random_model(kind, K, rng, r1=T, r0=h)
    m0, d0 = H.fit([("pool", pool_m), ("rand", rand)], D, H.base_prior(kind, K))
    out[0], diag[0] = m0, d0
    for tau in TAUS_FIT[1:]:
        m, d = H.fit([("pool", pool_m), ("self0", m0)], D, H.make_prior(kind, K, tau, sb))
        out[tau], diag[tau] = m, d
    return out, diag, rand


def fit_self_sym(kind, K, D, pool_m, sb, rand, alpha):
    """split の fit_self_sym と同じ形（事前分布 = α 倍の基 + τ S̄(α)・開始点は本計算の τ = 0 と同じ乱数の開始点）。
    y4 は本人に倍率を渡さない。"""
    if "y4" in MUT:
        alpha = 1.0
    out = {}
    m0, _ = H.fit([("pool", pool_m), ("rand", rand)], D, prior_sym(kind, K, 0, None, alpha))
    out[0] = m0
    for tau in TAUS_FIT[1:]:
        out[tau], _ = H.fit([("pool", pool_m), ("self0", m0)], D, prior_sym(kind, K, tau, sb, alpha))
    return out


def em_writer(units, H_, ks, pools, rng, structs=None, full=None, keep_fits=False, keep_starts=False):
    """1 書き手の EM（tau-extend の em_writer から、折り目・外した構造の乱数・F-b を除いた）。
    pools: {構造名: (w を除く共通の母数, S̄)}。乱数の並べ: 構造 → k →（τ = 0 の乱数の開始点）。"""
    n = len(units)
    ev = eval_of(units, H_)
    res = dict(pool={}, k={}, n_eval=int(ev.D.M.sum()))
    if keep_fits:
        res["fits"] = {}
    starts = {}
    for k in ks:
        train, _ = split(n, k, H_)
        tr_seqs = seqs_of([units[i] for i in train])
        _, h, T = H.r0_r1(tr_seqs)
        res["k"][str(k)] = dict(r1=ev.ll_r1(h, T), self={}, diag={}, n_train=int(sum(len(s) for s in tr_seqs)))
    for s in (STRUCTS if structs is None else structs):
        kind, K = s
        name = sname(s)
        pool_m, sb = pools[name]
        inf_m = full[name] if ("m11" in MUT and full is not None) else pool_m
        res["pool"][name] = ev.ll(pool_m)
        for k in ks:
            train, _ = split(n, k, H_)
            tr = seqs_of([units[i] for i in train])
            D = H.Data(tr, chunk=H.CHUNK)
            _, h, T = H.r0_r1(tr)
            fits, diag, rand = fit_self_all(kind, K, D, pool_m, sb, rng, h, T)
            starts[(name, k)] = rand
            if keep_fits:
                res["fits"].setdefault(name, {})[str(k)] = {str(t): fits[t] for t in TAUS_FIT}
            rk = res["k"][str(k)]
            rk["self"][name] = {str(t): ev.ll(fits[t]) for t in TAUS_FIT}
            rk["self"][name][INF] = ev.ll(inf_m)
            rk["diag"][name] = {str(t): dict(winner=diag[t]["winner"], gap12=diag[t]["gap12"], nonconv=diag[t]["nonconv"],
                                             decreases=diag[t]["decreases"]) for t in TAUS_FIT}
    if keep_starts:
        return res, starts
    return res


def sym_writer(units, H_, ks, alphas, pools_a, starts, seed_alt=None):
    """対称の当て直し（ar3）: alphas の各 α で、本人を α 倍の基 + τ S̄(α) で当て直す。pools_a: {α: (共通(α), S̄(α))}。
    開始点は本計算の ar3 の τ = 0 と同じ乱数の開始点（y1 は別の乱数の流れから引き直す）。返り値: {α: {k: {τ: [全記号, 押下]}}}。"""
    n = len(units)
    ev = eval_of(units, H_)
    out = {}
    alt = np.random.default_rng(seed_alt) if seed_alt is not None else None
    for a in alphas:
        pm, sb = pools_a[a]
        out[a] = {}
        for k in ks:
            train, _ = split(n, k, H_)
            tr = seqs_of([units[i] for i in train])
            rand = starts[("ar3", k)]
            if "y1" in MUT:
                _, h, T = H.r0_r1(tr)
                rand = H.random_model("ar", 3, alt, r1=T, r0=h)
            fits = fit_self_sym("ar", 3, H.Data(tr, chunk=H.CHUNK), pm, sb, rand, float(a))
            out[a][str(k)] = {str(t): ev.ll(fits[t]) for t in TAUS_FIT}
    return out


# ---------------------------------------------------------------- ワーカー
def _init(obs_path, mut):
    set_mut(mut)
    _W.update(load_ub(obs_path))


def job_full(job):
    m, d = fit_pool_full(job)
    return m, dict(winner=d["winner"], gap12=d["gap12"], nonconv=d["nonconv"], decreases=d["decreases"])


def job_excl(job):
    return fit_pool_excl(job)


def eval_writer(job):
    t0 = time.time()
    units = writers_of(job)[job["w"]]
    rng = np.random.default_rng([job["seed"] + 10, job["ti"], job["wseq"]])
    em, starts = em_writer(units, H_UB, KS, job["pools"], rng, full=job["full"], keep_starts=True)
    alphas = [a for a in job["sym_alphas"] if a != "1"]
    sym = sym_writer(units, H_UB, KS, alphas, job["pools_a"], starts,
                     seed_alt=[job["seed"] + 12, job["ti"], job["wseq"]])
    sym["1"] = {str(k): {str(t): em["k"][str(k)]["self"]["ar3"][str(t)] for t in TAUS_FIT} for k in KS}
    return dict(n=len(units), em=em, sym=sym, sec=time.time() - t0)


# ---------------------------------------------------------------- 選び（tau-extend・split と同じ規則）
def pick(values, members, cands):
    """members の中央値がいちばん大きい候補（同点は cands の先）。"""
    best, bv = None, None
    for c in cands:
        xs = [values[v][c] for v in members if values[v].get(c) is not None]
        if not xs:
            continue
        m = float(np.median(xs))
        if bv is None or m > bv:
            best, bv = c, m
    return best


def select_other(values, w, cands):
    return pick(values, [v for v in values if v != w or "m8" in MUT], cands)


def select_joint(values, w, cands):
    return pick(values, [v for v in values if v != w or "m12" in MUT], cands)


def tau_cands():
    return sorted(TAU_KEYS, key=tau_val, reverse=True)


def joint_cands():
    return [(sname(s), t) for t in tau_cands() for s in sorted(STRUCTS, key=lambda s: H.n_free(*s))]


def alpha_star(PA, ws):
    """{w: α*}。PA: {v: {α: [全記号, 押下]}}（ar3 の w を除く共通の評価）。w を除く v の pool_v(α) − pool_v(1) の中央値（split D4）。
    y6 は w を入れる。"""
    vals = {v: {a: PA[v][a][0] - PA[v]["1"][0] for a in ALPHAS} for v in ws}
    return {w: pick(vals, [v for v in ws if v != w or "y6" in MUT], ALPHA_ORDER) for w in ws}


# ---------------------------------------------------------------- 集計の部品（tau-extend と同じ・worse_share を足した）
def q(xs):
    xs = [x for x in xs if x is not None]
    if not xs:
        return None
    if len(xs) < N_MIN:
        return dict(n=len(xs), suppressed=True)
    a = np.array(xs, dtype=float)
    qs = np.quantile(a, [0.25, 0.5, 0.75], method="inverted_cdf")
    return dict(median=float(qs[1]), q25=float(qs[0]), q75=float(qs[2]), n=len(xs))


def boot_median(vals, rng):
    a = np.array([v for v in vals if v is not None], dtype=float)
    if len(a) < N_MIN:
        return None
    idx = rng.integers(0, len(a), (B_BOOT, len(a)))
    meds = np.median(a[idx], axis=1)
    return [float(np.quantile(meds, 0.025)), float(np.quantile(meds, 0.975))]


def delta_stats(d, rng):
    d = [x for x in d if x is not None]
    if not d:
        return None
    if len(d) < N_MIN:
        return dict(n=len(d), suppressed=True)
    r = q(d)
    r["better_share"] = float(np.mean([x > 0 for x in d]))
    r["worse_share"] = float(np.mean([x < 0 for x in d]))
    r["ci"] = boot_median(d, rng)
    return r


def count_vals(vs):
    out = {}
    for v in vs:
        out[str(v)] = out.get(str(v), 0) + 1
    n = sum(out.values())
    return out if n >= N_MIN else dict(n=n, suppressed=True)


def tau_region(taus):
    taus = [t for t in taus if t is not None]
    r = dict(inside=0, low_end=0, high_finite_end=0, inf=0)
    for t in taus:
        if t == INF:
            r["inf"] += 1
        elif t == "0":
            r["low_end"] += 1
        elif t == str(TAUS_FIT[-1]):
            r["high_finite_end"] += 1
        else:
            r["inside"] += 1
    return r if len(taus) >= N_MIN else dict(n=len(taus), suppressed=True)


# ---------------------------------------------------------------- 集計: EM（パネル × k）
def em_values(results, ws, k, s):
    return {v: {t: results[v]["em"]["k"][str(k)]["self"][sname(s)][t][0] - results[v]["em"]["pool"][sname(s)][0]
                for t in TAU_KEYS} for v in ws}


def joint_values(results, ws, k):
    out = {}
    for v in ws:
        rk = results[v]["em"]["k"][str(k)]
        out[v] = {(sname(s), t): rk["self"][sname(s)][t][0] - rk["r1"][0] for s in STRUCTS for t in TAU_KEYS}
    return out


def pool_r1_values(results, ws, k, name, j):
    ps = [results[w]["em"]["pool"][name][j] for w in ws]
    rs = [results[w]["em"]["k"][str(k)]["r1"][j] for w in ws]
    if "m13" in MUT:
        ok = [(a, b) for a, b in zip(ps, rs) if a is not None and b is not None]
        d = float(np.median([a for a, _ in ok]) - np.median([b for _, b in ok])) if ok else None
        return [d] * len(ws)
    return [None if a is None or b is None else a - b for a, b in zip(ps, rs)]


def em_rows(results, ws, k, rows, rng):
    out = {}
    for r, pk in rows.items():
        o = {}
        for j, lab in enumerate(("all", "pressed")):
            for opp in OPPS:
                d = []
                for w in ws:
                    name, t = pk[w] if pk[w] is not None else (None, None)
                    if t is None:
                        d.append(None)
                        continue
                    rk = results[w]["em"]["k"][str(k)]
                    me = rk["self"][name][t][j]
                    if opp == "r1":
                        other = rk["r1"][j]
                    elif opp == "pool_same":
                        other = results[w]["em"]["pool"][name][j]
                    else:
                        other = results[w]["em"]["pool"]["hmm3"][j]
                    d.append(None if me is None or other is None else me - other)
                o[lab + "/self_minus_" + opp] = delta_stats(d, rng)
        out[r] = o
    return out


def em_diag(results, ws, k, name):
    out = {}
    for t in TAUS_FIT:
        ds = [results[w]["em"]["k"][str(k)]["diag"][name][str(t)] for w in ws]
        out[str(t)] = dict(winner=count_vals(d["winner"] for d in ds), gap12=q([d["gap12"] for d in ds]),
                           nonconv_starts=int(sum(d["nonconv"] for d in ds)), decreases=int(sum(d["decreases"] for d in ds)))
    return out


def sub(a, b):
    return None if a is None or b is None else a - b


def sym_self(results, PA, v, a, k, t, j=0):
    """本人'(v, α, k, τ)。τ = ∞ は共通(α)（y5 は共通(1)）。"""
    if t == INF:
        return PA[v]["1" if "y5" in MUT else a][j]
    return results[v]["sym"][a][str(k)][t][j]


def sym_picks(results, PA, ws, k, astar):
    """対称 2 段（ar3 の中・本人'(τ) − r1 で選ぶ）と対称 τ 他人（本人'(τ) − 共通(α) で選ぶ）。w の α* での v の値を使う。
    w を除く v の中央値（y3 は w を入れる）。"""
    cands = tau_cands()
    mem = lambda w: [v for v in ws if v != w or "y3" in MUT]  # noqa: E731
    pj, pt = {}, {}
    for w in ws:
        av = (lambda v: astar[v]) if "y8" in MUT else (lambda v, a=astar[w]: a)  # noqa: E731  y8: v 自身の α* を使う
        jv = {v: {t: sym_self(results, PA, v, av(v), k, t) - results[v]["em"]["k"][str(k)]["r1"][0] for t in cands} for v in ws}
        tv = {v: {t: (0.0 if t == INF else sym_self(results, PA, v, av(v), k, t) - PA[v][av(v)][0]) for t in cands} for v in ws}
        pj[w], pt[w] = pick(jv, mem(w), cands), pick(tv, mem(w), cands)
    return pj, pt


def sym_cell(results, PA, ws, k, astar, rng):
    pj, pt = sym_picks(results, PA, ws, k, astar)
    out = dict(alpha_star=count_vals(astar[w] for w in ws))
    for lab, j in (("all", 0), ("pressed", 1)):
        def sd(w, t):
            return sym_self(results, PA, w, astar[w], k, t, j)
        out[lab] = dict(
            joint=dict(self_minus_poolA=delta_stats([sub(sd(w, pj[w]), PA[w][astar[w]][j]) for w in ws], rng),
                       self_minus_r1=delta_stats([sub(sd(w, pj[w]), results[w]["em"]["k"][str(k)]["r1"][j]) for w in ws], rng),
                       self_minus_pool1=delta_stats([sub(sd(w, pj[w]), PA[w]["1"][j]) for w in ws], rng)),
            tau_other=dict(self_minus_poolA=delta_stats([0.0 if pt[w] == INF else sub(sd(w, pt[w]), PA[w][astar[w]][j])
                                                         for w in ws], rng)))
    out["chosen_tau_joint"] = count_vals(pj.values())
    out["chosen_tau_joint_region"] = tau_region(pj.values())
    out["chosen_tau_other_region"] = tau_region(pt.values())
    out["poolA_minus_pool1"] = delta_stats([PA[w][astar[w]][0] - PA[w]["1"][0] for w in ws], rng)
    return out


def summarize_panel(results, PA, ws, rng):
    P = {}
    astar = alpha_star(PA, ws)
    for k in KS:
        E = dict(writers=len(ws), structs={}, two_stage={},
                 n_train=q([results[w]["em"]["k"][str(k)]["n_train"] for w in ws]),
                 n_eval=q([results[w]["em"]["n_eval"] for w in ws]))
        for s in STRUCTS:
            name = sname(s)
            vals = em_values(results, ws, k, s)
            rows = {"tau_" + t: {w: t for w in ws} for t in TAU_KEYS}
            rows["tau_other"] = {w: select_other(vals, w, tau_cands()) for w in ws}
            St = em_rows(results, ws, k, {r: {w: (name, t) for w, t in m.items()} for r, m in rows.items()}, rng)
            St["chosen_tau_other"] = count_vals(rows["tau_other"].values())
            St["chosen_tau_other_region"] = tau_region(rows["tau_other"].values())
            St["pool_minus_r1"] = {lab: delta_stats(pool_r1_values(results, ws, k, name, j), rng)
                                   for j, lab in enumerate(("all", "pressed"))}
            St["diag"] = em_diag(results, ws, k, name)
            E["structs"][name] = St
        jv = joint_values(results, ws, k)
        jc = joint_cands()
        pk = {w: select_joint(jv, w, jc) for w in ws}
        T = em_rows(results, ws, k, {"two_stage_other": pk}, rng)
        T["chosen_struct"] = count_vals(p[0] if p else None for p in pk.values())
        T["chosen_tau"] = count_vals(p[1] if p else None for p in pk.values())
        T["chosen_tau_region"] = tau_region(p[1] if p else None for p in pk.values())
        E["two_stage"]["other"] = T
        E["sym"] = sym_cell(results, PA, ws, k, astar, rng)
        P[str(k)] = E
    return P, astar


# ---------------------------------------------------------------- 主の量と読み（conditions U4・記述の言葉の付け方）
def med(st):
    return None if st is None or st.get("suppressed") else st["median"]


def main_quantities(E):
    hm = E["structs"]["hmm3"]["tau_other"]
    ts = E["two_stage"]["other"]["two_stage_other"]
    return dict(G=hm["all/self_minus_r1" if "y7" in MUT else "all/self_minus_pool_same"], R=ts["all/self_minus_pool_same"],
                Rs=E["sym"]["all"]["joint"]["self_minus_poolA"],
                C_hmm3=hm["all/self_minus_r1"], C_two_stage=ts["all/self_minus_r1"])


def word_q1(C):
    m, neg = C["median"], C["worse_share"]
    if m < 0 and neg >= 0.8:
        return "再現した"
    if m >= 0 or neg < 0.5:
        return "再現しなかった"
    return "部分"


def word_q2(G, R, Rs):
    if G <= 0:
        return "再現しなかった（比べの前提が無い）"
    if G >= 10 * max(R, 0.0) and G >= 10 * max(Rs, 0.0):
        return "再現した"
    if G < 3 * max(R, 0.0):
        return "再現しなかった"
    return "部分"


def panel_word(w1, w2):
    """k = 1 と 2 が同じ言葉ならその言葉。「再現しなかった」と「再現しなかった（比べの前提が無い）」は同じ言葉と読む（判断 45）:
    両方なら「再現しなかった」で、括弧の書き分けはセルの言葉に残す。"""
    if w1 == w2:
        return w1
    if w1.split("（")[0] == w2.split("（")[0]:
        return w1.split("（")[0]
    return "k で分かれる"


def readings(S):
    out = {}
    for pn, P in S.items():
        cells = {}
        for k, E in P.items():
            mq = main_quantities(E)
            cells[k] = dict(Q1=word_q1(mq["C_hmm3"]), Q2=word_q2(med(mq["G"]), med(mq["R"]), med(mq["Rs"])))
        out[pn] = dict(cells=cells, Q1=panel_word(cells["1"]["Q1"], cells["2"]["Q1"]),
                       Q2=panel_word(cells["1"]["Q2"], cells["2"]["Q2"]))
    return out


# ---------------------------------------------------------------- 表（summary から作る・手で書き換えない）
def fmt(st):
    if st is None:
        return "—"
    if st.get("suppressed"):
        return "n = %d（伏せる）" % st["n"]
    ci = st.get("ci")
    return "%+.2e [%+.2e, %+.2e]（良 %.2f・悪 %.2f・n = %d・区間 %s）" % (
        st["median"], st["q25"], st["q75"], st["better_share"], st["worse_share"], st["n"],
        "[%+.2e, %+.2e]" % tuple(ci) if ci else "—")


def write_tables(S, path):
    L = ["# UB の別の日の試験（集計だけ・conditions.md U4）", "",
         "値は書き手の中央値 [四分位]（良 = 正の割合・悪 = 負の割合・n・中央値の区間）。全記号の量。範囲の端は出さない。", ""]
    for pn, P in S["panels"].items():
        L += ["## " + pn, "", "| k | G（得） | R（残り） | Rs（残り・sym） | C: hmm3 − r1 | C: 2 段 − r1 |", "|---|---|---|---|---|---|"]
        for k, E in P.items():
            mq = main_quantities(E)
            L.append("| %s | %s | %s | %s | %s | %s |" % (k, fmt(mq["G"]), fmt(mq["R"]), fmt(mq["Rs"]), fmt(mq["C_hmm3"]),
                                                     fmt(mq["C_two_stage"])))
        rd = S["readings"][pn]
        L += ["", "読み（Q1・Q2）: k = 1 は %s・%s、k = 2 は %s・%s。パネル: Q1 %s・Q2 %s。" % (
            rd["cells"]["1"]["Q1"], rd["cells"]["1"]["Q2"], rd["cells"]["2"]["Q1"], rd["cells"]["2"]["Q2"], rd["Q1"], rd["Q2"]), ""]
        for k, E in P.items():
            ts = E["two_stage"]["other"]
            L.append("- k = %s: 学習の記号 %s・評価の記号 %s。2 段（他人）の構造 %s・τ %s。sym の α* %s・τ の領域 %s。" % (
                k, E["n_train"].get("median") if E["n_train"] else "—", E["n_eval"].get("median") if E["n_eval"] else "—",
                json.dumps(ts["chosen_struct"], ensure_ascii=False), json.dumps(ts["chosen_tau_region"], ensure_ascii=False),
                json.dumps(E["sym"]["alpha_star"], ensure_ascii=False),
                json.dumps(E["sym"]["chosen_tau_joint_region"], ensure_ascii=False)))
        L.append("")
    L += ["## Q3（数字だけ・言葉を付けない）", "", "| パネル | k | G | R | Rs | hmm3 − r1 |", "|---|---|---|---|---|---|"]
    for pn, P in S["panels"].items():
        for k, E in P.items():
            mq = main_quantities(E)
            L.append("| %s | %s | %s | %s | %s | %s |" % (pn, k, *("%+.2e" % med(mq[x]) if med(mq[x]) is not None else "—"
                                                              for x in ("G", "R", "Rs", "C_hmm3"))))
    open(path, "w", newline="\n", encoding="utf-8").write("\n".join(L) + "\n")


# ---------------------------------------------------------------- 本計算
def run(obs_path, seed, out, jobs, run_id=None):
    raw = os.environ.get("GSE_ML_RAW")
    repo = os.path.realpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../.."))
    if not raw or os.path.realpath(raw).startswith(repo + os.sep):
        sys.exit("GSE_ML_RAW が無いか repo の中を指している（書き手ごとの値は repo の外だけ）")
    data = load_ub(obs_path)
    T = dict(run_id=run_id)
    t0 = time.time()
    with ProcessPoolExecutor(jobs, initializer=_init, initargs=(obs_path, sorted(MUT))) as ex:
        # 1 段目: 全員の共通（課題 × 構造・ar3 は倍率 5 つ）
        fj = [(task, sname(s), "1") for task in TASKS for s in STRUCTS] + \
             [(task, "ar3", a) for task in TASKS for a in ALPHAS if a != "1"]
        full = list(ex.map(job_full, [dict(task=t, ti=TASKS.index(t), s=(("hmm", 3) if n == "hmm3" else ("ar", int(n[2]))),
                                           alpha=float(a), seed=seed) for t, n, a in fj]))
        FULL = {key: r for key, r in zip(fj, full)}
        T["full_sec"] = time.time() - t0
        # w を除く共通（開始点は同じ α の全員の共通の解）
        ej = []
        for task in TASKS:
            for w in range(len(data[task]["writers"])):
                ej += [(task, w, n, a) for (t, n, a) in fj if t == task]
        exr = list(ex.map(job_excl, [dict(task=t, w=w, start=FULL[(t, n, a)][0], alpha=float(a)) for t, w, n, a in ej],
                          chunksize=2))
        EXC = {key: r for key, r in zip(ej, exr)}
        T["excl_sec"] = time.time() - t0
        # α*（パネルごと・w を除く v）と、パネルの中で選ばれた α の組
        astar, sym_alphas = {}, {}
        for task in TASKS:
            for pn, g in GROUPS.items():
                ws = [w for w, gg in enumerate(data[task]["groups"]) if gg == g]
                PA = {w: {a: EXC[(task, w, "ar3", a)][3] for a in ALPHAS} for w in ws}
                A = alpha_star(PA, ws)
                astar[(task, pn)] = A
                for w in ws:
                    sym_alphas[(task, w)] = sorted(set(A.values()), key=float)
        # 2 段目: 書き手ごと
        wj = []
        for task in TASKS:
            ti = TASKS.index(task)
            for w in range(len(data[task]["writers"])):
                wj.append(dict(task=task, ti=ti, w=w, wseq=w, seed=seed,
                               pools={sname(s): EXC[(task, w, sname(s), "1")][:2] for s in STRUCTS},
                               full={sname(s): FULL[(task, sname(s), "1")][0] for s in STRUCTS},
                               sym_alphas=sym_alphas[(task, w)],
                               pools_a={a: EXC[(task, w, "ar3", a)][:2] for a in sym_alphas[(task, w)]}))
        wres = list(ex.map(eval_writer, wj, chunksize=1))
        T["writers_sec"] = time.time() - t0
    RES = {(j["task"], j["w"]): r for j, r in zip(wj, wres)}
    json.dump({task: {str(w): dict(RES[(task, w)], pool_alpha={a: EXC[(task, w, "ar3", a)][3] for a in ALPHAS})
                      for w in range(len(data[task]["writers"]))} for task in TASKS},
              open(raw + ".json", "w"))
    S = dict(run_id=run_id, panels={}, pool_full_diag={}, pool_excl_diag={}, four_tuple={})
    for ti, task in enumerate(TASKS):
        rng = np.random.default_rng([seed + 4, ti])
        for pn, g in GROUPS.items():
            ws = [w for w, gg in enumerate(data[task]["groups"]) if gg == g]
            results = {w: RES[(task, w)] for w in ws}
            PA = {w: {a: EXC[(task, w, "ar3", a)][3] for a in ALPHAS} for w in ws}
            P, _ = summarize_panel(results, PA, ws, rng)
            S["panels"][task + "_" + pn] = P
        S["pool_full_diag"][task] = {"%s@%s" % (n, a): FULL[(task, n, a)][1] for (t, n, a) in fj if t == task}
        S["pool_excl_diag"][task] = {"%s@%s" % (n, a): dict(
            nonconv=int(sum(EXC[(task, w, n, a)][2]["nonconv"] for w in range(len(data[task]["writers"])))),
            decreases=int(sum(EXC[(task, w, n, a)][2]["decreases"] for w in range(len(data[task]["writers"])))),
            iters=q([EXC[(task, w, n, a)][2]["iters"][0] for w in range(len(data[task]["writers"]))]))
            for (t, n, a) in fj if t == task}
        S["four_tuple"][task] = dict(writers=len(data[task]["writers"]), units_per_writer=3,
                                     eval_symbols=int(sum(RES[(task, w)]["em"]["n_eval"] for w in range(len(data[task]["writers"])))),
                                     questions="使わない", stall_episodes="使わない（0）")
    S["readings"] = readings(S["panels"])
    S["seconds"] = dict(T, per_writer=q([r["sec"] for r in wres]))
    json.dump(S, open(os.path.join(out, "summary.json"), "w", newline="\n", encoding="utf-8"), indent=1, ensure_ascii=False)
    write_tables(S, os.path.join(out, "tables.md"))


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
        import selftest
        only = None
        if "--only" in argv:
            i = argv.index("--only")
            only = argv[i + 1].split(",")
            argv = argv[:i] + argv[i + 2:]
        sys.exit(selftest.main(int(argv[1]), argv[2], only, sorted(mut), run_id))
    run(argv[0], int(argv[1]), argv[2], int(argv[3]), run_id)
