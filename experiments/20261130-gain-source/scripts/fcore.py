"""F: 周辺を本人の頻度に合わせて傾けた共有 hmm3（conditions D1）と次数の軸の 0 次。

使い方（HP Z2・実データ）:
  python3 -I fcore.py run <coauthor_work_obs> <tau_extend_writer_values.coauthor.json> <out_raw.json> <status.json> <jobs> [--run-id ID]
書き手ごとの値は repo の外（out_raw）にだけ書く。status.json（repo）には門の通り・外れの数・時間だけを書き、GF の値は書かない。
全書き手・全 τ の傾けが解けるまで GF の値を書かず表示もしない（P-TILTRUN）。
変異（GS_MUT）: n1 τ の選びに w 自身を入れる・n2 共有の 0 次に w の単位を入れる・n3 傾けの反復を 1 回で止める・
n8 得を押下のある記号の行から読む・n12 傾けの「解けない」を飛ばして続ける。
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import base  # noqa: E402
from base import DT, H, ml  # noqa: E402

MUT = set(m for m in os.environ.get("GS_MUT", "").split(",") if m)
KS = ["5", "15"]
H_CO = ml.DATASETS["coauthor"]["H"]            # 5
P15_MIN = ml.DATASETS["coauthor"]["panels"]["P15"][0]   # 20
TAUS_DESC = sorted(ml.TAU_KEYS, key=ml.tau_val, reverse=True)
TILT_TOL, TILT_MAX = 1e-10, 10_000
REPRO_REL = 1e-9
G3_TOL = 1e-12
NSYM = H.NSYM
BASE_B = H.BASE["B"]                            # 0.5（主の解析の放出の基の擬似度数）


# ---------------------------------------------------------------- τ の選び（他人）
def select_tau(vals, w):
    """ml.select_other（w を除く・候補は ∞ から 0 へ大きい順・同点は先の大きい τ）。n1 は w 自身を入れる。"""
    if "n1" in MUT:
        best, bv = None, None
        for c in TAUS_DESC:
            m = float(np.median([vals[v][c] for v in vals]))
            if bv is None or m > bv:
                best, bv = c, m
        return best
    return ml.select_other(vals, w, TAUS_DESC)


def row_index():
    """読む列（0 = 全記号・n8 は 1 = 押下のある記号）。"""
    return 1 if "n8" in MUT else 0


# ---------------------------------------------------------------- 周辺と傾け
def state_marginal(pi, A, lengths):
    """q = Σ_seq Σ_{t<len} π A^t / Σ len（n_w を全記号で数えるのと同じ重み）。"""
    lengths = np.asarray([int(x) for x in lengths if int(x) > 0])
    T = int(lengths.max())
    cnt = np.array([(lengths > t).sum() for t in range(T)], dtype=float)
    v = np.asarray(pi, dtype=float).copy()
    q = np.zeros_like(v)
    for t in range(T):
        q += cnt[t] * v
        v = v @ A
    return q / lengths.sum()


def mbar(B, q):
    return q @ B


def sym_counts(seqs):
    c = np.zeros(NSYM)
    for s in seqs:
        np.add.at(c, np.asarray(s, dtype=np.int64), 1.0)
    return c


def target(n_w, mb, tau):
    """p_w^τ(s) = (n_w(s) + 0.5 + τ m̄(s)) / (N_w + 13 + τ)。τ = inf は m̄。"""
    if tau == float("inf"):
        return mb.copy()
    return (n_w + BASE_B + tau * mb) / (n_w.sum() + BASE_B * NSYM + tau)


def tilted_B(B, v):
    X = B * v[None, :]
    return X / X.sum(1, keepdims=True)


def tilt(B, q, p):
    """共通の記号の重み v を反復で解く。返り値: (B', 解けたか, 回数)。"""
    v = np.ones(B.shape[1])
    it = 0
    for it in range(1, TILT_MAX + 1):
        Bt = tilted_B(B, v)
        marg = q @ Bt
        if not (np.isfinite(Bt).all() and np.isfinite(marg).all()):
            return Bt, ("n12" in MUT), it
        if np.abs(marg - p).max() < TILT_TOL:
            return Bt, True, it
        if "n3" in MUT and it == 1:
            return Bt, True, it
        v = v * p / marg
        if not np.isfinite(v).all():
            return tilted_B(B, np.where(np.isfinite(v), v, 1.0)), ("n12" in MUT), it
    Bt = tilted_B(B, v)
    ok = np.abs(q @ Bt - p).max() < TILT_TOL
    return Bt, (ok or "n12" in MUT), it


def tilted_model(m, Bt):
    return dict(kind="hmm", pi=m["pi"].copy(), A=m["A"].copy(), B=Bt)


def tilt_model(pool_m, q, n_w, mb, tau):
    """τ ごとの傾けたモデル。τ = ∞ は共有 hmm3 そのもの（v = 1）。返り値: (母数, 解けたか, 回数)。"""
    if tau == float("inf"):
        return pool_m, True, 0
    Bt, solved, it = tilt(pool_m["B"], q, target(n_w, mb, tau))
    return tilted_model(pool_m, Bt), solved, it


def unsolved_list(res, ws, ks=KS):
    """P-TILTRUN: 解けなかった (書き手, k, τ) の一覧。1 件でもあれば F を止める。"""
    return [(w, k, t) for w in ws for k in ks for t, ok in res[w]["k"][k]["solved"].items() if not ok]


# ---------------------------------------------------------------- 0 次（状態 1 つの HMM・基 0.5）
def start0():
    return dict(kind="hmm", pi=np.ones(1), A=np.ones((1, 1)), B=np.full((1, NSYM), 1.0 / NSYM))


def fit_pool0(writers, w):
    """w を除く共有の 0 次（n2 は w の単位を入れる）。返り値: 母数・S̄・当てはめに入った記号の数。"""
    seqs = ml.seqs_of(ml.pool_units(writers, H_CO, exclude=None if "n2" in MUT else w))
    D = H.Batched(seqs, chunk=H.CHUNK)
    m, _ = H.fit([("u", start0())], D, H.make_prior("hmm", 1, 0))
    S, _ = H.counts(m, D)
    return m, H.sbar_of(S, D.nobs), D.nobs


def fit_self0(train_seqs, sb):
    D = H.Data(train_seqs, chunk=H.CHUNK)
    out = {}
    for tau in ml.TAUS_FIT:
        m, _ = H.fit([("u", start0())], D, H.make_prior("hmm", 1, tau, sb))
        out[str(tau)] = m
    return out


# ---------------------------------------------------------------- 1 書き手
def f_writer(units, pool_m, pool0, ks=KS):
    """pool_m: w を除く共有 hmm3。pool0: (w を除く共有 0 次, S̄, 記号数)。返り値は書き手ごとの値（repo の外にだけ書く）。"""
    n = len(units)
    _, test = DT.split(n, 1, H_CO)
    ev_units = [units[i] for i in test]
    ev = ml.Eval(ml.seqs_of(ev_units), ml.pflags_of(ev_units))
    ev_lens = [len(s) for s in ml.seqs_of(ev_units)]
    pool_v = ev.ll(pool_m)[0]
    p0m, p0sb, p0n = pool0
    pool0_v = ev.ll(p0m)[0]
    out = dict(pool=pool_v, pool0=pool0_v, pool0_nobs=int(p0n), k={})
    for k in ks:
        train, test2 = DT.split(n, int(k), H_CO)
        assert test2 == test
        tr = ml.seqs_of([units[i] for i in train])
        q = state_marginal(pool_m["pi"], pool_m["A"], [len(s) for s in tr])
        q_ev = state_marginal(pool_m["pi"], pool_m["A"], ev_lens)
        mb = mbar(pool_m["B"], q)
        n_w = sym_counts(tr)
        GF, ok, iters, evdiff = {}, {}, {}, {}
        for t in ml.TAU_KEYS:
            mt, solved, it = tilt_model(pool_m, q, n_w, mb, ml.tau_val(t))
            ok[t], iters[t] = bool(solved), int(it)
            GF[t] = (ev.ll(mt)[0] - pool_v if mt is not pool_m else 0.0) if solved else None
            evdiff[t] = float(np.abs(q @ mt["B"] - q_ev @ mt["B"]).max())
        z = fit_self0(tr, p0sb)
        Z = {t: ev.ll(z[t])[0] - pool0_v for t in z}
        Z[ml.INF] = 0.0
        out["k"][k] = dict(GF=GF, solved=ok, iters=iters, eval_marginal_diff=evdiff, zero=Z, n_train=int(sum(len(s) for s in tr)))
    return out


# ---------------------------------------------------------------- 実データの得（tau-extend）
def read_g3_summary(path=base.TAU_SUMMARY):
    """P-G3（Mac）: tau-extend の summary の得（本人 hmm3・τ 他人 − 共有 hmm3）。n8 は押下のある記号の行。"""
    S = json.load(open(path, encoding="utf-8"))
    E = S["datasets"]["coauthor"]["em"]["P15"]
    row = ("pressed" if "n8" in MUT else "all") + "/self_minus_pool_same"
    out = {}
    for k in KS:
        r = E[k]["structs"]["hmm3"]["tau_other"][row]
        out[k] = dict(median=float(r["median"]), n=int(r["n"]),
                      remainder=float(E[k]["two_stage"]["other"]["two_stage_other"]["all/self_minus_pool_same"]["median"]),
                      n_train=float(E[k]["n_train"]["median"]))
    return out


def g3_from_values(V, ws):
    """書き手ごとの値（tau-extend の raw）から G3_w(τ) = 本人 hmm3(τ) − 共有 hmm3。返り値 {k: {w: {τ: 値}}}。"""
    j = row_index()
    return {k: {w: {t: V[str(w)]["em"]["k"][k]["self"]["hmm3"][t][j] - V[str(w)]["em"]["pool"]["hmm3"][j]
                    for t in ml.TAU_KEYS} for w in ws} for k in KS}


def pick(vals, ws):
    return {w: select_tau({v: vals[v] for v in ws}, w) for w in ws}


# ---------------------------------------------------------------- 駆動（HP Z2）
def panel_of(ns):
    return [w for w, n in enumerate(ns) if n >= H_CO + 1 and n >= P15_MIN]


def _f_job(job):
    writers = ml._W["coauthor"]
    w = job["w"]
    pool0 = fit_pool0(writers, w)
    return w, f_writer(writers[w], job["pool_m"], pool0)


def run(coa, tau_raw, out_raw, status_path, jobs, run_id):
    t0 = time.time()
    raw = os.path.realpath(out_raw)
    if raw.startswith(os.path.realpath(base.ROOT) + os.sep):
        sys.exit("書き手ごとの値の置き場が repo の中を指している")
    st = dict(run_id=run_id, seed=base.SEED, code_hash=base.code_hash(), stopped=None, tau_raw_sha256=base.sha(tau_raw))
    writers, _ = ml.load("coauthor", coa, base.SEED)
    ns = [len(u) for u in writers]
    ws = panel_of(ns)
    st["panel_n"] = len(ws)
    V = json.load(open(tau_raw, encoding="utf-8"))["coauthor"]
    with ProcessPoolExecutor(jobs, initializer=ml._init, initargs=({"coauthor": coa}, base.SEED, [])) as ex:
        full_m, full_d = list(ex.map(ml.fit_pool_full, [dict(ds="coauthor", si=0, seed=base.SEED)]))[0]
        pres = list(ex.map(ml.fit_pool_excl, [dict(ds="coauthor", w=w, start=full_m) for w in ws], chunksize=1))
        pools = {w: pres[i][0] for i, w in enumerate(ws)}
        st["seconds_pools"] = time.time() - t0
        # P-REPRO: 当て直した共有 hmm3 の評価が tau-extend の書き手ごとの値と相対 1e-9 以内
        rel = []
        for w in ws:
            units = writers[w]
            _, test = DT.split(len(units), 1, H_CO)
            ev = ml.Eval(ml.seqs_of([units[i] for i in test]), ml.pflags_of([units[i] for i in test]))
            a, b = ev.ll(pools[w])[0], V[str(w)]["em"]["pool"]["hmm3"][0]
            rel.append(abs(a - b) / abs(b))
        st["P-REPRO"] = dict(passed=bool(len(ws) == 17 and all_within(rel, REPRO_REL)), n=len(ws),
                             max_rel_diff=float(max(rel)) if np.all(np.isfinite(rel)) else None)
        # P-G3（HP Z2）: 書き手ごとの値から数え直した中央値が summary と 1e-12 以内
        G3 = g3_from_values(V, ws)
        g3s = read_g3_summary()
        diffs = {}
        for k in KS:
            ch = pick(G3[k], ws)
            diffs[k] = abs(base_median([G3[k][w][ch[w]] for w in ws]) - g3s[k]["median"])
        st["P-G3"] = dict(passed=bool(all_within(list(diffs.values()), G3_TOL)), abs_diff=diffs)
        if not (st["P-REPRO"]["passed"] and st["P-G3"]["passed"]):
            st["stopped"] = "P-REPRO" if not st["P-REPRO"]["passed"] else "P-G3"
            st["seconds"] = time.time() - t0
            base.write_json(st, status_path)
            print("F は門（%s）で止まった" % st["stopped"], flush=True)
            sys.exit(3)
        t1 = time.time()
        res = dict(ex.map(_f_job, [dict(w=w, pool_m=pools[w]) for w in ws], chunksize=1))
    st["seconds_writers"] = time.time() - t1
    # P-TILTRUN: 全書き手・全 τ の傾けが解けるまで GF を書かない
    st["P-TILTRUN"] = tiltrun_gate(res, ws)
    st["pool_full_diag"] = dict(winner=full_d["winner"], nonconv=full_d["nonconv"])
    if not st["P-TILTRUN"]["passed"]:
        st["stopped"] = "P-TILTRUN"
        st["seconds"] = time.time() - t0
        base.write_json(st, status_path)
        print("F は傾けの解けない例で止まった（P-TILTRUN）", flush=True)
        sys.exit(3)
    out = dict(run_id=run_id, seed=base.SEED, code_hash=st["code_hash"], panel=ws,
               writers={str(w): dict(F=res[w], G3={k: G3[k][w] for k in KS}) for w in ws})
    base.write_json(out, raw)
    st["raw_sha256"] = base.sha(raw)
    st["seconds"] = time.time() - t0
    base.write_json(st, status_path)
    print("F 済み（%.0f 秒）" % st["seconds"], flush=True)


def all_within(xs, tol):
    """全部が有限で tol 以下（NaN を max で見落とさない）。"""
    a = np.asarray(xs, dtype=float)
    return bool(a.size > 0 and np.all(np.isfinite(a)) and np.all(a <= tol))


def tiltrun_gate(res, ws):
    """P-TILTRUN: 1 件でも解けなければ通らない（通らなければ駆動は GF を書かずに止める）。"""
    u = unsolved_list(res, ws)
    return dict(passed=not u, unsolved_n=len(u), unsolved_writers=len({x[0] for x in u}), unsolved_taus=sorted({x[2] for x in u}))


def base_median(xs):
    return float(np.quantile(np.asarray(xs, dtype=float), 0.5, method="inverted_cdf"))


def main():
    argv = sys.argv[1:]
    run_id = None
    if "--run-id" in argv:
        i = argv.index("--run-id"); run_id = argv[i + 1]; argv = argv[:i] + argv[i + 2:]
    if argv[0] == "run":
        base.check()
        run(argv[1], argv[2], argv[3], argv[4], int(argv[5]), run_id)
    else:
        sys.exit("使い方: fcore.py run ...")


if __name__ == "__main__":
    main()
