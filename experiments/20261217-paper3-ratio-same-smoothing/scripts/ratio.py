"""得と残りの比を同じ平滑どうしで出し、区間を付ける（conditions.md）。CoAuthor P15・k = 5 と 15。

使い方（G-GEAR）:
  python -I ratio.py --selftest <out.json> [--mutate z1..z5] [--run-id ID]
  python -I ratio.py <coauthor_work_obs> <out_dir> <values_out.pkl> <jobs> [--run-id ID]
書き手ごとの値は <values_out.pkl>（repo の外・人は開かない）。repo には集計値だけを書く。
"""
import hashlib
import json
import os
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SYM_DIR = os.path.realpath(os.path.join(HERE, "..", "..", "20261112-selection-split-and-smoothing"))
SYM_PINNED = {
    "sym.py": "89af1834356255c319c1b45b9b43e7995942692ce51a2ec90525718ea69e2a0d",
    "compute.py": "df2dcb291eb8b385d3d1c4492f40d60764c8132d725c66cd467ca3ccc1ecbd6b",
    "ab.py": "6eb301ac3257083793056d098afb598b898aee0e1ce0f095a1a2d2f96b7508f0",
    "pinned4.py": "fbc19b1e394147b48d9f209911ce84029600455046abd33bc2f71684d50c6b2c",
}


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


_bad = [f for f, h in SYM_PINNED.items() if sha(os.path.join(SYM_DIR, "scripts", f)) != h]
if _bad:
    sys.exit("対称版のスクリプトの SHA-256 が条件の値と違う: %r" % _bad)
sys.path.insert(0, os.path.join(SYM_DIR, "scripts"))
import ab as AB  # noqa: E402
import compute as CP  # noqa: E402
import pinned4  # noqa: E402
import sym as SM  # noqa: E402
from pinned4 import H, ml  # noqa: E402

DT = ml.DT
MUT = set()  # z1: 折り目の乱数を引かない・z2: 本人に倍率を渡さない・z3: 得の選びに w を入れる・
#              z4: 比の区間で分子と分母を別の添字で抽出する・z5: w を除く共通で基に倍率を掛けない
SEED = 2026121702          # この試験の区間の乱数（SEED ファイルと照らす）
FSEED = pinned4.SEED       # 当てはめの乱数（mode・対称版と同じ 2026110401）
DS = "coauthor"
HMM3, AR3 = ("hmm", 3), ("ar", 3)
KS = [5, 15]
B_RATIO = 2000
BUDGET_HOURS = 3.0
SYM_SUMMARY = os.path.join(SYM_DIR, "results", "sym_summary.json")
SYM_PROV = os.path.join(SYM_DIR, "results", "provenance_sym.json")
TOL = 1e-7
ORDER = ["over_30", "over_10", "below_10", "no_gain"]  # 強い方が先（見出しの語は弱い方で決める）


# ---------------------------------------------------------------- 当てはめ
def job_excl(job):
    """w を除く共通（構造 s・倍率 α）。対称版の job_excl_sb を構造について一般にしたもの。z5 は基に倍率を掛けない。"""
    writers = CP.writers_of(job)
    H_ = ml.DATASETS[job["ds"]]["H"]
    kind, K = job["s"]
    seqs = ml.seqs_of(ml.pool_units(writers, H_, exclude=job["w"]))
    D = H.Batched(seqs, chunk=H.CHUNK)
    alpha = 1.0 if "z5" in MUT else job["alpha"]
    m, _ = H.fit([("full_pool", job["start"])], D, CP.prior_alpha(kind, K, alpha))
    S, _ = H.counts(m, D)
    return dict(m=m, sb=H.sbar_of(S, D.nobs), ll=CP.eval_of(writers[job["w"]], H_).ll(m))


def replay(units, H_, ks_all, ks_fit, pools, rng, alpha):
    """mode の em_writer の乱数の並べを引き直し、pools にある構造の ks_fit だけを当てはめる（対称版の replay_writer の一般化）。
    pools: {構造: (w を除く共通の母数, S̄)}。返り値: dict(self={構造名: {k: {τ: [全記号, 押下]}}}, r1={k: [..]}, n_eval)。"""
    n = len(units)
    _, test = DT.split(n, 1, H_)
    ev = ml.Eval(ml.seqs_of([units[i] for i in test]), ml.pflags_of([units[i] for i in test]))
    out = dict(self={}, r1={}, n_eval=int(ev.D.M.sum()))
    for k in ks_fit:
        train, _ = DT.split(n, k, H_)
        _, h, T = H.r0_r1(ml.seqs_of([units[i] for i in train]))
        out["r1"][str(k)] = ev.ll_r1(h, T)
    a_self = 1.0 if "z2" in MUT else alpha
    for s in ml.PREV_STRUCTS:
        if s in ml.DROPPED:
            ml.discard_draws(s, units, H_, ks_all, rng, True)
            continue
        kind, K = s
        for k in ks_all:
            train, _ = DT.split(n, k, H_)
            tr = ml.seqs_of([units[i] for i in train])
            _, h, T = H.r0_r1(tr)
            if s in pools and k in ks_fit:
                fits = SM.fit_self_sym(kind, K, H.Data(tr, chunk=H.CHUNK), pools[s][0], pools[s][1], rng, h, T, a_self)
                out["self"].setdefault(ml.sname(s), {})[str(k)] = {str(t): ev.ll(fits[t]) for t in ml.TAUS_FIT}
            else:
                H.random_model(kind, K, rng, r1=T, r0=h)
            if "z1" in MUT:
                continue
            for fit_i, _ in DT.folds(train):
                _, hf, Tf = H.r0_r1(ml.seqs_of([units[i] for i in fit_i]))
                H.random_model(kind, K, rng, r1=Tf, r0=hf)
    return out


def job_replay(job):
    writers = CP.writers_of(job)
    rng = np.random.default_rng([job["seed"] + 10, job["wseq"]])
    return replay(writers[job["w"]], ml.DATASETS[job["ds"]]["H"], job["ks_all"], job["ks_fit"], job["pools"], rng, job["alpha"])


# ---------------------------------------------------------------- 選びと量（D3）
def selfv(Sv, P, v, k, t):
    """本人(τ)（τ = ∞ は w を除く共通）の全記号の量。"""
    return P[v][0] if t == ml.INF else Sv[v][str(k)][t][0]


def gain_picks(ws, k, Sv, P):
    """得の τ: w を除く v の「本人(τ) − 共通」の中央値（mode の τ 他人と同じ規則・∞ は 0）。z3 は w を入れる。"""
    cands = ml.tau_cands()
    vals = {v: {t: (0.0 if t == ml.INF else Sv[v][str(k)][t][0] - P[v][0]) for t in cands} for v in ws}
    return {w: AB.pick(vals, [v for v in ws if v != w or "z3" in MUT], cands) for w in ws}


def gain_deltas(ws, k, Sv, P, r1):
    pk = gain_picks(ws, k, Sv, P)
    g = [0.0 if pk[w] == ml.INF else Sv[w][str(k)][pk[w]][0] - P[w][0] for w in ws]
    gr = [selfv(Sv, P, w, k, pk[w]) - r1[w][str(k)][0] for w in ws]
    return g, gr, pk


def sym_deltas(ws, k, S03, P03, r1):
    """対称版の sym_picks で選び、Rs（2 段）・2 段の 本人' − r1・Rt（τ 他人）を返す。"""
    R = {v: dict(em=dict(k={str(k): dict(r1=r1[v][str(k)])})) for v in ws}
    S = {v: S03[v] for v in ws}
    pj, pt = SM.sym_picks(ws, k, R, S, P03)
    rs = [selfv(S, P03, w, k, pj[w]) - P03[w][0] for w in ws]
    rr = [selfv(S, P03, w, k, pj[w]) - r1[w][str(k)][0] for w in ws]
    rt = [0.0 if pt[w] == ml.INF else selfv(S, P03, w, k, pt[w]) - P03[w][0] for w in ws]
    return rs, rr, rt, pj, pt


# ---------------------------------------------------------------- 比と区間（D4）・読み（D5）
def ratio_of(mn, md):
    if md > 0:
        return float(mn / md)
    return float("inf") if mn > 0 else float("-inf")


def ratio_ci(num, den, rng, B=B_RATIO):
    """書き手の添字を同時に復元抽出し、分子と分母の中央値の比の 2.5%・97.5% 点（inverted_cdf）。z4 は別の添字。"""
    num, den = np.asarray(num, dtype=float), np.asarray(den, dtype=float)
    n = len(num)
    idx = rng.integers(0, n, (B, n))
    idx2 = rng.integers(0, n, (B, n)) if "z4" in MUT else idx
    mn, md = np.median(num[idx], axis=1), np.median(den[idx2], axis=1)
    r = np.array([ratio_of(a, b) for a, b in zip(mn, md)])
    lo, hi = np.quantile(r, [0.025, 0.975], method="inverted_cdf")
    return dict(point=ratio_of(float(np.median(num)), float(np.median(den))), ci=[float(lo), float(hi)],
                n_pos_inf=int(np.sum(r == np.inf)), n_neg_inf=int(np.sum(r == -np.inf)),
                num_median=float(np.median(num)), den_median=float(np.median(den)))


def reading(gain_median, lower):
    if gain_median <= 0:
        return "no_gain"
    if lower >= 30:
        return "over_30"
    if lower >= 10:
        return "over_10"
    return "below_10"


def headline(reads):
    return max(reads, key=ORDER.index)


# ---------------------------------------------------------------- 門（実データ）
STAT_KEYS = ("median", "q25", "q75", "n", "better_share")


def cmp_stats(mine, ref, tag, diffs, bad):
    for key in STAT_KEYS:
        d = abs(float(mine[key]) - float(ref[key]))
        diffs.append(d)
        if not d <= TOL:
            bad.append("%s.%s" % (tag, key))


def gate_hmm1(cells1, mode_em):
    diffs, bad = [], []
    for k in KS:
        ref = mode_em[str(k)]["structs"]["hmm3"]
        c = cells1[str(k)]
        cmp_stats(c["gain"], ref["tau_other"]["all/self_minus_pool_same"], "k%d.gain" % k, diffs, bad)
        cmp_stats(c["minus_r1"], ref["tau_other"]["all/self_minus_r1"], "k%d.minus_r1" % k, diffs, bad)
        if c["chosen_tau"] != ref["chosen_tau_other"]:
            bad.append("k%d.chosen_tau" % k)
    return dict(passed=not bad, max_abs_diff=float(max(diffs)), mismatched=len(bad), compared=len(diffs) + len(KS))


def gate_sym03(cells, sym):
    diffs, bad = [], []
    for k in KS:
        ref = sym["cells"][str(k)]
        c = cells[str(k)]
        cmp_stats(c["Rs"], ref["joint"]["self_minus_pool03"], "k%d.Rs" % k, diffs, bad)
        cmp_stats(c["Rs_minus_r1"], ref["joint"]["self_minus_r1"], "k%d.Rs_r1" % k, diffs, bad)
        cmp_stats(c["Rt"], ref["tau_other"]["self_minus_pool03"], "k%d.Rt" % k, diffs, bad)
        if c["Rs_tau_region"] != ref["joint"]["chosen_tau_region"]:
            bad.append("k%d.Rs_region" % k)
        if c["Rt_tau_region"] != ref["tau_other"]["chosen_tau_region"]:
            bad.append("k%d.Rt_region" % k)
    return dict(passed=not bad, max_abs_diff=float(max(diffs)), mismatched=len(bad), compared=len(diffs) + 2 * len(KS))


# ---------------------------------------------------------------- 本計算
def write_json(obj, path):
    with open(path, "w", newline="\n", encoding="utf-8") as f:
        json.dump(json.loads(json.dumps(ml.enc(obj))), f, indent=1, ensure_ascii=False)


def fmt(x):
    return AB.fm(x)


def write_tables(S, path):
    L = ["# 得と残りの比（同じ平滑どうし・CoAuthor P15・集計値だけ）", "",
         "| k | 得 G_1 | 得 G_0.03 | G_0.03 − r1 | 選ばれた τ（G_0.03） | Rs（2 段） | Rt（τ 他人） | ρ = G_0.03 / Rs [区間] | ρ_t [区間] | ρ_mix = G_1 / Rs [区間] | 読み |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for k, C in S["cells"].items():
        r = C["ratios"]
        L.append("| %s | %s | %s | %s | %s | %s | %s | %.1f [%.1f, %.1f] | %.1f [%.1f, %.1f] | %.1f [%.1f, %.1f] | %s |" % (
            k, AB.st(C["G1"]["gain"]), AB.st(C["G03"]["gain"]), AB.st(C["G03"]["minus_r1"]),
            " ".join("%s:%d" % kv for kv in C["G03"]["chosen_tau"].items()), AB.st(C["Rs"]), AB.st(C["Rt"]),
            r["rho"]["point"], *r["rho"]["ci"], r["rho_t"]["point"], *r["rho_t"]["ci"],
            r["rho_mix"]["point"], *r["rho_mix"]["ci"], C["reading"]))
    L += ["", "見出しの語（弱い方）: %s" % S["headline"]]
    open(path, "w", newline="\n", encoding="utf-8").write("\n".join(L) + "\n")


def main(argv):
    run_id = None
    if "--run-id" in argv:
        i = argv.index("--run-id"); run_id = argv[i + 1]; argv = argv[:i] + argv[i + 2:]
    coa, out, vout, jobs = argv[0], argv[1], argv[2], int(argv[3])
    if not AB.outside_repo(vout):
        sys.exit("書き手ごとの値が repo の中を指している")
    if open(os.path.join(HERE, "..", "SEED")).read().strip() != str(SEED):
        sys.exit("SEED が条件の値と違う")
    if sha(SYM_SUMMARY) != json.load(open(SYM_PROV, encoding="utf-8"))["sym_summary_sha256"]:
        sys.exit("対称版の sym_summary.json が provenance の SHA-256 と違う")
    sym = json.load(open(SYM_SUMMARY, encoding="utf-8"))
    mode_em = json.load(open(pinned4.MODE_SUMMARY, encoding="utf-8"))["datasets"][DS]["em"]["P15"]
    cfg = ml.DATASETS[DS]
    H_ = cfg["H"]
    writers, _ = ml.load(DS, coa, FSEED)
    ns = [len(u) for u in writers]
    elig = [i for i, n in enumerate(ns) if n >= H_ + 1]
    ws = [w for w in elig if ns[w] >= cfg["panels"]["P15"][0]]
    if len(ws) != 17 or mode_em["5"]["writers"] != 17 or mode_em["15"]["writers"] != 17:
        sys.exit("P15 が 17 人でない（条件の前提と違う）")
    units_q = ml.q([ns[w] for w in ws])
    del writers
    T = dict(run_id=run_id)
    t0 = time.time()
    combos = [(HMM3, 1.0), (HMM3, 0.03), (AR3, 0.03)]
    pools = {}
    with ProcessPoolExecutor(jobs, initializer=ml._init, initargs=({DS: coa}, FSEED, [])) as ex:
        for s, a in combos:
            full = ex.submit(CP.job_full, dict(ds=DS, s=s, alpha=a, seed=FSEED)).result()
            res = list(ex.map(job_excl, [dict(ds=DS, w=w, s=s, start=full, alpha=a) for w in ws], chunksize=1))
            pools[(s, a)] = dict(zip(ws, res))
            T["pool_%s_%s_sec" % (ml.sname(s), a)] = time.time() - t0
            print("共通 %s α=%s（%.0f 秒）" % (ml.sname(s), a, time.time() - t0), flush=True)
            if (time.time() - t0) / 3600 > BUDGET_HOURS:
                write_json(T, os.path.join(out, "timing.json"))
                sys.exit("3 時間を超えた。止めて報告する")
        reps = {}
        for tag, a, ss in (("a1", 1.0, [HMM3]), ("a003", 0.03, [HMM3, AR3])):
            jl = [dict(ds=DS, w=w, wseq=elig.index(w), seed=FSEED, alpha=a, ks_fit=KS,
                       ks_all=[k for k in cfg["grid"] if k <= ns[w] - H_],
                       pools={s: (pools[(s, a)][w]["m"], pools[(s, a)][w]["sb"]) for s in ss}) for w in ws]
            reps[tag] = dict(zip(ws, ex.map(job_replay, jl, chunksize=1)))
            T["replay_%s_sec" % tag] = time.time() - t0
            print("本人 %s（%.0f 秒）" % (tag, time.time() - t0), flush=True)
    V = dict(ws=ws, pool={"%s_%s" % (ml.sname(s), a): {w: pools[(s, a)][w]["ll"] for w in ws} for s, a in combos},
             replay=reps)
    with open(vout, "wb") as fp:
        pickle.dump(V, fp)
    write_json(T, os.path.join(out, "timing.json"))
    r1 = {w: reps["a1"][w]["r1"] for w in ws}
    if any(reps["a003"][w]["r1"] != r1[w] for w in ws):
        sys.exit("2 本の引き直しで r1 が違う")
    P1, P03h, P03a = V["pool"]["hmm3_1.0"], V["pool"]["hmm3_0.03"], V["pool"]["ar3_0.03"]
    S1 = {w: reps["a1"][w]["self"]["hmm3"] for w in ws}
    S03h = {w: reps["a003"][w]["self"]["hmm3"] for w in ws}
    S03a = {w: reps["a003"][w]["self"]["ar3"] for w in ws}
    rng = np.random.default_rng([SEED, 1])
    st = lambda d: ml.delta_stats(d, rng)  # noqa: E731
    raw, cells = {}, {}
    for k in KS:
        g1, g1r, pk1 = gain_deltas(ws, k, S1, P1, r1)
        g3, g3r, pk3 = gain_deltas(ws, k, S03h, P03h, r1)
        rs, rr, rt, pj, pt = sym_deltas(ws, k, S03a, P03a, r1)
        raw[k] = dict(g1=g1, g3=g3, rs=rs, rt=rt)
        cells[str(k)] = dict(
            G1=dict(gain=st(g1), minus_r1=st(g1r), chosen_tau=ml.count_vals(pk1.values())),
            G03=dict(gain=st(g3), minus_r1=st(g3r), chosen_tau=ml.count_vals(pk3.values()),
                     chosen_tau_region=ml.tau_region(pk3.values())),
            Rs=st(rs), Rs_minus_r1=st(rr), Rt=st(rt),
            Rs_tau_region=ml.tau_region(pj.values()), Rt_tau_region=ml.tau_region(pt.values()))
    ck = dict(run_id=run_id, values_sha256=sha(vout),
              p_repro_hmm1=gate_hmm1({k: cells[k]["G1"] for k in cells}, mode_em),
              p_repro_sym03=gate_sym03(cells, sym))
    ck["passed"] = ck["p_repro_hmm1"]["passed"] and ck["p_repro_sym03"]["passed"]
    write_json(ck, os.path.join(out, "repro_check.json"))
    if not ck["passed"]:
        sys.exit(5)
    rr_ = np.random.default_rng(SEED)
    reads = {}
    for k in KS:
        R = raw[k]
        C = cells[str(k)]
        C["ratios"] = dict(rho=ratio_ci(R["g3"], R["rs"], rr_), rho_t=ratio_ci(R["g3"], R["rt"], rr_),
                           rho_mix=ratio_ci(R["g1"], R["rs"], rr_))
        C["reading"] = reads[k] = reading(C["G03"]["gain"]["median"], C["ratios"]["rho"]["ci"][0])
    S = dict(run_id=run_id, writers=len(ws), cells=cells, headline=headline(list(reads.values())),
             four_tuple=dict(writers=len(ws), units_per_writer=units_q,
                             eval_symbols=int(sum(reps["a1"][w]["n_eval"] for w in ws)), stall_episodes="使わない（0）"))
    write_json(S, os.path.join(out, "summary.json"))
    write_tables(json.loads(json.dumps(ml.enc(S))), os.path.join(out, "tables.md"))
    return 0


if __name__ == "__main__":
    argv = sys.argv[1:]
    if argv and argv[0] == "--selftest":
        sys.path.insert(0, HERE)  # 対称版と mode の scripts の selftest.py に影されない名前で読む
        import ratio_selftest
        sys.exit(ratio_selftest.main(argv[1:]))
    sys.exit(main(argv))
