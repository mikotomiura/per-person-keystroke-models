"""重ならない窓で両側の足す値を調整する（conditions.md）。
  both.py selftest [noalpha|selw]
  ALPHA_MULT=<a> both.py fit <coauthor_work> <side> <out_dir> <raw_dir> <jobs>
  both.py sum <raw_root> <results> <coauthor_work> <side> <out.json>
子プロセスは spawn でこのファイルを読み直すので、倍率は環境変数 ALPHA_MULT で渡す。
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.realpath(os.path.join(HERE, "../../20261231-nonoverlap-tuned-baselines/scripts")))
import tuned as TB  # noqa: E402
from tuned import DT, F, H, L, ml  # noqa: E402

ALPHAS = ["1", "0.01", "0.03", "0.1", "0.3", "3", "10"]
KS = ("5", "15")
CHAINS = ("chain_add", "chain_back", "chain_shared")
MUT = set()
_base = H.base_prior


def base(kind, K):
    a = 1.0 if "noalpha" in MUT else float(os.environ.get("ALPHA_MULT", "1"))
    return {k: v * a for k, v in _base(kind, K).items()}


H.base_prior = base  # make_prior も ml の当てはめも H.base_prior を呼ぶ


def back2(seqs):
    """本人の頻度へ寄せた連鎖。寄せる強さ c と、頻度に足す値 β の組（追加の条件）。"""
    h, T, f = TB.counts(seqs)
    h5, out = TB.norm(h + 0.5), {}
    for b in TB.BETAS:
        p = TB.norm(f + float(b))
        for c in TB.CS:
            out[(c, b)] = (h5, TB.norm(T + float(c) * p))
    return out


def pick(vals, w):
    """vals {書き手: {候補: 値}}。w を除く中央値が最大の候補（同点は候補の先）。"""
    vs = [v for v in vals if v != w or "selw" in MUT]
    c = list(next(iter(vals.values())))
    return c[int(np.argmax([np.median([vals[v][x] for v in vs]) for x in c]))]


def selftest():
    G = {}
    os.environ["ALPHA_MULT"] = "0.03"
    ok = True
    for kind, K in (("hmm", 3), ("ar", 1), ("ar", 3)):
        b = _base(kind, K)
        sb = {k: np.full_like(v, 0.1) for k, v in b.items()}
        p0, p1 = H.base_prior(kind, K), H.make_prior(kind, K, 100, sb)
        ok &= all(np.allclose(p0[k], 0.03 * b[k], atol=1e-15) and np.allclose(p1[k], 0.03 * b[k] + 10, atol=1e-12) for k in b)
    G["P-ALPHA"] = bool(ok)
    os.environ["ALPHA_MULT"] = "1"
    G["P-ONE"] = all(np.array_equal(H.base_prior("hmm", 3)[k], _base("hmm", 3)[k]) for k in _base("hmm", 3))
    rng, ok = np.random.default_rng(5), True
    for _ in range(20):
        vals = {v: {c: float(rng.normal()) for c in range(9)} for v in range(4)}
        for w in vals:
            for c in range(9):
                z = {v: dict(d) for v, d in vals.items()}
                z[w][c] += 100
                ok &= pick(z, w) == pick(vals, w)
    G["P-SELW"] = bool(ok)
    print(json.dumps(dict(mut=sorted(MUT), gates=G)))
    return all(G.values())


def close(a, b):
    return abs(a - b) <= 1e-9 * max(abs(a), abs(b), 1e-300)


def summ(raw, res, work, side, out):
    A = json.load(open(os.path.join(TB.OLD, "results/parts/fit.coauthor.n.json"), encoding="utf-8"))["fit"]["em"]
    B = json.load(open(os.path.join(res, "a1/parts/fit.coauthor.n.json"), encoding="utf-8"))["fit"]["em"]
    bad, n = [], [0]
    TB.leaves(A, B, bad, n)
    V = {a: json.load(open(os.path.join(raw, "a" + a, "unsmoothed_residual_writer_values.coauthor.n.json"))) for a in ALPHAS}
    old = json.load(open(os.path.join(HERE, "../../20261231-nonoverlap-tuned-baselines/results/summary.json"), encoding="utf-8"))["coauthor"]["cells"]
    W = L.load_column("coauthor", work, side, TB.SEED, "n")
    H_ = ml.DATASETS["coauthor"]["H"]
    elig = [i for i, u in enumerate(W) if len(u) >= H_ + 1]
    ws = [str(w) for w in V["1"]["panel"]]
    taus = sorted(ml.TAU_KEYS, key=ml.tau_val, reverse=True)
    S = dict(repro=dict(compared=n[0], bad=len(bad)), cells={}, reading={}, reading2={})
    gate = not bad
    for k in KS:
        em = {a: {w: V[a]["results"][w]["em"] for w in ws} for a in ALPHAS}
        r1 = {w: em["1"][w]["k"][k]["r1"][0] for w in ws}
        val, val2 = {}, {}
        for w in ws:
            U = W[elig[int(w)]]
            tr, te = DT.split(len(U), int(k), H_)
            ev = ml.Eval(ml.seqs_of([U[i] for i in te]), ml.pflags_of([U[i] for i in te]))
            sq = ml.seqs_of([U[i] for i in tr])
            val2[w] = {c: ev.ll_r1(*x)[0] for c, x in back2(sq).items()}
            val[w] = {m: {c: ev.ll_r1(*x)[0] for c, x in d.items()} for m, d in TB.models(sq).items()}
        fam = lambda ss, al: {w: {(s, a, t): em[a][w]["k"][k]["self"][s][t][0] for a in al for s, t in  # noqa: E731
                                  [c for c in ml.joint_cands() if c[0] in ss]} for w in ws}
        allss = [ml.sname(s) for s in ml.STRUCTS]

        def choose(d):
            z = {w: {c: x - r1[w] for c, x in d[w].items()} for w in ws}
            ch = {w: pick(z, w) for w in ws}
            return ch, {w: d[w][ch[w]] for w in ws}
        opp = {m: choose({w: val[w][m] for w in ws}) for m in ("chain_add", "chain_back", "freq")}
        opp["chain_shared"] = choose(fam(["ar1"], ALPHAS))
        me = {"hmm3": choose(fam(["hmm3"], ALPHAS)), "joint": choose(fam(allss, ALPHAS))}
        one = choose(fam(allss, ["1"]))[1]
        rng = np.random.default_rng(TB.SEED + 60 + int(k))
        st = lambda x, y: ml.delta_stats([x[w] - y[w] for w in ws], rng)  # noqa: E731
        for m in ("chain_add", "chain_back", "freq"):
            gate &= close(st(one, opp[m][1])["median"], old[k]["opponents"][m]["two_stage"]["median"])
        sh = {w: {a: em[a][w]["pool"]["hmm3"][0] for a in ALPHAS} for w in ws}
        shc = {w: pick(sh, w) for w in ws}
        shv = {w: sh[w][shc[w]] for w in ws}
        cnt = lambda ch: ml.count_vals(" ".join(c) if isinstance(c, tuple) else c for c in ch.values())  # noqa: E731
        cell = dict(writers=len(ws), shared_alpha=cnt(shc), chosen={a: cnt(c) for a, (c, _) in {**me, **opp}.items()},
                    diff={a: {m: st(me[a][1], opp[m][1]) for m in CHAINS + ("freq",)} for a in me},
                    hmm3_minus_fixed_chain=st(me["hmm3"][1], r1), hmm3_minus_shared=st(me["hmm3"][1], shv))
        b2 = choose(val2)
        gate &= all(val2[w][(c, "0.5")] == val[w]["chain_back"][c] for w in ws for c in TB.CS)
        cell["chosen"]["chain_back2"] = cnt(b2[0])
        for a in me:
            cell["diff"][a]["chain_back2"] = st(me[a][1], b2[1])
        S["cells"][k] = cell
        c = [cell["diff"]["hmm3"][m] for m in ("chain_add", "chain_back2", "chain_shared")]
        S["reading2"][k] = "R" if any(x["median"] <= 0 for x in c) else "S" if all(x["better_share"] >= 0.8 for x in c) else "M"
        c = [cell["diff"]["hmm3"][m] for m in CHAINS]
        S["reading"][k] = "R" if any(x["median"] <= 0 for x in c) else "S" if all(x["better_share"] >= 0.8 for x in c) else "M"
    S["gate_reproduces_previous"] = bool(gate)
    json.dump(S, open(out, "w", newline="\n"), indent=1)
    print("reading", S["reading"], "reading2", S["reading2"], "gate", gate, S["repro"])
    for k, c in S["cells"].items():
        print("k=" + k, "shared alpha", c["shared_alpha"])
        for a, x in c["chosen"].items():
            print("  chosen %-12s %s" % (a, x))
        rows = [("%s - %s" % (a, m), x) for a, d in c["diff"].items() for m, x in d.items()]
        for lab, x in rows + [("hmm3 - fixed chain", c["hmm3_minus_fixed_chain"]), ("hmm3 - shared", c["hmm3_minus_shared"])]:
            print("  %-22s %.4f (%.2f) [%.4f, %.4f]" % (lab, x["median"], x["better_share"], *x["ci"]))
    if not gate:
        sys.exit("前の計算を再現しない")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "selftest":
        MUT.update(sys.argv[2:])
        sys.exit(0 if selftest() else 1)
    if cmd == "fit":
        work, side, out, raw, jobs = sys.argv[2:]
        F.run("coauthor", "n", work, side, TB.SEED, out, raw, int(jobs), None)
    if cmd == "sum":
        summ(*sys.argv[2:])
