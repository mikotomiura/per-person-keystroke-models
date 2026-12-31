"""重ならない窓で相手を調整した比べ（conditions.md）。
  tuned.py selftest [selw|norm]
  tuned.py run <raw_dir> <fit_out_dir> <side_dir> <coauthor_work> <cs1_work> <out.json>
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OLD = os.path.realpath(os.path.join(HERE, "../../20261107-unsmoothed-residual-check"))
sys.path.insert(0, os.path.join(OLD, "scripts"))
from pinned import DT, H, ml  # noqa: E402
import load as L  # noqa: E402
import fit as F  # noqa: E402

SEED = 2026110401
BETAS = ["0.5", "0.01", "0.03", "0.1", "0.3", "1", "2", "5", "10"]
CS = ["1", "0.3", "3", "10", "30", "100", "300"]
MUT = set()
COL = os.environ.get("COL", "n")
DS = os.environ.get("DS", "coauthor,cs1").split(",")


def counts(seqs):
    h, T, f = np.zeros(H.NSYM), np.zeros((H.NSYM, H.NSYM)), np.zeros(H.NSYM)
    for s in seqs:
        s = np.asarray(s, dtype=np.int64)
        if len(s):
            h[s[0]] += 1
            np.add.at(T, (s[:-1], s[1:]), 1)
            np.add.at(f, s, 1)
    return h, T, f


def norm(X):
    return X / X.sum(-1, keepdims=True)


def models(seqs):
    h, T, f = counts(seqs)
    p, h5 = norm(f + 0.5), norm(h + 0.5)
    out = dict(chain_add={}, chain_back={}, freq={})
    for b in BETAS:
        x = float(b)
        out["chain_add"][b] = (norm(h + x), norm(T + x))
        q = norm(f + x)
        out["freq"][b] = (q, np.tile(q, (H.NSYM, 1)))
    for c in CS:
        x = float(c)
        B = T + x * p
        out["chain_back"][c] = (h5, B if "norm" in MUT else B / B.sum(1, keepdims=True))
    return out


def pick(vals, w):
    vs = [v for v in vals if v != w or "selw" in MUT]
    c = list(next(iter(vals.values())))
    return c[int(np.argmax([np.median([vals[v][x] for v in vs]) for x in c]))]


def gate_models(seqs):
    return all(abs(h.sum() - 1) < 1e-12 and np.allclose(T.sum(1), 1, atol=1e-12) for d in models(seqs).values() for h, T in d.values())


def selftest():
    rng = np.random.default_rng(5)
    seqs = [rng.integers(0, H.NSYM, 60) for _ in range(4)]
    vals = {v: {c: float(rng.normal()) for c in CS} for v in range(6)}
    ok = True
    for w in vals:
        for c in CS:
            z = {v: dict(d) for v, d in vals.items()}
            z[w][c] += 100
            ok &= pick(z, w) == pick(vals, w)
    G = {"P-ROW": bool(gate_models(seqs)), "P-SELW": bool(ok)}
    m = models(seqs)["chain_add"]["0.5"]
    _, h, T = H.r0_r1(seqs)
    G["P-R1"] = bool(np.allclose(m[0], h, atol=1e-15) and np.allclose(m[1], T, atol=1e-15))
    print(json.dumps(dict(mut=sorted(MUT), gates=G)))
    return all(G.values())


def leaves(a, b, bad, n):
    if isinstance(a, dict):
        if set(a) != set(b):
            bad.append("keys")
        for k in set(a) & set(b):
            leaves(a[k], b[k], bad, n)
    elif isinstance(a, list):
        for x, y in zip(a, b):
            leaves(x, y, bad, n)
    elif isinstance(a, (int, float)) and not isinstance(a, bool):
        n[0] += 1
        if b is None or abs(a - b) > 1e-9 * max(abs(a), abs(b), 1e-300):
            bad.append((a, b))


def run(raw, fitout, side, coa, cs1, out):
    S = {}
    for ds, work in [x for x in (("coauthor", coa), ("cs1", cs1)) if x[0] in DS]:
        A = json.load(open(os.path.join(OLD, "results/parts/fit.%s.%s.json" % (ds, COL)), encoding="utf-8"))["fit"]["em"]
        B = json.load(open(os.path.join(fitout, "parts/fit.%s.%s.json" % (ds, COL)), encoding="utf-8"))["fit"]["em"]
        bad, n = [], [0]
        leaves(A, B, bad, n)
        rep = dict(compared=n[0], bad=len(bad))
        V = json.load(open(os.path.join(raw, "unsmoothed_residual_writer_values.%s.%s.json" % (ds, COL))))
        res = V["results"]
        W = L.load_column(ds, work, os.path.join(side, "unsmoothed_residual_%s.json.gz" % ds), SEED, COL)
        H_ = ml.DATASETS[ds]["H"]
        elig = [i for i, u in enumerate(W) if len(u) >= H_ + 1]
        pn, nmin, ks = F.PANELS[ds]
        S[ds] = dict(repro=rep, cells={})
        for k in [x for x in ks if x > 1]:
            ws = [str(w) for w in V["panel"] if res[str(w)]["em"]["k"].get(str(k)) is not None]
            em = {w: res[w]["em"] for w in ws}
            val, r1bad, rows = {}, 0.0, True
            for w in ws:
                U = W[elig[int(w)]]
                tr, te = DT.split(len(U), k, H_)
                ev = ml.Eval(ml.seqs_of([U[i] for i in te]), ml.pflags_of([U[i] for i in te]))
                seqs = ml.seqs_of([U[i] for i in tr])
                rows &= gate_models(seqs)
                val[w] = {m: {c: ev.ll_r1(*x)[0] for c, x in d.items()} for m, d in models(seqs).items()}
                val[w]["chain_shared"] = {t: em[w]["k"][str(k)]["self"]["ar1"][t][0] for t in sorted(ml.TAU_KEYS, key=ml.tau_val, reverse=True)}
                r1bad = max(r1bad, abs(val[w]["chain_add"]["0.5"] - em[w]["k"][str(k)]["r1"][0]))
            if r1bad > 1e-12 or not rows:
                sys.exit("P-R1 / P-ROW が赤: %g" % r1bad)
            pk = V["picks"][str(k)]
            r1 = {w: em[w]["k"][str(k)]["r1"][0] for w in ws}
            me = {"hmm3": {w: em[w]["k"][str(k)]["self"]["hmm3"][pk["tau_other"]["hmm3"][w]][0] for w in ws},
                  "two_stage": {w: em[w]["k"][str(k)]["self"][pk["two_stage"][w][0]][pk["two_stage"][w][1]][0] for w in ws}}
            rng = np.random.default_rng(SEED + 40 + k)
            cell = dict(writers=len(ws), r1_max_abs=r1bad, opponents={})
            for m in ("chain_add", "chain_back", "chain_shared", "freq"):
                d = {w: {c: x - r1[w] for c, x in val[w][m].items()} for w in ws}
                ch = {w: pick(d, w) for w in ws}
                opp = {w: val[w][m][ch[w]] for w in ws}
                cell["opponents"][m] = dict(chosen=ml.count_vals(ch.values()), vs_fixed_chain=ml.delta_stats([opp[w] - r1[w] for w in ws], rng),
                                            **{a: ml.delta_stats([x[w] - opp[w] for w in ws], rng) for a, x in me.items()})
            S[ds]["cells"][str(k)] = cell
    def reading(ks, who):
        c = [S["coauthor"]["cells"][k]["opponents"][m][who] for k in ks for m in ("chain_add", "chain_back", "chain_shared")]
        return "R" if any(x["median"] <= 0 for x in c) else "S" if all(x["better_share"] >= 0.8 for x in c) else "M"

    S["reading"] = reading(("5", "15"), "hmm3")
    S["reading_two_stage"] = {k: reading((k,), "two_stage") for k in ("5", "15")}
    json.dump(S, open(out, "w", newline="\n"), indent=1)
    print("reading", S["reading"], S["reading_two_stage"])
    for ds in DS:
        print(ds, S[ds]["repro"])
        for k, cell in S[ds]["cells"].items():
            for m, o in cell["opponents"].items():
                print(" k=%s %-12s chosen %s" % (k, m, o["chosen"]))
                for a in ("vs_fixed_chain", "hmm3", "two_stage"):
                    print("     %-15s %.4f (%.2f) [%.4f, %.4f]" % (a, o[a]["median"], o[a]["better_share"], *o[a]["ci"]))
    if any(S[d]["repro"]["bad"] for d in DS):
        sys.exit("既存の集計と一致しない")


if __name__ == "__main__":
    if sys.argv[1] == "selftest":
        MUT.update(sys.argv[2:])
        sys.exit(0 if selftest() else 1)
    run(*sys.argv[2:])
