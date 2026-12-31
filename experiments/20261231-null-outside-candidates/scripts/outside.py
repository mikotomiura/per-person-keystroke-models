"""候補の外の型（5 状態）の合成の書き手・差 0（conditions.md）。使い方: outside.py run|report <out> [jobs]"""
import hashlib, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.realpath(os.path.join(HERE, "../../20261231-matched-smoothing-null/scripts")))
import matched as M  # noqa: E402

PREV = os.path.realpath(os.path.join(HERE, "../../20261231-matched-smoothing-null/results/summary.json"))


def h(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def run(out, jobs):
    m0 = M.SY.make_m0(5, M.SEED)
    assert len(m0["pi"]) == 5
    b = M.SY.build
    M.SY.build = lambda shape, K, *a: b(shape, 5, *a)  # 乱数の番号も候補の外の作りと同じ 5 にする
    code = [h(os.path.abspath(__file__)), M.code_hash()]
    os.makedirs(os.path.join(out, "replicates"), exist_ok=True)
    for s in range(15):
        p = os.path.join(out, "replicates", "%02d.json" % s)
        if os.path.exists(p):
            if json.load(open(p))["code"] != code:
                sys.exit("複製 %02d のコードが今回と違う" % s)
            continue
        R = M.run_rep(dict(no=100 + s, gen="G5", g=0.0, seed=s), m0, 0.0, jobs)
        R["code"] = code
        json.dump(R, open(p + ".tmp", "w", newline="\n"))
        os.replace(p + ".tmp", p)
        print("種 %d: %.0f 秒" % (s, R["seconds"]), flush=True)


def report(out):
    R = [json.load(open(os.path.join(out, "replicates", "%02d.json" % s))) for s in range(15)]
    P = json.load(open(PREV))["cells"]
    S = dict(cells={}, smoothing=[float(np.median(r["smoothing"])) for r in R], seconds=sum(r["seconds"] for r in R))
    for k in ("5", "15"):
        v = [r["k"][k]["median"] for r in R]
        S["cells"][k] = dict(median=v, share=[r["k"][k]["share"] for r in R], min=min(v), mid=float(np.median(v)), max=max(v),
                             real=M.REAL[k][0], at_or_above_real=sum(x >= M.REAL[k][0] for x in v),
                             detected_by_G1=sum(M.detected(r["k"][k]["median"], r["k"][k]["share"], P["G1 k=" + k]["U"]) for r in R),
                             detected_by_G2=sum(M.detected(r["k"][k]["median"], r["k"][k]["share"], P["G2 k=" + k]["U"]) for r in R))
    S["reading"] = "O1" if all(c["at_or_above_real"] == 0 for c in S["cells"].values()) else "O2"
    json.dump(S, open(os.path.join(out, "summary.json"), "w", newline="\n"), indent=1)
    print(json.dumps(S, indent=1))


if __name__ == "__main__":
    run(sys.argv[2], int(sys.argv[3])) if sys.argv[1] == "run" else report(sys.argv[2])
