"""時間の見積もり（conditions U6: コードを書いた後、合成の 3 人で時間を測り直す）。合成のデータだけ。

使い方: python3 -I timing.py <seed> <jobs> <out.json>
UB の形の合成（1 課題・書き手 104 人・各 3 単位・1 単位 1,200 記号）で、
  (1) 全員の共通（4 構造 + ar3 の倍率 4 つ）を並べて当てはめる時間、
  (2) w を除く共通を 3 人分（構造と倍率の 8 組）当てはめる時間（1 つずつの平均を出す）、
  (3) 書き手 3 人の本計算の当てはめ（em_writer と、対称の当て直しの倍率 2 つ）の時間、
を測り、2 課題 × 104 人の本計算の見積もり（並べる数 jobs で割る）を出す。
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hmm2 as H  # noqa: E402
import ml  # noqa: E402

N_W, L = 104, 1200


def synth(seed):
    rng = np.random.default_rng([seed, 901])
    base = dict(kind="ar", pi=np.ones(2) / 2, A=np.array([[0.97, 0.03], [0.05, 0.95]]),
                H=rng.dirichlet(np.ones(H.NSYM), 2), C=np.stack([rng.dirichlet(np.full(H.NSYM, 0.3), H.NSYM) for _ in range(2)]))
    writers = []
    for _ in range(N_W):
        m = dict(base, C=np.stack([np.stack([rng.dirichlet(300 * r + 1e-3) for r in Ck]) for Ck in base["C"]]))
        m["C"] = np.clip(m["C"], 1e-12, None)
        m["C"] /= m["C"].sum(2, keepdims=True)
        writers.append([ml.unit_of(s, np.ones(len(s), dtype=bool), i) for i, s in enumerate(H.sample(m, [L] * 3, rng))])
    return writers


_WR = None


def _init(seed):
    global _WR
    _WR = synth(seed)


def tjob(fn, job):
    t0 = time.time()
    r = fn(dict(job, writers=_WR))
    return r, time.time() - t0


def t_full(job):
    return tjob(ml.fit_pool_full, job)


def t_excl(job):
    return tjob(ml.fit_pool_excl, job)


def t_writer(job):
    t0 = time.time()
    units = _WR[job["w"]]
    em, starts = ml.em_writer(units, ml.H_UB, ml.KS, job["pools"], np.random.default_rng([job["seed"] + 10, 0, job["w"]]),
                              keep_starts=True)
    t1 = time.time()
    ml.sym_writer(units, ml.H_UB, ml.KS, ["0.03", "0.1"], job["pools_a"], starts)
    return t1 - t0, time.time() - t1


def main():
    seed, jobs, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    combos = [(s, "1") for s in ml.STRUCTS] + [(ml.AR3, a) for a in ("0.03", "0.1", "0.3", "3")]
    T = {}
    with ProcessPoolExecutor(jobs, initializer=_init, initargs=(seed,)) as ex:
        t0 = time.time()
        full = list(ex.map(t_full, [dict(s=s, alpha=float(a), seed=seed) for s, a in combos]))
        T["full_wall_sec"] = time.time() - t0
        T["full_each_sec"] = {"%s@%s" % (ml.sname(s), a): r[1] for (s, a), r in zip(combos, full)}
        t0 = time.time()
        ej = [(w, i) for w in range(3) for i in range(len(combos))]
        exr = list(ex.map(t_excl, [dict(w=w, start=full[i][0][0], alpha=float(combos[i][1])) for w, i in ej], chunksize=1))
        T["excl_wall_sec"] = time.time() - t0
        T["excl_mean_sec"] = {"%s@%s" % (ml.sname(combos[i][0]), combos[i][1]):
                              float(np.mean([r[1] for (w, ii), r in zip(ej, exr) if ii == i])) for i in range(len(combos))}
        E = {(w, i): r[0] for (w, i), r in zip(ej, exr)}
        wj = [dict(w=w, seed=seed, pools={ml.sname(combos[i][0]): E[(w, i)][:2] for i in range(4)},
                   pools_a={combos[i][1]: E[(w, i)][:2] for i in range(4, len(combos))}) for w in range(3)]
        t0 = time.time()
        wr = list(ex.map(t_writer, wj))
        T["writers_wall_sec"] = time.time() - t0
        T["writer_em_sec"] = [r[0] for r in wr]
        T["writer_sym_2alphas_sec"] = [r[1] for r in wr]
    n_excl = 2 * N_W * len(combos)
    n_w = 2 * N_W
    est = dict(full=max(T["full_each_sec"].values()) * 2 * len(combos) / min(jobs, 2 * len(combos)),
               excl=sum(T["excl_mean_sec"].values()) * 2 * N_W / jobs,
               writers=(np.mean(T["writer_em_sec"]) + np.mean(T["writer_sym_2alphas_sec"])) * n_w / jobs)
    est["total_hours"] = sum(est.values()) / 3600
    T["estimate_sec"] = est
    T["shape"] = dict(writers_per_task=N_W, units=3, symbols_per_unit=L, tasks=2, excl_fits=n_excl, writer_jobs=n_w, jobs=jobs,
                      note="full は 16 本を並べた時の上限で見積もる（いちばん遅い 1 本 × 段の数）。sym は倍率 2 つを当て直す想定")
    json.dump(T, open(out, "w", newline="\n"), indent=1)
    print(json.dumps(est))


if __name__ == "__main__":
    main()
