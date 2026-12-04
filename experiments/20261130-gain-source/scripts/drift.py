"""セッションごとの違いを持つ合成の書き手（conditions D2 の I・P）。sens の synth.py の build を単位ごとに広げる。

単位 0 の D は sens の build と同じ流れ・同じ順で引く D_w。単位 u ≥ 1 は rng7 で新しい D を 1 つ引き（使わなくても引く）、
rng8 の一様乱数 v < ρ なら前の単位の D を持ち越す。ρ = 1 なら sens の build と母数・長さ・系列が一致する（P-STREAM）。
変異: 環境変数 GS_MUT（n4: ρ = 0.9 を 0.5 に／n5: 系列の一様乱数の流れを変える／n10: rng7 の引く順を単位を外側にする）。
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SENS = os.path.realpath(os.path.join(HERE, "../../20261110-per-person-sensitivity/scripts"))
if SENS not in sys.path:
    sys.path.append(SENS)
import synth as SY  # noqa: E402  （sens の pinned.py が tau-extend の ml・hmm2 を照らして読み込む）

MUT = set(m for m in os.environ.get("GS_MUT", "").split(",") if m)


def eff_rho(rho):
    return 0.5 if ("n4" in MUT and rho == 0.9) else rho


def build_drift(shape, K, rep_seed, lam, rho, m0, seed):
    """返り値: writers・単位ごとの母数（書き手ごとの list）・単位ごとの持ち越しの印・P・単位ごとの D の出どころと D。
    D の出どころ: ("w", i) は書き手 i の D_w、("r7", j) は rng7 の 0 始まりの j 番目に引いた D。"""
    sh = SY.SHAPES[shape]
    N = sh["P"] + sh["O"]
    rng1 = np.random.default_rng([seed + 1, K, sh["i"], rep_seed])
    rng4 = np.random.default_rng([seed + 4, K, sh["i"], rep_seed + (1000 if "n5" in MUT else 0)])
    rng7 = np.random.default_rng([seed + 1, K, sh["i"], rep_seed, 7])
    rng8 = np.random.default_rng([seed + 1, K, sh["i"], rep_seed, 8])
    r = eff_rho(rho)
    nus = [sh["Pu"] if i < sh["P"] else sh["Ou"] for i in range(N)]
    pre = None
    if "n10" in MUT:  # 変異 n10: 単位を外側・書き手を内側にして rng7 の D を先に引いておく
        pre, j = {}, 0
        for u in range(1, max(nus)):
            for i in range(N):
                if u < nus[i]:
                    pre[(i, u)] = (("r7", j), SY.draw_D(m0, rng7))
                    j += 1
    writers, models, kept, srcs, Ds = [], [], [], [], []
    j7 = 0
    for i in range(N):
        Dw = SY.draw_D(m0, rng1)                       # sens の build と同じ順（D_w → 長さ）
        nu = nus[i]
        lens = [rng1.integers(sh["L"][0], sh["L"][1] + 1, size=sh["nseq"]).tolist() for _ in range(nu)]
        D, src = Dw, ("w", i)
        units, ms, kp, ss, dd = [], [], [], [], []
        for u, ls in enumerate(lens):
            if u > 0:
                if pre is not None:
                    sn, Dn = pre[(i, u)]
                else:
                    sn, Dn = ("r7", j7), SY.draw_D(m0, rng7)
                    j7 += 1
                keep = rng8.random() < r
                if not keep:
                    D, src = Dn, sn
                kp.append(bool(keep))
            mu = SY.writer_model(m0, D, lam)
            smp = SY.Sampler(mu)
            seqs = [smp.seq(rng4.random((L, 2))) for L in ls]
            units.append(dict(seqs=seqs, pflag=[np.ones(len(s), dtype=bool) for s in seqs]))
            ms.append(mu)
            ss.append(src)
            dd.append(D)
        writers.append(units)
        models.append(ms)
        kept.append(kp)
        srcs.append(ss)
        Ds.append(dd)
    return writers, models, kept, sh["P"], srcs, Ds
