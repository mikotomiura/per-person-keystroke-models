"""変分ベイズの EM（VB-HMM・MacKay 1997・Beal 2003 第 3 章）と、周辺尤度の下界 F（conditions.md D3）。

事前: 各行 θ_r ~ Dirichlet(a_r)、a = hmm2.make_prior(kind, K, τ, S̄) + 1（本人の MAP-EM が暗に置く事前分布）。
q(θ) の各行は Dirichlet(u_r)。θ̃_r = exp(ψ(u_r) − ψ(Σu_r)) で前向き・後ろ向き → 期待度数 n̄ と log Z̃。
F = log Z̃ − Σ_r KL(Dir(u_r) ‖ Dir(a_r))。u ← a + n̄。行は hmm2.normalize と同じ軸（π は全体・ほかは最後の軸）。
変異（MUT）: e2 KL の項を落とす・e3 θ̃ で ψ(Σu) を引かない（e1・e4 は eb.py）。
"""
import os
import sys

import numpy as np
from scipy.special import digamma, gammaln

TAU_EXT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "20261104-timeseries-tau-extend", "scripts")
sys.path.insert(0, os.path.abspath(TAU_EXT))
import hmm2 as H  # noqa: E402

TOL, MAX_ITER = 1e-7, 500
DEC_EPS = 1e-9
GRID = [0.0] + [10.0 ** (j / 4) for j in range(4, 29)]  # G = {0} ∪ {10^(j/4) : j = 4..28}（26 値）
MUT = set()


def prior_a(kind, K, tau, sbar):
    """Dirichlet の母数 a = 基 + τ · S̄ + 1。"""
    pr = H.make_prior(kind, K, tau, sbar)
    return {k: v + 1.0 for k, v in pr.items()}


def _axis_sum(key, x):
    return x.sum() if key == "pi" else x.sum(-1, keepdims=True)


def theta_tilde(kind, u):
    out = dict(kind=kind)
    for k, x in u.items():
        if "e3" in MUT:
            out[k] = np.exp(digamma(x))
        else:
            out[k] = np.exp(digamma(x) - digamma(_axis_sum(k, x)))
    return out


def kl_dir(u, a):
    """Σ_r KL(Dir(u_r) ‖ Dir(a_r))（全ての鍵・全ての行の和）。"""
    tot = 0.0
    for k in u:
        x, y = u[k], a[k]
        if k == "pi":
            x, y = x[None, :], y[None, :]
        sx, sy = x.sum(-1), y.sum(-1)
        tot += float((gammaln(sx) - gammaln(x).sum(-1) - gammaln(sy) + gammaln(y).sum(-1)
                      + ((x - y) * (digamma(x) - digamma(sx)[..., None])).sum(-1)).sum())
    return tot


def vb_from(kind, D, a, start):
    """1 つの開始点（正規化された母数）から。返り値: F（全体）・u・回数・収束したか・減った回の数。"""
    keys = H.keys_of(kind)
    S, _ = H.counts(start, D)
    u = {k: a[k] + S[k] for k in keys}
    prev, dec, conv, it = None, 0, False, 0
    F, uF = None, u
    for it in range(1, MAX_ITER + 1):
        S, logz = H.counts(theta_tilde(kind, u), D)
        F = logz - (0.0 if "e2" in MUT else kl_dir(u, a))
        uF = u
        o = F / D.nobs
        if prev is not None:
            if o < prev - DEC_EPS:
                dec += 1
            if abs(o - prev) < TOL:
                conv = True
                break
        prev = o
        u = {k: a[k] + S[k] for k in keys}
    return F, uF, it, conv, dec


def vb_fit(kind, D, a, starts):
    """開始点 [(名前, 母数)] から F の大きいものを採る。返り値: F・u・診断。"""
    res = [(name,) + vb_from(kind, D, a, m) for name, m in starts]
    best = max(res, key=lambda r: r[1])
    diag = dict(winner=best[0], nonconv=sum(not r[4] for r in res), decreases=sum(r[5] for r in res))
    return best[1], best[2], diag


def post_mean(kind, u):
    """E_q[θ]（変分の事後平均）を母数の dict に。"""
    return H.normalize(kind, u)


def exact_ar1(D, a):
    """ar1（K = 1）の正確な周辺尤度: 行ごとの log B(a + n) − log B(a) の和。度数は観測から直接。"""
    m = dict(kind="ar", pi=np.ones(1), A=np.ones((1, 1)), H=np.full((1, H.NSYM), 1.0 / H.NSYM),
             C=np.full((1, H.NSYM, H.NSYM), 1.0 / H.NSYM))
    S, _ = H.counts(m, D)  # K = 1 なので期待度数 = 観測の度数
    return _log_ratio(S, a)


def _log_ratio(S, a):
    tot = 0.0
    for k in S:
        n, y = S[k], a[k]
        if k == "pi":
            n, y = n[None, :], y[None, :]
        tot += float((gammaln(y.sum(-1)) - gammaln((y + n).sum(-1)) + (gammaln(y + n) - gammaln(y)).sum(-1)).sum())
    return tot


def exact_hmm_brute(seqs, K, a):
    """ふつうの HMM の正確な周辺尤度（全ての系列の状態の道を数え上げ・短い系列だけ）。"""
    import itertools
    L = [len(s) for s in seqs]
    terms = []
    for zs in itertools.product(range(K), repeat=sum(L)):
        S = dict(pi=np.zeros(K), A=np.zeros((K, K)), B=np.zeros((K, H.NSYM)))
        i = 0
        for s in seqs:
            z = zs[i:i + len(s)]
            i += len(s)
            S["pi"][z[0]] += 1
            for t in range(len(s)):
                if t > 0:
                    S["A"][z[t - 1], z[t]] += 1
                S["B"][z[t], s[t]] += 1
        terms.append(_log_ratio(S, a))
    terms = np.array(terms)
    mx = terms.max()
    return float(mx + np.log(np.exp(terms - mx).sum()))
