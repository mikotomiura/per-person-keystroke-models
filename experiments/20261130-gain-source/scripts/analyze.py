"""集計（conditions D1・D3）・読み（D4）・英文（D5）・表。summary.json には集計だけを書く（実データの書き手ごとの値は書かない）。

使い方: python3 -I analyze.py summary <out_dir> <f_raw.json> [--run-id ID]   集計（HP Z2・実データの書き手ごとの値を読む）
        python3 -I analyze.py read <out_dir> [--run-id ID]                  読みと英文（summary.json だけ・texcount が要る）
S が止まった・F が止まったときは D5 の「門で止まったとき」の文で組み立てる。
変異（GS_MUT）: n6 N に g > 0 の複製を 1 本混ぜる・n11 D3 で ar3 の行を読む（fcore の n1・n8、rd の n7 も効く）。
"""
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import base  # noqa: E402
import fcore  # noqa: E402
import rd  # noqa: E402
import score  # noqa: E402
from base import AN, ml  # noqa: E402

MUT = set(m for m in os.environ.get("GS_MUT", "").split(",") if m)
KS = rd.KS
G_STAR = rd.G_STAR
EXPECTED_SHARE = {"N": {"5": None, "15": None}, "W": {"5": 1.0, "15": 1.0}, "P": {"5": 0.604, "15": 0.390}, "I": {"5": 0.0, "15": 0.0}}
B_BOOT = 2000
med = rd.median_ic


# ---------------------------------------------------------------- 複製の読み込み
def pins_rows():
    return {f: d for f, d in base.saved_pins().items()}


def load_saved(seeds_n):
    """N（g = 0・種 seeds_n）と W（g = 1e-2・3e-2）。返り値: {("N", 0.0, 種): R, ("W", g, 種): R}。"""
    out = {}
    for f, d in sorted(pins_rows().items()):
        p = os.path.join(base.NULL_REPS, f)
        if base.sha(p) != d["sha256"]:
            sys.exit("保存済みの複製 %s の SHA-256 が pins.json と違う" % f)
        if d["g"] == 0 and d["seed"] in seeds_n:
            if "n6" in MUT and d["seed"] == max(seeds_n):  # 変異 n6: N に g > 0 の複製を 1 本混ぜる
                p = os.path.join(base.NULL_REPS, "09.json")
            out[("N", 0.0, d["seed"])] = json.load(open(p, encoding="utf-8"))
        elif d["g"] > 0:
            out[("W", float(d["g"]), d["seed"])] = json.load(open(p, encoding="utf-8"))
    return out


def load_new(out_dir, plan):
    """P・I の複製（計画の全部）。欠け・seed・コード・m0・有限でない値があれば None と理由。"""
    R = {}
    for r in plan["rows"]:
        if r["no"] not in plan["kept"]:
            continue
        p = os.path.join(out_dir, "replicates", "%d.json" % r["no"])
        if not os.path.exists(p):
            return None, "複製 %d が無い" % r["no"]
        x = json.load(open(p, encoding="utf-8"))
        if x["rep"] != r or x.get("code_hash") != plan["code_hash"] or x.get("m0_sha256") != plan["m0_sha256"]:
            return None, "複製 %d の行・コード・m0 が計画と違う" % r["no"]
        vals = [v for w in x["writers"] for _, v in score.leaves(dict(pool=w["pool"], k=w["k"]))]
        if any(v is None or not math.isfinite(v) for v in vals):
            return None, "複製 %d に有限でない値" % r["no"]
        R[(r["c"], float(r["g"]), r["seed"])] = x
    return R, None


# ---------------------------------------------------------------- 1 複製の量
def g3null(R, k, struct="hmm3"):
    """書き手ごとの 本人(struct・τ 他人) − 共有(struct)。n11 は hmm3 の代わりに ar3 の行を読む。"""
    s = "ar3" if (struct == "hmm3" and "n11" in MUT) else struct
    W = R["writers"]
    ws = list(range(len(W)))
    vals = {v: {t: W[v]["k"][k]["self"][s][t] - W[v]["pool"][s] for t in ml.TAU_KEYS} for v in ws}
    ch = {w: fcore.select_tau(vals, w) for w in ws}
    return dict(g=[vals[w][ch[w]] for w in ws], tau=[ch[w] for w in ws],
                self=[W[w]["k"][k]["self"][s][ch[w]] for w in ws], pool=[W[w]["pool"][s] for w in ws])


def main_quantity(R, k):
    """第 2 の null の主の量（2 段〔他人〕の本人 − 同じ構造の共通・sens の analysis.cell）。"""
    if "g" not in R["writers"][0]:
        R = dict(R, writers=[dict(w, g=w["g_first_eval_unit"]) for w in R["writers"]])
    return AN.cell(R, k)["main"]["median"]


def null_check(saved, seeds_n):
    """P-NULL: N・W が条件どおり（g・種・植えた人数）で、主の量の数え直しが第 2 の null の summary と 1e-12 以内。"""
    S = json.load(open(base.NULL_SUMMARY, encoding="utf-8"))
    nset = sorted((R["rep"]["g"], R["rep"]["seed"], sum(R["planted"])) for key, R in saved.items() if key[0] == "N")
    wset = sorted((R["rep"]["g"], R["rep"]["seed"], sum(R["planted"])) for key, R in saved.items() if key[0] == "W")
    set_ok = nset == [(0.0, s, 0) for s in seeds_n] and wset == sorted((g, s, 17) for g in score.LEVELS for s in score.SEEDS)
    diffs = []
    for k in KS:
        ref = {c["no"]: c["median"] for c in S["cells"][k]["replicates"]}
        for R in saved.values():
            diffs.append(abs(main_quantity(R, k) - ref[R["rep"]["no"]]))
    return dict(passed=bool(set_ok and max(diffs) <= 1e-12), set_ok=bool(set_ok), max_abs_diff=float(max(diffs)))


def tau_counts(taus):
    r = dict(zero=0, inside=0, top_finite=0, inf=0)
    for t in taus:
        if t == ml.INF:
            r["inf"] += 1
        elif t == "0":
            r["zero"] += 1
        elif t == str(ml.TAUS_FIT[-1]):
            r["top_finite"] += 1
        else:
            r["inside"] += 1
    r["n"] = len(taus)
    return r


# ---------------------------------------------------------------- S の集計（D3）
def s_summary(reps, seeds, seeds_n, real_g3, real_rem):
    """reps: {(c, g, 種): R}。返り値: k ごとの集計と読みに使う U。"""
    out = {}
    for k in KS:
        cell = {}
        for key, R in reps.items():
            c, g, s = key
            G = g3null(R, k)
            A3 = g3null(R, k, "ar3")
            mq = main_quantity(R, k)
            W = R["writers"]
            real = [w["realized"] if "realized" in w else w["g"] for w in W]
            share = [w["shared_fraction"][k] for w in W] if "shared_fraction" in W[0] else \
                ([EXPECTED_SHARE[c][k]] * len(W) if c == "W" else None)
            cell[key] = dict(m=med(G["g"]), m_ar3=med(A3["g"]), g=G["g"], tau=G["tau"], self_med=med(G["self"]),
                             pool_med=med(G["pool"]), main=mq, realized=med(real), share=med(share) if share else None,
                             n_train=med([w["k"][k]["n_train"] for w in W]), better=float(np.mean(np.asarray(G["g"]) > 0)))
            if share is None:
                cell[key]["share"] = None
        K = {}

        def sel(c, g, ss):
            return [cell[(c, g, s)] for s in ss if (c, g, s) in cell]

        M = {}
        for c in ("N", "W", "P", "I"):
            for g in ([0.0] if c == "N" else score.LEVELS):
                cs = sel(c, g, seeds_n if c == "N" else seeds)
                if not cs:
                    continue
                ms = [x["m"] for x in cs]
                M[(c, g)] = med(ms)
                taus = [t for x in cs for t in x["tau"]]
                K["%s_%g" % (c, g)] = dict(
                    M=M[(c, g)], m_min=float(min(ms)), m_max=float(max(ms)), m=ms, n_reps=len(cs),
                    self_median=med([x["self_med"] for x in cs]), pool_median=med([x["pool_med"] for x in cs]),
                    chosen_tau=tau_counts(taus), better_share=float(np.mean([x["better"] for x in cs])),
                    realized_median=med([x["realized"] for x in cs]), g_star=g,
                    shared_fraction=dict(expected=EXPECTED_SHARE[c][k], actual=None if c == "N" else med([x["share"] for x in cs])),
                    nu=M[(c, g)] / real_g3[k], ratio_to_remainder=med([x["m"] / x["main"] for x in cs]) if all(x["main"] for x in cs) else None,
                    n_train=med([x["n_train"] for x in cs]))
        U = {}
        for g in score.LEVELS:
            for c in ("W", "P"):
                us = [(cell[(c, g, s)]["m"] - cell[("I", g, s)]["m"]) / g for s in seeds if (c, g, s) in cell and ("I", g, s) in cell]
                ua = [(cell[(c, g, s)]["m_ar3"] - cell[("I", g, s)]["m_ar3"]) / g for s in seeds
                      if (c, g, s) in cell and ("I", g, s) in cell]
                pw = []
                for s in seeds:
                    if (c, g, s) in cell and ("I", g, s) in cell:
                        a, b = cell[(c, g, s)]["g"], cell[("I", g, s)]["g"]
                        pw.append(med([x - y for x, y in zip(a, b)]))
                if not us:
                    continue
                Uc = med(us)
                stable, same, n = rd.seed_stable(us, Uc)
                taus = [t for s in seeds for t in cell[(c, g, s)]["tau"]]
                U["%s_%g" % (c, g)] = dict(
                    U=Uc, U_s=us, mean=float(np.mean(us)), word=rd.S_WORDS[rd.s_band(Uc)], band=rd.s_band(Uc),
                    seed_stable=bool(stable), same_band=same, n_seeds=n, top_end=bool(rd.top_end_mark(taus)),
                    U_ar3=med(ua), per_writer_diff=med(pw) / g,
                    medians_diff=(M[(c, g)] - M[("I", g)]) / g if ("I", g) in M else None,
                    A=(M[(c, g)] - M[("N", 0.0)]) / g if ("N", 0.0) in M else None)
            if ("I", g) in M and ("N", 0.0) in M:
                U["control_loss_%g" % g] = (M[("I", g)] - M[("N", 0.0)]) / g
            pw_ = [(cell[("P", g, s)]["m"] - cell[("W", g, s)]["m"]) / g for s in seeds if ("P", g, s) in cell and ("W", g, s) in cell]
            if pw_:
                U["P_minus_W_%g" % g] = med(pw_)
        out[k] = dict(cells=K, U=U, real_g3=real_g3[k], real_remainder=real_rem[k],
                      real_ratio_to_remainder=real_g3[k] / real_rem[k])
    for key in out["5"]["cells"]:
        if key in out["15"]["cells"]:
            out["15"]["cells"][key]["M_15_over_5"] = out["15"]["cells"][key]["M"] / out["5"]["cells"][key]["M"] \
                if out["5"]["cells"][key]["M"] else None
    return out


# ---------------------------------------------------------------- F の集計（D1）
def f_summary(raw, g3s, seed):
    ws = [int(w) for w in raw["panel"]]
    Wv = raw["writers"]
    rng = np.random.default_rng(seed + 4)
    out = {}
    for k in KS:
        gf_vals = {w: {t: Wv[str(w)]["F"]["k"][k]["GF"][t] for t in ml.TAU_KEYS} for w in ws}
        g3_vals = {w: Wv[str(w)]["G3"][k] for w in ws}
        z_vals = {w: {t: Wv[str(w)]["F"]["k"][k]["zero"][t] for t in ml.TAU_KEYS} for w in ws}
        chf = fcore.pick(gf_vals, ws)
        ch3 = fcore.pick(g3_vals, ws)
        chz = fcore.pick(z_vals, ws)
        GF = np.array([gf_vals[w][chf[w]] for w in ws])
        G3 = np.array([g3_vals[w][ch3[w]] for w in ws])
        mGF, mG3 = med(GF), med(G3)
        phi = mGF / mG3 if mG3 > 0 else None
        idx = rng.integers(0, len(ws), (B_BOOT, len(ws)))
        bg = np.array([med(GF[i]) for i in idx])
        b3 = np.array([med(G3[i]) for i in idx])
        bphi = bg[b3 > 0] / b3[b3 > 0]
        qs = np.quantile(GF, [0.25, 0.5, 0.75], method="inverted_cdf")
        out[k] = dict(
            n=len(ws), GF=mGF, G3=mG3, phi=phi, word=rd.F_WORDS[rd.f_band(phi if phi is not None else 0.0, mG3)],
            D=med(G3 - GF), n_pos=int((G3 > GF).sum()), GF_q25=float(qs[0]), GF_q75=float(qs[2]),
            GF_better_share=float(np.mean(GF > 0)), n_GF_ge_half_G3=int((GF >= G3 / 2).sum()),
            chosen_tau=ml.count_vals(chf.values()), GF_tau0=med([gf_vals[w]["0"] for w in ws]),
            unsolved=int(sum(not v for w in ws for v in Wv[str(w)]["F"]["k"][k]["solved"].values())),
            ci_GF=[float(np.quantile(bg, 0.025)), float(np.quantile(bg, 0.975))],
            ci_phi=[float(np.quantile(bphi, 0.025)), float(np.quantile(bphi, 0.975))] if len(bphi) else None,
            eval_marginal_diff=med([Wv[str(w)]["F"]["k"][k]["eval_marginal_diff"][chf[w]] for w in ws]),
            order_axis=dict(zero_order=med([z_vals[w][chz[w]] for w in ws]), hmm3=mG3, remainder_ar3=g3s[k]["remainder"]),
            g3_matches_summary=abs(mG3 - g3s[k]["median"]) <= 1e-12)
    return out


# ---------------------------------------------------------------- 読み・本文
def readings(S, F, n_s, f_ok, s_ok, count=rd.texcount):
    Fk = {k: dict(GF=F[k]["GF"], phi=F[k]["phi"] if F[k]["phi"] is not None else 0.0, D=F[k]["D"], n_pos=F[k]["n_pos"],
                  g3=F[k]["G3"]) for k in KS} if f_ok else None
    Sk = {c: {k: S[k]["U"]["%s_%g" % (c, G_STAR)]["U"] for k in KS} for c in ("W", "P")} if s_ok else None
    marks = s_ok and any(not S[k]["U"]["%s_%g" % (c, G_STAR)]["seed_stable"] or S[k]["U"]["%s_%g" % (c, G_STAR)]["top_end"]
                         for c in ("W", "P") for k in KS)
    T = rd.compose(Fk, Sk, n_s, marks, f_ok, s_ok, count)
    W = {}
    if f_ok:
        W["F"] = rd.combine(rd.F_WORDS[rd.f_band(Fk["5"]["phi"], Fk["5"]["g3"])], rd.F_WORDS[rd.f_band(Fk["15"]["phi"], Fk["15"]["g3"])])
    if s_ok:
        for c in ("W", "P"):
            W["S_" + c] = rd.combine(rd.S_WORDS[rd.s_band(Sk[c]["5"])], rd.S_WORDS[rd.s_band(Sk[c]["15"])])
        W["s16_marks"] = {"%s_k%s" % (c, k): dict(
            top_end=S[k]["U"]["%s_%g" % (c, G_STAR)]["top_end"],
            seed_stable=S[k]["U"]["%s_%g" % (c, G_STAR)]["seed_stable"],
            s16_phrase=("most writers were given the largest shrinkage" if S[k]["U"]["%s_%g" % (c, G_STAR)]["top_end"] else None),
            s16_seed_phrase=(None if S[k]["U"]["%s_%g" % (c, G_STAR)]["seed_stable"] else
                             "not stable across seeds, %d of %d in this band" % (S[k]["U"]["%s_%g" % (c, G_STAR)]["same_band"], n_s)))
            for c in ("W", "P") for k in KS}
    return dict(words=W, marks_sentence=bool(marks), text=T, f_ok=f_ok, s_ok=s_ok, n_seeds=n_s)


def fmt(x, f="%.3g"):
    return "—" if x is None else (f % x)


def tables(Sm):
    L = ["# 得の大きさを 2 つの見方で並べる計算の表（集計だけ・summary.json から作る）", ""]
    if Sm.get("F"):
        L += ["## F（傾けた共有 hmm3・実データ 17 人）", "", "| k | GF の中央値 | G3 の中央値 | φ | 語 | G3 − GF の中央値 | G3 > GF の人数 | 区間（GF・φ） |",
              "|---|---|---|---|---|---|---|---|"]
        for k in KS:
            f = Sm["F"][k]
            L.append("| %s | %s | %s | %s | %s | %s | %d | [%s, %s]・%s |" % (
                k, fmt(f["GF"]), fmt(f["G3"]), fmt(f["phi"]), f["word"], fmt(f["D"]), f["n_pos"], fmt(f["ci_GF"][0]), fmt(f["ci_GF"][1]),
                "—" if not f["ci_phi"] else "[%s, %s]" % (fmt(f["ci_phi"][0]), fmt(f["ci_phi"][1]))))
        L += ["", "次数の軸: | k | 0 次の本人 − 共有 | 本人 hmm3 の得 | 2 段の残り（ar3） |", "|---|---|---|---|"]
        for k in KS:
            o = Sm["F"][k]["order_axis"]
            L.append("| %s | %s | %s | %s |" % (k, fmt(o["zero_order"]), fmt(o["hmm3"]), fmt(o["remainder_ar3"])))
        L.append("")
    if Sm.get("S"):
        L += ["## S（合成・g* ごと・U = (m_c − m_I)/g* の種の中央値）", ""]
        for k in KS:
            s = Sm["S"][k]
            L += ["### k = %s" % k, "", "| 作り | U | 語 | 種の安定 | 上の端 | U(ar3) | 平均 | 書き手ごとの差 | (M_c − M_I)/g* | A_c |", "|---|---|---|---|---|---|---|---|---|---|"]
            for key, u in s["U"].items():
                if isinstance(u, dict):
                    L.append("| %s | %s | %s | %d/%d | %s | %s | %s | %s | %s | %s |" % (
                        key, fmt(u["U"]), u["word"], u["same_band"], u["n_seeds"], u["top_end"], fmt(u["U_ar3"]), fmt(u["mean"]),
                        fmt(u["per_writer_diff"]), fmt(u["medians_diff"]), fmt(u["A"])))
            L += ["", "| 作り | M | m の範囲 | 本人 hmm3 | 共有 hmm3 | τ（0・中・10^6・∞） | 共有の割合（期待・実際） | 実現した違い | ν | hmm3/残り |", "|---|---|---|---|---|---|---|---|---|---|"]
            for key, c in s["cells"].items():
                t = c["chosen_tau"]
                L.append("| %s | %s | [%s, %s] | %s | %s | %d・%d・%d・%d | %s・%s | %s | %s | %s |" % (
                    key, fmt(c["M"]), fmt(c["m_min"]), fmt(c["m_max"]), fmt(c["self_median"], "%.5g"), fmt(c["pool_median"], "%.5g"),
                    t["zero"], t["inside"], t["top_finite"], t["inf"], fmt(c["shared_fraction"]["expected"]),
                    fmt(c["shared_fraction"]["actual"]), fmt(c["realized_median"]), fmt(c["nu"]), fmt(c["ratio_to_remainder"])))
            L += ["", "| 補足の量 | 値 |", "|---|---|"]
            for key, u in s["U"].items():
                if not isinstance(u, dict):
                    L.append("| %s | %s |" % (key, fmt(u)))
            L.append("")
    L += ["## 門", "", "```", json.dumps(Sm["gates"], ensure_ascii=False, indent=1), "```", ""]
    return "\n".join(L) + "\n"


def run(out_dir, f_raw, run_id):
    base.check()
    g3s = fcore.read_g3_summary()
    real_g3 = {k: g3s[k]["median"] for k in KS}
    real_rem = {k: g3s[k]["remainder"] for k in KS}
    gates = {}
    # S
    s_ok, Ssum, n_s = False, None, None
    rw = os.path.join(out_dir, "repro_w.json")
    pl = os.path.join(out_dir, "plan.json")
    gates["P-REPRO-W"] = json.load(open(rw)) if os.path.exists(rw) else None
    if gates["P-REPRO-W"] and gates["P-REPRO-W"]["passed"] and os.path.exists(pl):
        plan = json.load(open(pl, encoding="utf-8"))
        if plan.get("code_hash") != base.code_hash():
            gates["S_load"] = "plan.json のコードのハッシュが今のコードと違う"
        elif plan.get("done"):
            new, why = load_new(out_dir, plan)
            if new is not None:
                seeds = plan["seeds"]
                n_s = len(seeds)
                seeds_n = list(range(15)) if n_s == 10 else list(range(5))
                saved = load_saved(seeds_n)
                gates["P-NULL"] = null_check(saved, seeds_n)
                if gates["P-NULL"]["passed"]:
                    reps = dict(new)
                    reps.update({k: v for k, v in saved.items() if k[0] == "N" or k[2] in seeds})
                    Ssum = s_summary(reps, seeds, seeds_n, real_g3, real_rem)
                    s_ok = True
                else:
                    why = "P-NULL が外れた"
            gates["S_load"] = why
        else:
            gates["S_load"] = "plan.json が終わっていない（%s）" % plan.get("failed")
    # F（S が終わるか止まった後に読む）
    f_ok, Fsum = False, None
    fs = os.path.join(out_dir, "f_status.json")
    gates["F"] = json.load(open(fs)) if os.path.exists(fs) else None
    if gates["F"] and gates["F"]["stopped"] is None:
        raw = json.load(open(f_raw, encoding="utf-8"))
        if base.sha(f_raw) != gates["F"]["raw_sha256"] or gates["F"].get("code_hash") != base.code_hash():
            sys.exit("F の書き手ごとの値の SHA-256 かコードのハッシュが f_status.json と違う")
        Fsum = f_summary(raw, g3s, base.SEED)
        f_ok = all(Fsum[k]["unsolved"] == 0 and Fsum[k]["g3_matches_summary"] for k in KS)
    Sm = dict(run_id=run_id, code_hash=base.code_hash(), gates=gates, real=dict(g3=real_g3, remainder=real_rem), S=Ssum, F=Fsum,
              n_seeds=n_s, f_ok=f_ok, s_ok=s_ok)
    base.write_json(Sm, os.path.join(out_dir, "summary.json"))
    with open(os.path.join(out_dir, "tables.md"), "w", newline="\n", encoding="utf-8") as f:
        f.write(tables(Sm))
    print("集計を書いた（S %s・F %s）" % ("済み" if s_ok else "止まった", "済み" if f_ok else "止まった"), flush=True)


def read(out_dir, run_id):
    """summary.json だけから読みと英文を組み立てる（texcount が要る。HP Z2 に無ければ Mac で回す）。"""
    Sm = json.load(open(os.path.join(out_dir, "summary.json"), encoding="utf-8"))
    if Sm.get("code_hash") != base.code_hash():
        sys.exit("summary.json のコードのハッシュが今のコードと違う")
    R = readings(Sm["S"], Sm["F"], Sm["n_seeds"] or 10, Sm["f_ok"], Sm["s_ok"])
    base.write_json(dict(run_id=run_id, summary_sha256=base.sha(os.path.join(out_dir, "summary.json")), **R),
                    os.path.join(out_dir, "readings.json"))
    print("読みを書いた: readings.json", flush=True)


if __name__ == "__main__":
    argv = sys.argv[1:]
    rid = None
    if "--run-id" in argv:
        i = argv.index("--run-id"); rid = argv[i + 1]; argv = argv[:i] + argv[i + 2:]
    if argv[0] == "summary":
        run(argv[1], argv[2], rid)
    elif argv[0] == "read":
        read(argv[1], rid)
    else:
        sys.exit("使い方: analyze.py summary <out_dir> <f_raw.json> | read <out_dir>")
