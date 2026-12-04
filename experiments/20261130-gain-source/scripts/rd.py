"""読み（conditions D4）と本文の英文（D5）を機械で組み立てる。手で書き換えない。

語の表・区切り・固定の英文は凍結した第 6 版の逐語。変異 n7 は区切りの比べ ≥ を > にする（環境変数 GS_MUT）。
語数は texcount（-brief と同じ数え方の text の語数）で数える。
"""
import math
import os
import re
import shutil
import subprocess
import tempfile

import numpy as np

MUT = set(m for m in os.environ.get("GS_MUT", "").split(",") if m)
KS = ["5", "15"]
G_STAR = 3e-2
REAL_G3_TEXT = "0.188 / 0.165"   # 本文の固定の句（P-G3 で summary の値と照らす）
SEED_WORD = {10: "ten", 5: "five"}


def median_ic(xs):
    """この試験が新しく数える中央値（conditions D3: inverted_cdf・偶数では下の中央値）。"""
    return float(np.quantile(np.asarray(list(xs), dtype=float), 0.5, method="inverted_cdf"))


def ge(a, b):
    return a > b if "n7" in MUT else a >= b


# ---------------------------------------------------------------- D4 の語
S_WORDS = ["at least three times the planted size", "one to three times the planted size", "less than the planted size",
           "not above the non-persisting differences"]
F_WORDS = ["not comparable", "a gain at least as large as the per-person gain", "a gain at least half as large as the per-person gain",
           "a gain between a tenth and half as large as the per-person gain", "a gain less than a tenth as large as the per-person gain",
           "a zero median gain", "a median loss against the shared model"]


def s_band(u):
    """U の行（0 = U ≥ 3・1 = 1 ≤ U < 3・2 = 0 < U < 1・3 = U ≤ 0）。"""
    if ge(u, 3):
        return 0
    if ge(u, 1):
        return 1
    if u > 0:
        return 2
    return 3


def f_band(phi, g3_median):
    if g3_median <= 0:
        return 0
    if ge(phi, 1):
        return 1
    if ge(phi, 0.5):
        return 2
    if ge(phi, 0.1):
        return 3
    if phi > 0:
        return 4
    if phi == 0:
        return 5
    return 6


def combine(w5, w15):
    """2 つの k の合わせ方（D4）。"""
    return w5 if w5 == w15 else "%s at $k=5$ and %s at $k=15$" % (w5, w15)


def top_end_mark(taus):
    """上の端の印: そのセルの全複製の書き手のうち半分以上が τ = 10^6 か ∞ を選んだ。"""
    taus = list(taus)
    return sum(t in ("1000000", "inf") for t in taus) * 2 >= len(taus)


def seed_stable(us, u_med):
    """種の安定: U_{c,s} が U_c と同じ行に入る種の数が 8（5 種では 4）以上。返り値: (安定か, 同じ行の数, 種の数)。"""
    n = len(us)
    same = sum(s_band(u) == s_band(u_med) for u in us)
    need = 8 if n == 10 else (4 if n == 5 else None)
    if need is None:
        raise ValueError("種の数が 10 でも 5 でもない: %d" % n)
    return same >= need, same, n


# ---------------------------------------------------------------- 数の書式（D5）
def _neg(s):
    return "$-$" + s[1:] if s.startswith("-") else s


def fgain(x):
    """得と M: 3 桁の小数（負は $-$0.012）。絶対値 0.001 未満（0 を除く）は a×10^{-b}（2 桁）。"""
    if not math.isfinite(x):
        raise ValueError("有限でない値")
    if x == 0:
        x = 0.0                                   # -0.0 を "0.000" にする
    if x != 0 and abs(x) < 1e-3:
        e = int(math.floor(math.log10(abs(x))))
        a = round(abs(x) / 10 ** e, 1)
        if a >= 10:
            a, e = a / 10, e + 1
        return "$%s%.1f\\times10^{%d}$" % ("-" if x < 0 else "", a, e)
    return _neg("%.3f" % x)


def fratio(x):
    """比と倍率: 2 桁の小数（負は $-$）。"""
    if not math.isfinite(x):
        raise ValueError("有限でない値")
    return _neg("%.2f" % x)


def pair(f, a, b):
    return "%s / %s" % (f(a), f(b))


# ---------------------------------------------------------------- D5 の固定の英文
P2_HEAD = "We added two checks after seeing the results (post hoc); their conditions, reading rules and these sentences were committed before their computation (details in \\Sref{16}). They report sizes and do not test the reading of Section~\\ref{sec:res-chain}."
P2_FIRST = "First, we tilted the emissions of the shared \\hmmthree{}, without refitting, so that its symbol frequencies match the writer's training frequencies shrunk toward the shared model's ($\\tau$ chosen on other writers). Its gain over the same shared model is a cheap per-person baseline, not a part of the per-person gain; frequencies also differ through device, task, topic and time."
P2_SECOND = "Second, we built synthetic writers from the generator of the second null (Section~\\ref{sec:res-sens}) with differences of $3\\times10^{-2}$ nats per symbol that are stable for a writer, persist over about ten sessions, or change with every session. The last kind is not available to a per-person fit from earlier sessions and serves as the control; the paired comparison also includes losses it causes and the choice of shrinkage. About 0.60 / 0.39 of a persisting difference is shared with the evaluation sessions at $k=5$ / 15. This generator plants at most about 0.06 nats per symbol (median at full mixing), smooths about 2.4 times as strongly as the real panel and has no topics or devices, so synthetic gains are read relative to the planted size, not against the real gain."
P2_HEAD_ONE_STOPPED = ("We added two checks after seeing the results", "We added two checks, one of which stopped at its gate, after seeing the results")
BOTH_STOPPED = "Two checks of the same-structure gain were planned after seeing the results but stopped at their gates (\\Sref{16})."
F_STOPPED = "The frequency check stopped at its gate (\\Sref{16})."
S_STOPPED = "The synthetic check stopped at its gate (\\Sref{16})."
MARK_SENT = "Some of these words are not stable across seeds or rest on the largest shrinkage (\\Sref{16})."
F_PAREN = "(ratio of medians over the same 17 writers; per writer, the per-person gain minus the tilted one had a median of %s and was positive for %d and %d of 17 writers)"
S_PAREN = "(medians over %s seeds paired by generator and fitting)"
HEADING = "Two post hoc checks: a frequency tilt and synthetic writers"
LABEL = "sec:res-source"
P1_MOVE = dict(where="first paragraph of the new subsection (moved from Section 4.6)",
               first_sentence_old="Two earlier checks bear on why the same-structure comparison is weak.",
               first_sentence_new="An earlier check bears on the same-structure gain.",
               note="move the first two sentences of the first paragraph of Section 4.6; the third stays in 4.6")

CONTRIB_OLD = "since the per-person \\hmmthree{} itself loses to the own chain for every writer, the gain mostly measures how weak the same-structure shared model is"
CONTRIB_BASE = "since the per-person \\hmmthree{} itself loses to the own chain for every writer, the gain does not show that per-person modelling of sequence structure is needed"
CONTRIB_TAIL = "; two post hoc checks report its size %s but do not test this reading (Section~\\ref{sec:res-source})"
CONTRIB_BOTH = "against a frequency tilt and in synthetic writers"
CONTRIB_F_STOPPED = "in synthetic writers (a frequency check stopped at its gate)"
CONTRIB_S_STOPPED = "against a frequency tilt (a synthetic check stopped at its gate)"
DISC = ("most of the per-person gain that a same-structure comparison shows is a product of that comparison",
        "the per-person gain that a same-structure comparison shows is not evidence for per-person modelling of sequence structure")
SEC35 = [("fourteen later checks", "fifteen later checks"), ("Six changes", "Seven changes"), ("four additions", "five additions"),
         ("and the score without first symbols", ", the score without first symbols and the checks of Section~\\ref{sec:res-source}"),
         ("not counted among the six changes", "not counted among the seven changes (both places)")]
S8 = [("The fourteen later checks, counted as listed:", "The fifteen later checks, counted as listed:"),
      ("(end of the enumerate list)", "\\item Sizes of the same-structure gain: a frequency tilt and synthetic writers, two checks counted as one later check (S16)."),
      ("Six changes were made after seeing results:", "Seven changes were made after seeing results:"),
      ("(f) the score without first symbols was added last.", "(f) the score without first symbols was added last. (g) The checks of S16 were added after a review of the revised manuscript."),
      ("Changes (c) to (f) are marked post hoc", "Changes (c) to (g) are marked post hoc")]
LIMIT_LIST = ("the symmetric refit, its controls, the second null and the ratios to the smoothing effect came after seeing results",
              "the symmetric refit, its controls, the second null, the ratios to the smoothing effect and the checks of Section~\\ref{sec:res-source} came after seeing results")
CODE_AV = [("other than \\Sref{14} and \\Sref{15}", "other than \\Sref{14} to \\Sref{16}"),
           ("The code and aggregate values of \\Sref{14} and \\Sref{15}", "The code and aggregate values of \\Sref{14} to \\Sref{16}")]
SUPP_LIST = [("contains sections S1--S15:", "contains sections S1--S16:"),
             ("(before the final full stop of that list)", "; S16, two post hoc checks: a frequency tilt and synthetic writers"),
             ("S1--S15", "S1--S16")]  # main.tex の注の "S1--S15"
LIMIT_SYNTH = ("it has no variation between writers in record shape or topic and no drift between sessions; only transition differences were planted",
               "it has no variation between writers in record shape or topic and no drift between sessions; only transition differences were planted (the synthetic writers of Section~\\ref{sec:res-source} add differences between sessions)")
ABSTRACT_TWO = "Two further checks were also added after seeing results."
ABSTRACT_ONE = "A further check was also added after seeing results."
S16_TITLE = "Sizes of the same-structure gain: a frequency tilt and synthetic writers (post hoc)"
S16_MOVED = ["this is one tilt, not a fitted adaptation", "the per-person fit at τ = 0 starts from the shared model"]
WORD_MAX_P23, WORD_MAX_OTHER = 400, 70


# ---------------------------------------------------------------- 組み立て
def f_sentence(F, with_paren=True):
    """F: {k: dict(GF, phi, D, n_pos, g3)}（k は "5"・"15"）。"""
    gf = pair(fgain, F["5"]["GF"], F["15"]["GF"])
    if any(F[k]["g3"] <= 0 for k in KS):
        return ("The tilted shared model gained %s nats per symbol over the shared \\hmmthree{}; the ratio is not reported "
                "because the per-person gain was not positive." % gf)
    word = combine(F_WORDS[f_band(F["5"]["phi"], F["5"]["g3"])], F_WORDS[f_band(F["15"]["phi"], F["15"]["g3"])])
    paren = (" " + F_PAREN % (pair(fgain, F["5"]["D"], F["15"]["D"]), F["5"]["n_pos"], F["15"]["n_pos"])) if with_paren else ""
    return ("The tilted shared model gained %s nats per symbol over the shared \\hmmthree{}, %s times the per-person gain of %s%s: %s."
            % (gf, pair(fratio, F["5"]["phi"], F["15"]["phi"]), REAL_G3_TEXT, paren, word))


def s_sentence(S, n_s, with_paren=True):
    """S: {c: {k: U}}（c は "W"・"P"）。"""
    ww = combine(S_WORDS[s_band(S["W"]["5"])], S_WORDS[s_band(S["W"]["15"])])
    wp = combine(S_WORDS[s_band(S["P"]["5"])], S_WORDS[s_band(S["P"]["15"])])
    paren = (" " + S_PAREN % SEED_WORD[n_s]) if with_paren else ""
    return ("Against the control, the difference in the per-person \\hmmthree{} gain was %s times the planted size with stable "
            "differences between writers (%s) and %s with differences that persist over about ten sessions (%s), at a planted "
            "size of $3\\times10^{-2}$%s." % (pair(fratio, S["W"]["5"], S["W"]["15"]), ww, pair(fratio, S["P"]["5"], S["P"]["15"]),
                                              wp, paren))


def paragraphs(F, S, n_s, marks, f_ok=True, s_ok=True, move=()):
    """第 2・第 3 段落。move: S16 へ移す括弧（"F"・"S"）。"""
    if not f_ok and not s_ok:
        return dict(p2=BOTH_STOPPED, p3="")
    head = P2_HEAD
    if not (f_ok and s_ok):
        head = head.replace(*P2_HEAD_ONE_STOPPED)
    p2 = " ".join([head] + ([P2_FIRST] if f_ok else []) + ([P2_SECOND] if s_ok else []))
    p3 = []
    if not f_ok:
        p3.append(F_STOPPED)
    if not s_ok:
        p3.append(S_STOPPED)
    if f_ok:
        p3.append(f_sentence(F, with_paren="F" not in move))
    if s_ok:
        p3.append(s_sentence(S, n_s, with_paren="S" not in move))
        if marks:
            p3.append(MARK_SENT)
    return dict(p2=p2, p3=" ".join(p3))


def other_edits(f_ok=True, s_ok=True):
    """結果に依らず変える所（と門で止まったときの置き換え）。返り値: [dict(where, old, new)]。"""
    E = []
    if f_ok and s_ok:
        tail = CONTRIB_TAIL % CONTRIB_BOTH
    elif s_ok:
        tail = CONTRIB_TAIL % CONTRIB_F_STOPPED
    elif f_ok:
        tail = CONTRIB_TAIL % CONTRIB_S_STOPPED
    else:
        tail = ""
    E.append(dict(where="contribution (1)", old=CONTRIB_OLD, new=CONTRIB_BASE + tail))
    E.append(dict(where="discussion, first sentence", old=DISC[0], new=DISC[1]))
    counted = f_ok or s_ok
    if counted:
        E += [dict(where="Section 3.5 paragraph 'The study consists of four analyses'", old=o, new=n) for o, n in SEC35]
        E += [dict(where="supplement S8", old=o, new=n) for o, n in S8]
        E.append(dict(where="limitations, post hoc list", old=LIMIT_LIST[0], new=LIMIT_LIST[1]))
        E += [dict(where="Code availability", old=o, new=n) for o, n in CODE_AV]
        E += [dict(where="list of supplement sections (main.tex)", old=o, new=n) for o, n in SUPP_LIST]
    if s_ok:
        E.append(dict(where="limitations, synthetic item", old=LIMIT_SYNTH[0], new=LIMIT_SYNTH[1]))
    if counted:
        E.append(dict(where="abstract, right after the fixed post hoc list sentence", old=None,
                      new=ABSTRACT_TWO if (f_ok and s_ok) else ABSTRACT_ONE))
    return E


# ---------------------------------------------------------------- 語数（texcount）
def texcount(text):
    """texcount -brief の text の語数（最初の数）。"""
    exe = shutil.which("texcount")
    if exe is None:
        raise RuntimeError("texcount が無い（Mac の MacTeX で数える）")
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "x.tex")
        with open(p, "w", encoding="utf-8") as f:
            f.write(text + "\n")
        out = subprocess.run([exe, "-brief", p], capture_output=True, text=True, check=True).stdout
    m = re.match(r"\s*(\d+)\+(\d+)\+(\d+)", out)
    if not m:
        raise RuntimeError("texcount の出力を読めない: %r" % out)
    return int(m.group(1))


def other_increment(edits, count=texcount):
    """その他の本文の増分（S8 と Code availability は分量の外・D5 の長さ）。"""
    inc = {}
    for e in edits:
        w = e["where"]
        if w.startswith("supplement S8") or w.startswith("Code availability"):
            continue
        old = e["old"] if (e["old"] and not e["old"].startswith("(")) else ""
        new = e["new"].replace(" (both places)", "")
        d = count(new) - (count(old) if old else 0)
        if e["old"] == "not counted among the six changes":
            d *= 2
        inc[w] = inc.get(w, 0) + d
    return inc


def compose(F, S, n_s, marks, f_ok=True, s_ok=True, count=texcount):
    """本文の英文を組み立て、語数の規則（D5 の長さ）を当てる。返り値: 段落・移した括弧・語数・その他の編集。"""
    moved = []
    P = paragraphs(F, S, n_s, marks, f_ok, s_ok)
    n23 = count(P["p2"]) + (count(P["p3"]) if P["p3"] else 0)
    for key in ("F", "S"):
        if n23 <= WORD_MAX_P23:
            break
        if (key == "F" and not f_ok) or (key == "S" and not s_ok):
            continue
        moved.append(key)
        P = paragraphs(F, S, n_s, marks, f_ok, s_ok, move=moved)
        n23 = count(P["p2"]) + (count(P["p3"]) if P["p3"] else 0)
    E = other_edits(f_ok, s_ok)
    inc = other_increment(E, count)
    out = dict(heading=HEADING, label=LABEL, p1=P1_MOVE, p2=P["p2"], p3=P["p3"], moved_to_s16=moved,
               words=dict(p2=count(P["p2"]), p3=count(P["p3"]) if P["p3"] else 0, p23=n23, other=inc,
                          other_total=int(sum(inc.values()))),
               within=dict(p23=n23 <= WORD_MAX_P23, other=int(sum(inc.values())) <= WORD_MAX_OTHER),
               other_edits=E, s16_title=S16_TITLE, s16_moved_phrases=S16_MOVED)
    return out
