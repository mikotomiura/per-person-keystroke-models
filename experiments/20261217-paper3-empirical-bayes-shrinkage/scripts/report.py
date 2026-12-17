"""summary.json → tables.md（集計値だけ）。"""
import json
import sys


def fmt(x):
    if x is None:
        return "—"
    if isinstance(x, float):
        return "%+.2e" % x if abs(x) < 1e-2 else "%+.3f" % x
    return str(x)


def cell(st):
    if st is None:
        return "—"
    if st.get("suppressed"):
        return "n=%d（伏せ）" % st["n"]
    ci = st.get("ci")
    return "%s (%.2f) [%s, %s]" % (fmt(st["median"]), st["better_share"], fmt(ci[0]) if ci else "—", fmt(ci[1]) if ci else "—")


def main(src, dst):
    S = json.load(open(src, encoding="utf-8"))
    L = ["# 経験ベイズの行（15-session パネル・集計値だけ）", "",
         "run_id: %s。値は書き手ごとの差の中央値（良い側の割合）[中央値の 95%% 区間]、nats/記号。" % S.get("run_id"), ""]
    for k, C in S["cells"].items():
        L += ["## k = %s" % k, "",
              "τ̂（主・17 人の和）: " + ", ".join("%s %g" % (n, t) for n, t in C["tau_hat"].items())
              + "。s* = %s。R_EB = %s。読み: %s" % (C["struct_hat"], fmt(C["R_EB"]), json.dumps(C["reading"])), "",
              "τ̂（副・w を除く）: " + json.dumps(C["tau_hat_excl"], ensure_ascii=False)
              + "。s*（副）: " + json.dumps(C["struct_hat_excl"], ensure_ascii=False), "",
              "| 行 | 変種 | 本人 − 同じ構造の共通 | 本人 − r1 |", "|---|---|---|---|"]
        for row, R in C["rows"].items():
            for var in ("main", "vbmean", "excl", "top"):
                L.append("| %s | %s | %s | %s |" % (row, var, cell(R[var]["minus_pool_same"]), cell(R[var]["minus_r1"])))
            L.append("| %s | 主 − 選んだ行 | %s | |" % (row, cell(R["main_minus_chosen"])))
        L += ["", "| 並べる行（τ 他人・当て直し） | 選ばれた | 本人 − 同じ構造の共通 | 本人 − r1 |", "|---|---|---|---|"]
        for key, R in C["chosen_rows"].items():
            L.append("| %s | %s | %s | %s |" % (key, json.dumps(R["chosen"], ensure_ascii=False), cell(R["minus_pool_same"]),
                                                cell(R["minus_r1"])))
        L += ["", "変分の診断（予測）: %s" % json.dumps(C["pred_diag"]), ""]
    L += ["変分の診断（下界）: %s" % json.dumps(S["f_diag"]), "", "4 つ組: %s" % json.dumps(S["four_tuple"], ensure_ascii=False), ""]
    open(dst, "w", encoding="utf-8", newline="\n").write("\n".join(L))


if __name__ == "__main__":
    main(*sys.argv[1:3])
