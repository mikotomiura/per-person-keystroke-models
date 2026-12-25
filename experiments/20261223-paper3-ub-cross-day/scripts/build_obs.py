"""Symbolize the UB files of the writers that are not held out, and run gate P-UB (conditions.md U1).

Usage:
  python3 -I build_obs.py <raw_dir> <holdout.json> <out_obs.pkl> <out_check.json> <jobs>

Input files are <raw_dir>/<id><session><keyboard><task>.txt (written by extract.py). A file of a
held-out writer is never opened; the run stops if one is present in the input listing.
Each file -> adapter (ub_adapter.py) -> the public kit's symbolizer.py, unchanged -> one symbol per
row. The press flag of a row at time t is whether a key press falls in [t - 31 s, t - 1 s).

Gate P-UB (machine-checked, all files): key names outside the table 0, time reversals 0, symbols
are integers 0..25, rows lie on the 1 s grid from t0 and strictly increase. Any failure stops
before the obs file is written. out_check.json carries counts only (no IDs, no symbols).
The obs pickle (outside the repo) maps (id, session, task) -> dict(group, keyboard, seq, pflag).
"""
import hashlib
import json
import os
import pickle
import re
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.realpath(os.path.join(HERE, "../../.."))
KIT = os.path.join(REPO, "papers", "per-person-learning", "kit", "symbols")
sys.path.insert(0, HERE)
sys.path.insert(0, KIT)
import symbolizer  # noqa: E402  (public kit, unchanged)
import ub_adapter as AD  # noqa: E402

FILE = re.compile(r"^(\d{3})([012])(\d)([01])\.txt$")
WIN_START, WIN_END = 31_000, 1_000
MUT = set()  # m-ub4: use every file, ignoring the roster (selftest mutation only)


def group_of(uid):
    return "baseline" if 1 <= int(uid) <= 75 else "rotation"


def select_files(names, roster):
    """names: file base names. Returns ([(name, uid, session, keyboard, task)], held-out names present)."""
    held = {u for v in roster.values() for u in v}
    keep, present = [], []
    for n in sorted(names):
        m = FILE.match(n)
        if not m:
            continue
        uid, s, kb, t = m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4))
        if uid in held and "m-ub4" not in MUT:
            present.append(n)
            continue
        keep.append((n, uid, s, kb, t))
    return keep, present


def press_flags(rt, keys):
    lo = np.searchsorted(keys, rt - WIN_START, side="left")
    hi = np.searchsorted(keys, rt - WIN_END, side="left")
    return hi > lo


def symbolize_lines(lines, consts):
    """One file -> (seq, pflag, check counts). Raises ValueError on a name outside the table."""
    lt = AD.line_times(lines)
    reversals = sum(1 for a, b in zip(lt, lt[1:]) if b < a)
    st = {}
    t0, presses = AD.presses_from_lines(lines, st)
    rows = symbolizer.symbolize(t0, presses, consts)
    rt = np.array([r[0] for r in rows], dtype=np.int64)
    sym = [r[3] for r in rows]
    sym_ok = all(type(s) is int and 0 <= s <= 25 for s in sym)
    grid_ok = bool(len(rt) == 0 or (((rt - t0) % 1000 == 0).all() and (np.diff(rt) > 0).all()))
    gaps = int((np.diff(rt) > 1000).sum()) if len(rt) > 1 else 0
    keys = np.array(sorted(t for t, _ in presses), dtype=np.int64)
    return (np.array(sym, dtype=np.int8), press_flags(rt, keys),
            dict(reversals=reversals, sym_ok=sym_ok, grid_ok=grid_ok, rows=len(rt), gaps_over_1s=gaps, presses=len(presses), **st))


def error_kind(e):
    """例外の文はファイルの中の語を含みうるので、決めた区分だけを返す（build_check.json は repo の中に書く）。"""
    s = str(e)
    if "outside the table" in s:
        return "key name outside the table"
    if "malformed" in s or "invalid literal" in s:
        return "malformed line"
    if "fewer than two" in s:
        return "fewer than two key presses"
    if "sorted" in s or "non-negative" in s:
        return "time order (symbolizer)"
    return "other ValueError"


def one(args):
    path, consts = args
    try:
        seq, pf, ck = symbolize_lines(AD.read_lines(path), consts)
    except ValueError as e:
        return None, None, dict(error=error_kind(e))
    return seq, pf, ck


def main():
    raw, hold, out_pkl, out_ck, jobs = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
    if os.path.realpath(out_pkl).startswith(REPO + os.sep):
        sys.exit("the obs file must be outside the repo")
    roster = json.load(open(hold))
    files, present = select_files(os.listdir(raw), roster)
    if present:
        sys.exit("held-out writers' files are in the input: %d files" % len(present))
    consts = symbolizer.load_constants()
    with ProcessPoolExecutor(jobs) as ex:
        res = list(ex.map(one, [(os.path.join(raw, f[0]), consts) for f in files], chunksize=4))
    errs = [r[2]["error"] for r in res if "error" in r[2]]
    cks = [r[2] for r in res if "error" not in r[2]]
    units = {(u, s, t) for _, u, s, _, t in files}
    writers = {u for _, u, _, _, _ in files}
    complete = all((u, s, t) in units for u in writers for s in range(3) for t in range(2))
    gate = dict(files=len(files), writers=len(writers), complete_3x2=bool(complete),
                writers_by_group={g: sum(1 for u in writers if group_of(u) == g) for g in ("baseline", "rotation")},
                unknown_or_malformed=len(errs), errors=sorted(set(errs)),
                time_reversals=int(sum(c["reversals"] for c in cks)),
                symbols_not_0_25=int(sum(not c["sym_ok"] for c in cks)),
                rows_off_grid=int(sum(not c["grid_ok"] for c in cks)),
                empty_units=int(sum(c["rows"] == 0 for c in cks)),
                rows_total=int(sum(c["rows"] for c in cks)),
                rows_per_unit_quartiles=[float(x) for x in np.quantile([c["rows"] for c in cks], [0.25, 0.5, 0.75],
                                                                       method="inverted_cdf")] if cks else None,
                units_with_gap_over_1s=int(sum(c["gaps_over_1s"] > 0 for c in cks)),
                presses_total=int(sum(c["presses"] for c in cks)),
                presses_other_by_ctrl_alt_win=int(sum(c["other_by_ctrl_alt_win"] for c in cks)),
                units_cawin_held_at_end=int(sum(c["held_cawin_at_end"] for c in cks)),
                units_shift_held_at_end=int(sum(c["held_shift_at_end"] for c in cks)))
    gate["passed"] = bool(complete and not errs and gate["time_reversals"] == 0 and gate["symbols_not_0_25"] == 0
                          and gate["rows_off_grid"] == 0 and gate["empty_units"] == 0)
    if gate["passed"]:
        obs = {(u, s, t): dict(group=group_of(u), keyboard=kb, seq=r[0], pflag=r[1])
               for (_, u, s, kb, t), r in zip(files, res)}
        blob = pickle.dumps(obs, protocol=4)
        with open(out_pkl, "wb") as f:
            f.write(blob)
        gate["obs_sha256"] = hashlib.sha256(blob).hexdigest()
    gate["holdout_sha256"] = hashlib.sha256(open(hold, "rb").read()).hexdigest()
    json.dump(gate, open(out_ck, "w", newline="\n"), indent=1)
    print(json.dumps({k: gate[k] for k in ("passed", "files", "writers", "rows_total")}))
    return 0 if gate["passed"] else 3


if __name__ == "__main__":
    sys.exit(main())
