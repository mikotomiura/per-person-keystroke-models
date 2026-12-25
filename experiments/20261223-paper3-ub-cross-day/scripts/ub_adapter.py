"""UB keystroke dataset (Sun, Ceker and Upadhyaya, WIFS 2016): one file -> (t0, presses).

Written in the form of the public kit's adapters (kit/symbols/adapters/*.py); the rules are
conditions.md U1:
- Each line is "<key name> KeyDown|KeyUp <time ms>". Only KeyDown lines are key presses
  (auto-repeat KeyDowns included); KeyUp lines only end the held state of a modifier.
- Time = line time - time of the first line of the file (integer ms). t0 = first press.
  Presses keep the line order.
- Category by key name (constants.json names). D0-D9 and Oemcomma / OemPeriod change to
  punctuation while Shift is held. Any non-modifier key pressed while Ctrl, Alt (LMenu /
  RMenu) or Win is held is "other". A key name outside the table stops the run (ValueError).
No character or text is produced; only the category of each press is returned.
"""
import re

SHIFT = {"LShiftKey", "RShiftKey"}
CTRL_ALT_WIN = {"LControlKey", "RControlKey", "LMenu", "RMenu", "LWin", "RWin"}
MODIFIER = SHIFT | CTRL_ALT_WIN | {"Capital", "NumLock", "Scroll"}
FIXED = {
    "Space": "space", "Return": "enter", "Tab": "tab", "Back": "backspace", "Delete": "delete",
    "Decimal": "sentence_punctuation", "Escape": "escape",
    "Left": "navigation", "Right": "navigation", "Up": "navigation", "Down": "navigation",
    "Home": "navigation", "End": "navigation", "PageUp": "navigation", "Next": "navigation",
    "Apps": "other", "PrintScreen": "other", "Pause": "other", "Insert": "other", "Clear": "other",
    "LButton,": "other",
}
PUNCT = {"Oem1", "Oem5", "Oem6", "Oem7", "OemMinus", "OemOpenBrackets", "OemQuestion", "Oemplus", "Oemtilde",
         "Add", "Subtract", "Divide"}
SHIFT_PUNCT = {"Oemcomma", "OemPeriod"}  # sentence punctuation; punctuation (< >) with Shift
OTHER_PREFIX = ("Browser", "Media", "Volume")
LETTER = re.compile(r"^[A-Z]$")
DIGIT = re.compile(r"^D[0-9]$")
NUMPAD = re.compile(r"^NumPad[0-9]$")
FKEY = re.compile(r"^F[0-9]+$")
MUT = set()  # selftest mutations only. m-ub1: Shift is never treated as held. m-ub2: KeyUp lines are presses too.


def base_category(name, shift):
    """Category of a non-modifier key with no Ctrl / Alt / Win held. ValueError for names outside the table."""
    if LETTER.match(name):
        return "alphabetic"
    if DIGIT.match(name):
        return "punctuation" if shift else "numeric"
    if NUMPAD.match(name):
        return "numeric"
    if name in SHIFT_PUNCT:
        return "punctuation" if shift else "sentence_punctuation"
    if name in PUNCT:
        return "punctuation"
    if name in FIXED:
        return FIXED[name]
    if FKEY.match(name):
        return "function"
    if name.startswith(OTHER_PREFIX):
        return "other"
    raise ValueError("key name outside the table of conditions U1")


def parse_line(line):
    parts = line.rstrip("\r\n").split(" ")
    if len(parts) != 3 or parts[1] not in ("KeyDown", "KeyUp"):
        raise ValueError("malformed line")
    return parts[0], parts[1] == "KeyDown", int(parts[2])


def presses_from_lines(lines, stats=None):
    """lines: the text lines of one file. Returns (t0, [(t_ms, category), ...]).
    If stats is a dict, it receives counts only (not used by the rules): other_by_ctrl_alt_win (presses made "other"
    because Ctrl / Alt / Win was held), held_cawin_at_end and held_shift_at_end (a modifier still held at the end)."""
    held = set()
    n_cawin_other = 0
    first = None
    presses = []
    for line in lines:
        if not line.strip():
            continue
        name, down, t = parse_line(line)
        if first is None:
            first = t
        t -= first
        if not down:
            held.discard(name)
            if "m-ub2" not in MUT:
                continue
        if name in MODIFIER:
            cat = "modifier"
            if down:
                held.add(name)
        elif held & CTRL_ALT_WIN:
            base_category(name, False)  # still stop on a name outside the table
            cat = "other"
            n_cawin_other += 1
        else:
            cat = base_category(name, bool(held & SHIFT) and "m-ub1" not in MUT)
        presses.append((t, cat))
    if stats is not None:
        stats.update(other_by_ctrl_alt_win=n_cawin_other, held_cawin_at_end=bool(held & CTRL_ALT_WIN),
                     held_shift_at_end=bool(held & SHIFT))
    if len(presses) < 2:
        raise ValueError("fewer than two key presses")
    return presses[0][0], presses


def line_times(lines):
    """Raw times of all lines (for the time-reversal check of gate P-UB)."""
    return [parse_line(x)[2] for x in lines if x.strip()]


def read_lines(path):
    with open(path, encoding="utf-8") as f:
        return f.readlines()
