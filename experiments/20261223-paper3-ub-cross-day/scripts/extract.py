"""Extract the keystroke files of the writers that are not held out (conditions.md U1).

Usage: python3 -I extract.py <UB_keystroke_dataset.zip> <zip_sha256> <holdout.json> <out_dir>

Held-out writers' files and files other than the keystroke logs (PDFs, GenderInfo.txt) are not
extracted. Files are written as <out_dir>/<id><session><keyboard><task>.txt. stdout: counts only.
"""
import hashlib
import json
import os
import sys
import zipfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import holdout as HO  # noqa: E402


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    zpath, want, hold, out = sys.argv[1:5]
    if sha256_file(zpath) != want:
        raise SystemExit("zip SHA-256 differs from the conditions (U1, corrected by decision 42)")
    held = {u for v in json.load(open(hold)).values() for u in v}
    os.makedirs(out, exist_ok=True)
    n_out, n_skip = 0, 0
    with zipfile.ZipFile(zpath) as z:
        for name in z.namelist():
            m = HO.NAME.match(name)
            if not m:
                continue
            uid = m.group(3)
            if uid in held:
                n_skip += 1
                continue
            with z.open(name) as src, open(os.path.join(out, os.path.basename(name)), "wb") as dst:
                dst.write(src.read())
            n_out += 1
    print(json.dumps(dict(extracted=n_out, held_out_files_skipped=n_skip)))


if __name__ == "__main__":
    main()
