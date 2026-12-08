"""Apply pairs.txt to in-memory copies of the tree's files and check them.

Usage: uv run --no-project python check_pairs.py <tree> <pairs.txt> [outdir]
The tree is never written. With outdir, the patched copies go there.
"""
import difflib
import re
import sys
from pathlib import Path

tree = Path(sys.argv[1])
pairs = Path(sys.argv[2]).read_text(encoding="utf-8").splitlines()
outdir = Path(sys.argv[3]) if len(sys.argv) > 3 else None

blocks, i = [], 0
while i < len(pairs):
    if not pairs[i].startswith("=== FILE "):
        i += 1
        continue
    path = pairs[i][len("=== FILE "):].strip()
    assert pairs[i + 1] == "=== OLD", f"no OLD after line {i + 1}"
    j = pairs.index("=== NEW", i + 2)
    k = pairs.index("=== END", j + 1)
    blocks.append((path, pairs[i + 2:j], pairs[j + 1:k]))
    i = k + 1

report, ok = [], True
files = {}
for path, old, new in blocks:
    if path not in files:
        raw = (tree / path).read_bytes().decode("utf-8")
        crlf = "\r\n" in raw
        files[path] = {"crlf": crlf, "orig": raw.splitlines(),
                       "cur": raw.splitlines()}
    lines = files[path]["orig"]
    hits = [s for s in range(len(lines) - len(old) + 1)
            if lines[s:s + len(old)] == old]
    good = len(hits) == 1
    ok &= good
    where = f"line {hits[0] + 1}" if hits else "none"
    report.append(f"{'OK ' if good else 'BAD'} OLD occurs {len(hits)} time(s)"
                  f" in {path} at {where} ({len(old)} -> {len(new)} lines)")
    for n in new:
        if len(n) > 80:
            ok = False
            report.append(f"BAD new line {len(n)} cols: {n}")
    if path == "NEWS.md":
        text = " ".join(x.strip() for x in new)
        for sent in re.split(r"(?<=[.;:])\s+(?=[A-Z`(0-9])", text):
            nw = len(sent.split())
            if nw > 25:
                ok = False
                report.append(f"BAD sentence of {nw} words: {sent}")
    # Apply against the current state; blocks do not overlap.
    cur = files[path]["cur"]
    s = [t for t in range(len(cur) - len(old) + 1) if cur[t:t + len(old)] == old]
    if len(s) == 1:
        files[path]["cur"] = cur[:s[0]] + new + cur[s[0] + len(old):]

for path, f in files.items():
    sm = difflib.SequenceMatcher(a=f["orig"], b=f["cur"], autojunk=False)
    changed = []
    for tag, a0, a1, b0, b1 in sm.get_opcodes():
        if tag != "equal":
            changed += f["orig"][a0:a1] + f["cur"][b0:b1]
    if path.startswith("R/"):
        bad = [c for c in changed if not c.startswith("#'")]
        ok &= not bad
        report.append(f"{'OK ' if not bad else 'BAD'} {path}: {len(changed)}"
                      f" changed lines (old + new), {len(bad)} not roxygen")
    else:
        report.append(f"OK  {path}: {len(changed)} changed lines (old + new)"
                      f", CRLF kept: {f['crlf']}")
    long_new = [c for c in f["cur"] if c not in f["orig"] and len(c) > 80]
    ok &= not long_new
    if outdir:
        dst = outdir / path
        dst.parent.mkdir(parents=True, exist_ok=True)
        eol = "\r\n" if f["crlf"] else "\n"
        dst.write_bytes((eol.join(f["cur"]) + eol).encode("utf-8"))

maxlen = max(len(n) for _, _, new in blocks for n in new)
report.append(f"blocks {len(blocks)}, files {len(files)}, longest new line"
              f" {maxlen} cols")
report.append("RESULT " + ("PASS" if ok else "FAIL"))
print("\n".join(report))
