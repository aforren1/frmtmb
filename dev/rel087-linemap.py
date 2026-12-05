# The line map of brms's tests from one release to the next, and the
# re-keying of the port's assertion ids (`<topic>:<line>`) through it.
# Every id of the port is a line of brms's file, so a release that
# inserts a block above an assertion moves its id while its text stays
# the same; a verdict written for the old id then names nothing.
#
#   uv run --no-project python -I dev/rel087-linemap.py map OLD NEW OUT
#   uv run --no-project python -I dev/rel087-linemap.py remap MAP \
#     [--apply] [--mark-gone] FILE...
#
# map: OLD and NEW are two tests/testthat directories; OUT gets one row
# per line of a shared tests.*.R file that moved or whose text changed
# ("GONE"). An unchanged line is not listed.
# remap: counts, per file, the ids that move and the ids whose line is
# GONE (their assertion changed, so a verdict needs a person); --apply
# rewrites the moving ids in place, byte for byte otherwise, so CRLF
# files stay CRLF; --mark-gone also appends "(gone)" to a GONE id, so a
# copy kept for a diff cannot match the new assertion on that line.
# Apply it once per file: a second pass moves the ids again. A number
# written without its topic (a loop over lines in an R script) is not
# seen: those are listed by hand.
import difflib
import os
import re
import sys


def build_map(old_dir, new_dir, out):
    rows = []
    for f in sorted(os.listdir(old_dir)):
        if not (f.startswith("tests.") and f.endswith(".R")):
            continue
        nf = os.path.join(new_dir, f)
        if not os.path.exists(nf):
            continue
        with open(os.path.join(old_dir, f), encoding="utf-8") as fh:
            a = fh.read().splitlines()
        with open(nf, encoding="utf-8") as fh:
            b = fh.read().splitlines()
        same = {}
        sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
        for tag, i1, i2, j1, _ in sm.get_opcodes():
            if tag == "equal":
                for k in range(i2 - i1):
                    same[i1 + k + 1] = j1 + k + 1
        topic = f[len("tests."):-len(".R")]
        for i in range(1, len(a) + 1):
            if same.get(i) != i:
                rows.append((topic, i, same.get(i, "GONE")))
    with open(out, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("topic\told\tnew\n")
        for t, i, j in rows:
            fh.write(f"{t}\t{i}\t{j}\n")
    print(f"{len(rows)} lines moved or changed; map in {out}")


def read_map(path):
    m = {}
    with open(path, encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            t, i, j = line.rstrip("\n").split("\t")
            m[(t, int(i))] = j
    return m


def remap(path, files, apply, mark_gone=False):
    m = read_map(path)
    topics = sorted({t for t, _ in m}, key=len, reverse=True)
    pat = re.compile(rb"(?<![A-Za-z0-9_.-])(" +
                     b"|".join(re.escape(t.encode()) for t in topics) +
                     rb"):([0-9]+)(?![0-9])")
    for p in files:
        with open(p, "rb") as fh:
            data = fh.read()
        moved, gone = [], []

        def sub(mo):
            t, i = mo.group(1).decode(), int(mo.group(2))
            j = m.get((t, i))
            if j is None:
                return mo.group(0)
            if j == "GONE":
                gone.append(f"{t}:{i}")
                return mo.group(0) + (b"(gone)" if mark_gone else b"")
            moved.append(f"{t}:{i}->{j}")
            return mo.group(1) + b":" + j.encode()

        new = pat.sub(sub, data)
        print(f"{p}: {len(moved)} move, {len(gone)} GONE"
              + (f" ({' '.join(sorted(set(gone)))})" if gone else ""))
        if apply and new != data:
            with open(p, "wb") as fh:
                fh.write(new)


if __name__ == "__main__":
    if len(sys.argv) >= 5 and sys.argv[1] == "map":
        build_map(sys.argv[2], sys.argv[3], sys.argv[4])
    elif len(sys.argv) >= 4 and sys.argv[1] == "remap":
        args = sys.argv[3:]
        flags = {"--apply", "--mark-gone"}
        remap(sys.argv[2], [a for a in args if a not in flags],
              "--apply" in args, "--mark-gone" in args)
    else:
        sys.exit(__doc__ or "usage: see the comment at the top")
