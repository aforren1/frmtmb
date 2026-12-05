#!/usr/bin/env bash
# Lane ordbeta: run the named test files of one package, one file per R
# process, one after another, and print each RESULT line.
# Usage: bash dev/ordbeta-runlist.sh <pkg> <outdir> <file> [<file> ...]
pkg="$1"; out="$2"; shift 2
WT=/c/Users/adf44/source/r/frmtmb-wt-ordbeta
mkdir -p "$WT/$out"
for f in "$@"; do
  b=$(basename "$f" .R)
  bash "$WT/dev/ordbeta-rs.sh" dev/ordbeta-runtest.R "$out/$b.txt" "$pkg" "$f"
  grep "^RESULT" "$WT/$out/$b.txt" || echo "NORESULT $pkg $b"
done
echo "RUNLIST DONE"
