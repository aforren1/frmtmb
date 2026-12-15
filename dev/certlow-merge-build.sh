#!/usr/bin/env bash
# Rebuild the scratch merge dev/certlow-merge-pkg from the current trees of
# certlow (this worktree), runoff and olre: certlow's package files, then
# each other lane's changed package files merged in by a three-way merge
# against the base a7d3a6d2 (git merge-file on plain files; no repository
# state is touched). Line endings are made LF first, so that a CRLF
# checkout does not conflict on every line. Prints each merged file and its
# conflict count; conflicts are left marked for a hand resolution.
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-certlow
M=$WT/dev/certlow-merge-pkg
BASE=a7d3a6d2
rm -rf "$M"; mkdir -p "$M"
cd "$WT"
for x in DESCRIPTION NAMESPACE NEWS.md R data inst man tests; do cp -r "$x" "$M/"; done
lf() { tr -d '\r' < "$1" > "$2"; }
for L in runoff olre; do
  T=C:/Users/adf44/source/r/frmtmb-wt-$L
  GIT_OPTIONAL_LOCKS=0 git -C "$T" status --short --untracked-files=no |
    awk '$1 == "M" {print $2}' | grep -v '^dev/\|^extensions/' |
    while read -r f; do
      b=$(mktemp); o=$(mktemp); t=$(mktemp)
      GIT_OPTIONAL_LOCKS=0 git -C "$T" show "$BASE:$f" | tr -d '\r' > "$b"
      lf "$M/$f" "$o"; lf "$T/$f" "$t"
      git merge-file -L certlow+ -L base -L "$L" "$o" "$b" "$t"
      n=$?
      cp "$o" "$M/$f"
      echo "MERGE $L $f conflicts=$n"
      rm -f "$b" "$o" "$t"
    done
done
echo MERGE-BUILD-DONE
