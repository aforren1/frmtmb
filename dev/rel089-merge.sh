#!/usr/bin/env bash
# Merge the five lane trees of round R1 into the release
# tree, file by file, three-way: base = the file at bb39de74 (every lane's
# HEAD and the release tree's), current = the release tree, other = the
# lane's file. It writes only inside the release tree and reads the
# lanes. Adapted from dev/rel088-merge.sh.
#
#   bash dev/rel089-merge.sh <lane> [<lane> ...]
#
# Lanes are merged in the order given, each once (a lane already merged is
# refused through dev/rel089-log/merge/done-<lane>). A lane's paths come
# from dev/rel089-list.sh, which compares against HEAD's tree, never the
# index.
# Skipped: machine output that dev/.gitignore lets through (reviewers'
# output folders, *.progress, *.done) and reviewers' copies of base files
# (dev/reviews/*-rv-base/ and dev/reviews/*-rv-base-*), the lanes' corpus
# copies and base-test copies (dev/<lane>-corpus/, dev/flat-basetests/),
# nestq's copies of base files (dev/nestq-orig/), and cert's stub
# R/cert-flat.R: lane flat's file is taken whole.
# Text is merged LF-normalized and written back with the line endings the
# release checkout has for that file. NEWS.md and dev/test-backlog.md are
# merged with --union and rebuilt after. Generated files (man/, NAMESPACE,
# codemeta.json) keep the release copy on a conflict: roxygen and codemetar
# write them again after the merge.
set -euo pipefail
export GIT_OPTIONAL_LOCKS=0
R=/c/Users/adf44/source/r
REL=$R/frmtmb-wt-rel089
BASE=bb39de74
RELBASE=bb39de74
OUT=$REL/dev/rel089-log/merge
SKIP='^(dev/(review-[^/]*-out[^/]*/|[^/]*-equiv-out[^/]*/|review-[^/]*-merge/|[^/]*\.progress$|[^/]*\.done$|reviews/[^/]*-rv-base/|reviews/[^/]*-rv-base-[^/]*$|[a-z0-9]+-corpus/|flat-basetests/|nestq-orig/|[a-z0-9]+-out/)|\.github/scripts/__pycache__/)'
GEN='^(man/|extensions/[^/]*/man/|NAMESPACE$|extensions/[^/]*/NAMESPACE$|codemeta[.]json$)'
UNION='^(NEWS\.md|extensions/[^/]*/NEWS\.md|dev/test-backlog\.md|dev/upstream-bugs\.md)$'
[ "$(git -C "$REL" rev-parse --short=8 HEAD)" = "$RELBASE" ] || { echo "release tree not on $RELBASE"; exit 1; }
mkdir -p "$OUT/tmp"
touch "$OUT/conflicts.txt" "$OUT/taken.txt" "$OUT/skipped.txt"
lf() { tr -d '\r' < "$1"; }
# a last line with no newline keeps none (and gets no lone CR)
crlf() { sed 's/$/\r/' | perl -0pe 's/\r\z//'; }
is_text() {  # text as git sees it (binary files are -text)
  local a
  a=$(cd "$REL" && git ls-files --eol -- "$1" | awk '{print $1}')
  [ -z "$a" ] || [ "$a" = "i/lf" ] || [ "$a" = "i/none" ]
}
for l in "$@"; do
  T=$R/frmtmb-wt-$l
  [ -d "$T" ] || { echo "no tree $T"; exit 1; }
  [ ! -e "$OUT/done-$l" ] || { echo "$l already merged"; exit 1; }
  [ "$(git -C "$T" rev-parse --short=8 HEAD)" = "$BASE" ] || { echo "$l not on $BASE"; exit 1; }
  bash "$REL/dev/rel089-list.sh" "$T" > "$OUT/tmp/list-$l"
  n=0; c=0
  while IFS= read -r line; do
    [ -n "$line" ] || continue
    st=${line:0:2}; p=${line:3}
    if [ "$l" = cert ] && [ "$p" = R/cert-flat.R ]; then echo "$l $p (stub; flat's file kept)" >> "$OUT/skipped.txt"; continue; fi
    if [[ "$p" =~ $SKIP ]]; then echo "$l $p" >> "$OUT/skipped.txt"; continue; fi
    case "$st" in
      "??")
        if [ -e "$REL/$p" ]; then
          cmp -s "$T/$p" "$REL/$p" ||
            { echo "$l ADDED-DIFFERS $p" | tee -a "$OUT/conflicts.txt"; c=$((c+1)); }
        else
          mkdir -p "$(dirname "$REL/$p")"; cp -p "$T/$p" "$REL/$p"
        fi ;;
      " M")
        if ! is_text "$p"; then
          if cmp -s <(git -C "$REL" show "$BASE:$p") "$REL/$p"; then cp -p "$T/$p" "$REL/$p"
          else echo "$l BINARY-BOTH $p" | tee -a "$OUT/conflicts.txt"; c=$((c+1)); fi
          echo "$l $st $p" >> "$OUT/taken.txt"; n=$((n+1)); continue
        fi
        b=$OUT/tmp/base; o=$OUT/tmp/ours; t=$OUT/tmp/theirs
        git -C "$REL" show "$BASE:$p" | tr -d '\r' > "$b"
        if [ "$(tr -dc '\r' < "$REL/$p" | head -c 1 | wc -c)" -gt 0 ]; then eol=crlf; else eol=lf; fi
        lf "$REL/$p" > "$o"; lf "$T/$p" > "$t"
        cp "$o" "$OUT/tmp/m"
        if [[ "$p" =~ $UNION ]]; then
          git merge-file --union -L rel -L base -L "$l" "$OUT/tmp/m" "$b" "$t"; rc=0
        else
          set +e; git merge-file -L rel -L base -L "$l" "$OUT/tmp/m" "$b" "$t"; rc=$?; set -e
          [ "$rc" -ge 0 ] || { echo "merge-file failed on $p"; exit 1; }
        fi
        if [ "$eol" = crlf ]; then crlf < "$OUT/tmp/m" > "$REL/$p"; else cp "$OUT/tmp/m" "$REL/$p"; fi
        if [ "$rc" -ne 0 ] && [[ "$p" =~ $GEN ]]; then
          if [ "$eol" = crlf ]; then crlf < "$o" > "$REL/$p"; else cp "$o" "$REL/$p"; fi
          echo "$l GENERATED $p (release copy kept)" | tee -a "$OUT/conflicts.txt"; rc=0
        fi
        if [ "$rc" -ne 0 ]; then
          k=$(grep -c '^<<<<<<< ' "$OUT/tmp/m" || true)
          echo "$l CONFLICT $p ($k)" | tee -a "$OUT/conflicts.txt"; c=$((c+1))
        fi ;;
      *) echo "$l UNHANDLED '$st' $p" | tee -a "$OUT/conflicts.txt"; c=$((c+1)) ;;
    esac
    echo "$l $st $p" >> "$OUT/taken.txt"; n=$((n+1))
  done < "$OUT/tmp/list-$l"
  date > "$OUT/done-$l"
  echo "MERGED $l: $n paths, $c needing a hand"
done
left=$(grep -rlE '^(<<<<<<<|>>>>>>>) ' "$REL/R" "$REL/tests" "$REL/man" \
         "$REL/extensions" "$REL/NEWS.md" "$REL/dev" --include='*.R' --include='*.md' \
         --include='*.Rd' --include='*.tsv' --include='*.sh' 2>/dev/null || true)
[ -z "$left" ] || { echo "markers left:"; echo "$left"; }
echo "MERGE DONE"
