#!/usr/bin/env bash
# Commit each lane of the round of 2026-12-03 (brms 2.24.0) on its
# branch, then the tested release tree as one merge commit with 51f65ffe
# and the eight lanes as parents, and fast-forward main. Modeled on
# dev/rel086-commit.sh. NOT RUN by the consolidation: run it only on the
# user's OK. It pushes nothing.
#
#   bash dev/rel087-commit.sh            # commit
#   bash dev/rel087-commit.sh --dry-run  # check the HEADs and list what
#                                        # each commit would take; no
#                                        # git write, no lock taken, and
#                                        # each tree's index sha256 stays
#
# The eight lanes, the release tree and main are all on 51f65ffe (0.86.0
# plus the CI pin and a backlog line). Each lane commits its whole tree
# but the machine output that dev/.gitignore lets through: a reviewer's
# output folder (dev/review-*-out*/), a lane's copy of the equivalence
# survey's output (dev/*-equiv-out*/), a reviewer's trial-merge folder
# (dev/review-*-merge/), *.progress and *.done, the Python byte-code
# cache in .github/scripts/__pycache__/, and the reviewers' copies of
# base files (dev/reviews/*-rv-base/ and dev/reviews/*-rv-base-*, which
# dev/rel087-merge.sh skipped: lane cox's dev/reviews/cox-rv-base/), and
# the key-table outputs (dev/rel087-kt/out/, whose .tsv files no ignore
# rule covers). Every
# `git add` here excludes those, and the script stops if one would still
# be taken. The Stan cache and the brms suite (dev/stan-cache/,
# dev/brms-suite/) are left out by .gitignore, which the script checks in
# every tree; they are NOT in the pathspec, because `git add -A` exits 1
# on an exclude pathspec that names an ignored directory although it
# stages the rest (git 2.51.0, dev/rel085-log.md). The release tree
# carries copies of the lanes' records, reviews and evidence scripts
# (dev/rel087-merge.sh).
#
# take_list reads every path against HEAD's tree, not the index, and
# `git add -A` stages the working tree: a path whose working copy equals
# HEAD's blob is then no change, whatever its index entry held. The
# index-based listing of dev/rel085-commit.sh is kept as a second,
# independent list, and must agree where the index equals HEAD.
#
# main's checkout must be clean, with one exception: main's untracked
# dev/upstream-triage.md (the triage of 2026-12-04, read but not copied
# by the consolidation) stays untracked and is not committed. Any other
# change stops the script before any write.
#
# Resuming after a partial run. The lane commits are made one at a time.
# If the script stops after some of them, those lanes' branches are one
# commit past 51f65ffe, and the HEAD checks stop a rerun. Do not reset
# them. For each lane already committed, check `git -C <tree> log
# --oneline -2` (its commit, then 51f65ffe) and that bash
# dev/rel087-list.sh <tree> lists nothing but the excluded paths. Then
# run the remaining commit_lane calls and the release block by hand, in
# this file's order: the release commit's parents are 51f65ffe and the
# eight wt-r87-<lane> branches, whichever run made them. If the release
# commit exists and main did not move, run only
# `git -C <main checkout> merge --ff-only <release commit>`.
#
# The dry run takes no lock and writes nothing in git: its git calls are
# rev-parse, branch --show-current, ls-files, ls-tree, hash-object (no
# -w), show, check-ignore, merge-file on scratch copies and merge-base
# --is-ancestor, under GIT_OPTIONAL_LOCKS=0; never git status or git
# diff, which refresh an index's stat data. It reads the index's sha256
# of every tree before and after, and stops if one moved. It writes its
# lists to dev/rel087-log/commit-dry-<tree>.txt.
set -eu
# a failing git or filter inside a pipeline fails the pipeline, so a
# list built from one is never silently short
set -o pipefail
export GIT_OPTIONAL_LOCKS=0
R=/c/Users/adf44/source/r
BASE=51f65ffe
RELBASE=51f65ffe
DRY=false
[ "${1:-}" = --dry-run ] && DRY=true
trailer="Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
LANES="trunc compois ordinal ordbeta misc cox gpby ppout"
SPEC=(-- . ':(exclude,glob)dev/review-*-out*/**' ':(exclude,glob)dev/*-equiv-out*/**'
      ':(exclude,glob)dev/review-*-merge/**'
      ':(exclude,glob)dev/*.progress' ':(exclude,glob)dev/*.done'
      ':(exclude,glob).github/scripts/__pycache__/**'
      ':(exclude,glob)dev/reviews/*-rv-base/**'
      ':(exclude,glob)dev/reviews/*-rv-base-*'
      ':(exclude,glob)dev/rel087-kt/out/**')
# the two gitignored folders the pathspec does not name (see the header)
IGNORED_DIRS="dev/stan-cache dev/brms-suite"
OUTDIR='^(dev/(rel087-kt/out/|review-[^/]*-out[^/]*/|[^/]*-equiv-out[^/]*/|review-[^/]*-merge/|reviews/[^/]*-rv-base/|reviews/[^/]*-rv-base-[^/]*$|stan-cache/|brms-suite/|[^/]*\.progress$|[^/]*\.done$)|\.github/scripts/__pycache__/)'
# The paths `git add -A "${SPEC[@]}"` would change against HEAD in a
# tree, read-only. First list: every path of HEAD's tree whose working
# copy is gone or whose content (git hash-object --stdin-paths, no -w; it
# applies the path's CRLF filter) differs from HEAD's blob, plus the
# paths that are neither in HEAD nor ignored. Second list, made
# independently as dev/rel085-commit.sh made it: git ls-files' untracked,
# deleted and stat-modified paths, a modified one kept when its content
# differs from the index blob. Where the index equals HEAD the two must
# agree, or the script stops; it stops too when a listing fails or when
# the list is empty (every tree here has work to commit). Called as
# `lst=$(take_list l) || exit 1`, never inside a pipeline, so its refusal
# reaches the script.
blob_moved() {  # paths on stdin; prints those whose content left the index
  local p g=(git -C "${1:-.}")
  p=$(cat)
  [ -n "$p" ] || return 0
  paste -d '\t' <(printf '%s\n' "$p") <(printf '%s\n' "$p" | "${g[@]}" hash-object --stdin-paths) |
    awk -F'\t' 'NR == FNR { split($1, m, " "); blob[$2] = m[2]; next }
                !($1 in blob) || blob[$1] != $2 { print $1 }' \
      <("${g[@]}" ls-files -s -z | tr '\0' '\n') -
}
# SPEC's excludes as a regex: git ls-tree takes no pathspec magic
EXCLRE='^(dev/rel087-kt/out/|dev/review-[^/]*-out[^/]*/|dev/[^/]*-equiv-out[^/]*/|dev/review-[^/]*-merge/|dev/[^/]*\.progress$|dev/[^/]*\.done$|\.github/scripts/__pycache__/|dev/reviews/[^/]*-rv-base/|dev/reviews/[^/]*-rv-base-[^/]*$)'
# "<path>\t<blob>" of HEAD's tree, limited as the pathspec limits
head_blobs() {
  git ls-tree -r -z HEAD | tr '\0' '\n' | sed '/^$/d' |
    awk -F'\t' '{ split($1, m, " "); print $2 "\t" m[3] }' |
    { grep -vE "$EXCLRE" || true; }
}
index_is_head() {
  cmp -s <(git ls-files -s -z | tr '\0' '\n' | sed '/^$/d' |
             awk -F'\t' '{ split($1, m, " "); print $2 "\t" m[2] }' | sort) \
         <(git ls-tree -r -z HEAD | tr '\0' '\n' | sed '/^$/d' |
             awk -F'\t' '{ split($1, m, " "); print $2 "\t" m[3] }' | sort)
}
take_list() {
  local d hb hp new gone have moved a b del mod bmoved
  d="$R/frmtmb-wt-$1"
  hb=$(cd "$d" && head_blobs) || { echo "wt-$1: git ls-tree failed" >&2; return 1; }
  hp=$(printf '%s\n' "$hb" | cut -f1 | sort)
  new=$(cd "$d" && { git ls-files -z --others --exclude-standard "${SPEC[@]}"; git ls-files -z "${SPEC[@]}"; } |
          tr '\0' '\n' | sed '/^$/d' | sort -u | comm -23 - <(printf '%s\n' "$hp") |
          while IFS= read -r p; do if [ -e "$p" ]; then printf '%s\n' "$p"; fi; done) ||
    { echo "wt-$1: git ls-files failed" >&2; return 1; }
  gone=$(cd "$d" && printf '%s\n' "$hp" | while IFS= read -r p; do
           if [ -n "$p" ] && [ ! -e "$p" ] && [ ! -L "$p" ]; then printf '%s\n' "$p"; fi; done)
  have=$(printf '%s\n' "$hp" | { if [ -n "$gone" ]; then grep -vxF -f <(printf '%s\n' "$gone"); else cat; fi; })
  moved=$(cd "$d" && paste -d '\t' <(printf '%s\n' "$have") \
                        <(printf '%s\n' "$have" | git hash-object --stdin-paths) |
            awk -F'\t' 'NR == FNR { blob[$1] = $2; next } blob[$1] != $2 { print $1 }' \
              <(printf '%s\n' "$hb") - | sort -u) ||
    { echo "wt-$1: git hash-object failed" >&2; return 1; }
  a=$(printf '%s\n%s\n%s\n' "$new" "$gone" "$moved" | sed '/^$/d' | sort -u)
  [ -n "$a" ] ||
    { echo "wt-$1: the list of paths to commit is empty" >&2; return 1; }
  if (cd "$d" && index_is_head); then
    b=$(cd "$d" && git ls-files -z --others --exclude-standard "${SPEC[@]}" | tr '\0' '\n' | sed '/^$/d') ||
      { echo "wt-$1: git ls-files --others failed" >&2; return 1; }
    del=$(cd "$d" && git ls-files -z --deleted "${SPEC[@]}" | tr '\0' '\n' | sed '/^$/d' | sort -u) ||
      { echo "wt-$1: git ls-files --deleted failed" >&2; return 1; }
    mod=$(cd "$d" && git ls-files -z --modified "${SPEC[@]}" | tr '\0' '\n' | sed '/^$/d' | sort -u) ||
      { echo "wt-$1: git ls-files --modified failed" >&2; return 1; }
    [ -z "$del" ] || mod=$(comm -23 <(printf '%s\n' "$mod") <(printf '%s\n' "$del"))
    bmoved=$(cd "$d" && printf '%s' "$mod" | blob_moved | sort -u) ||
      { echo "wt-$1: git hash-object or git ls-files -s failed" >&2; return 1; }
    b=$(printf '%s\n%s\n%s\n' "$b" "$del" "$bmoved" | sed '/^$/d' | sort -u)
    [ "$a" = "$b" ] ||
      { echo "wt-$1: the HEAD listing and the index listing disagree" >&2; return 1; }
  else
    echo "wt-$1: its index differs from HEAD; listed against HEAD only" >&2
  fi
  printf '%s\n' "$a"
}
# the sha256 of each tree's index, to show the dry run moved none
index_sums() {
  for t in frmtmb $(for l in $LANES rel087; do printf 'frmtmb-wt-%s ' "$l"; done); do
    sha256sum "$(git -C "$R/$t" rev-parse --path-format=absolute --git-path index)" ||
      { echo "$t: no index to read" >&2; return 1; }
  done
}
# read before the first git call on any tree, so that the dry run's
# "unchanged" covers every read the script makes
before=$(index_sums) || exit 1
for l in $LANES; do
  [ "$(git -C "$R/frmtmb-wt-$l" rev-parse --short=8 HEAD)" = "$BASE" ] ||
    { echo "wt-r87-$l is not on $BASE"; exit 1; }
  [ "$(git -C "$R/frmtmb-wt-$l" branch --show-current)" = "wt-r87-$l" ] ||
    { echo "frmtmb-wt-$l is not on branch wt-r87-$l"; exit 1; }
done
[ "$(git -C "$R/frmtmb-wt-rel087" rev-parse --short=8 HEAD)" = "$RELBASE" ] ||
  { echo "wt-rel087 is not on $RELBASE"; exit 1; }
[ "$(git -C "$R/frmtmb-wt-rel087" branch --show-current)" = wt-rel087 ] ||
  { echo "frmtmb-wt-rel087 is not on branch wt-rel087"; exit 1; }
[ "$(git -C "$R/frmtmb" rev-parse --short=8 HEAD)" = "$RELBASE" ] ||
  { echo "main is not on $RELBASE"; exit 1; }
[ "$(git -C "$R/frmtmb" branch --show-current)" = main ] ||
  { echo "the main checkout is not on branch main"; exit 1; }
git -C "$R/frmtmb" merge-base --is-ancestor "$BASE" "$RELBASE" ||
  { echo "$BASE is not an ancestor of $RELBASE"; exit 1; }
# main must be clean, read as take_list reads a lane (no git status)
M="$R/frmtmb"
mst=$({ git -C "$M" ls-files -z --others --exclude-standard | tr '\0' '\n'
        git -C "$M" ls-files -z --deleted | tr '\0' '\n'
        git -C "$M" ls-files -z --modified | tr '\0' '\n' | sed '/^$/d' | blob_moved "$M"
      } | sed '/^$/d' | sort -u) || { echo "main: git ls-files failed"; exit 1; }
# main's untracked triage of 2026-12-04 is not part of this release
mst=$(printf '%s\n' "$mst" | { grep -vxF 'dev/upstream-triage.md' || true; })
[ -z "$mst" ] || { echo "main has uncommitted changes; not fast-forwarding:"; echo "$mst"; exit 1; }
# the folders left out by .gitignore alone must be ignored in every tree,
# or `git add -A` would take them
for t in $LANES rel087; do
  for dd in $IGNORED_DIRS; do
    git -C "$R/frmtmb-wt-$t" check-ignore -q "$dd/probe" ||
      { echo "wt-$t: $dd is not gitignored; it would be committed"; exit 1; }
  done
done
# each lane's review, whose last section (short check or fix-round
# check) holds its last verdict, SHIP for all eight
declare -A LASTREV=([trunc]=2026-12-03-trunc.md [compois]=2026-12-03-compois.md
  [ordinal]=2026-12-03-ordinal.md [ordbeta]=2026-12-03-ordbeta.md
  [misc]=2026-12-03-misc.md [cox]=2026-12-03-cox.md
  [gpby]=2026-12-03-gpby.md [ppout]=2026-12-03-ppout.md)
for l in $LANES; do
  [ -f "$R/frmtmb-wt-rel087/dev/reviews/${LASTREV[$l]}" ] ||
    { echo "no last review of $l in wt-rel087"; exit 1; }
  [ -f "$R/frmtmb-wt-rel087/dev/$l-findings.md" ] ||
    { echo "no findings of $l in wt-rel087"; exit 1; }
done
for f in dev/round-20261203.md dev/rel087-merge.sh dev/rel087-list.sh \
         dev/rel087-release-fix.sh dev/rel087-backlog.pl dev/rel087-log.md; do
  [ -f "$R/frmtmb-wt-rel087/$f" ] || { echo "no $f in wt-rel087"; exit 1; }
done
# no machine output in any commit
for l in $LANES rel087; do
  lst=$(take_list "$l") || exit 1
  bad=$(printf '%s\n' "$lst" | { grep -E "$OUTDIR" || true; })
  [ -z "$bad" ] || { echo "wt-$l: machine output would be committed:"; echo "$bad"; exit 1; }
done
# The drift guard (0.82.0's release review, major 2). A lane that moved
# after the merge would be committed on its branch and made a parent of a
# release commit whose tree lacks the move; git would then count the
# change as merged, and no later merge would bring it in. So each lane
# must take the number of paths the merge took (dev/rel087-merge.sh, its
# taken list), and every path that one lane alone takes must equal the
# release tree's copy, line endings aside, but the paths the consolidation
# edited after the merge (CONS_EDITS, listed in dev/round-20261203.md).
declare -A MERGED=([trunc]=50 [compois]=66 [ordinal]=101 [ordbeta]=68
  [misc]=76 [cox]=45 [gpby]=53 [ppout]=69)
# single-lane paths the consolidation edited after the merge
# (dev/round-20261203.md, "Consolidation edits"; listed by
# dev/rel087-consedits.sh): the "2.23" sweep, the upstream renumbering in
# lane records, ordbeta's renamed rows and round-2 LOW, ppout's test
# comment and NEWS wording, the re-keyed port files
CONS_EDITS="  R/families-extreme.R dev/brmsport-bin2-adapters.R dev/brmsport-bin2-verdicts-2p.R dev/brmsport-bin2-verdicts-manual-2p.tsv tests/testthat/test-cdfs.R R/families-ordbeta.R dev/ordbeta-findings.md dev/reviews/2026-12-03-ordbeta.md man/ordbeta.Rd dev/release/run-session.R dev/release/run-tests.R tests/testthat/test-optim-ctrl.R R/allfit.R R/multiple.R extensions/frmtmb.latent/NEWS.md dev/cox-findings.md dev/reviews/2026-12-03-cox.md extensions/frmtmb.eam/NEWS.md extensions/frmtmb.survival/NEWS.md R/pp-output.R dev/ppout-dwq.R dev/ppout-findings.md dev/reviews/2026-12-03-ppout-fix.md dev/reviews/2026-12-03-ppout.md tests/testthat/test-pp-output.R R/predict-brms.R extensions/frmtmb.sample/DESCRIPTION extensions/frmtmb.sample/R/methods-draws.R extensions/frmtmb.sample/man/posterior_epred.Rd man/predict.frmtmb_fit.Rd "
# lane:path pairs whose lane lines the consolidation rewrote, so neither
# the lane's copy nor a replay of the merge gives the release copy
# (dev/rel087-consedits.sh): the hand-resolved conflict of
# test-brms-likelihood.R (ordbeta's rows renamed 16n and 16o) and the
# consolidation's edits inside multi-lane files, and the release review's L4
# (brms#1899 in a roxygen line of lane trunc's in R/families.R)
MULTI_EXEMPT="  compois:R/compat.R ordinal:tests/testthat/test-brms-likelihood.R ordbeta:tests/testthat/test-brms-likelihood.R misc:R/families.R misc:R/fit.R trunc:R/families.R "
merges_clean() {  # lane path tmpdir: the lane's copy merges into the release copy unchanged
  local rc=0
  git -C "$R/frmtmb-wt-rel087" show "$BASE:$2" 2>/dev/null | tr -d '\r' > "$3/base" || : > "$3/base"
  tr -d '\r' < "$R/frmtmb-wt-rel087/$2" > "$3/rel"
  tr -d '\r' < "$R/frmtmb-wt-$1/$2" > "$3/lane"
  git merge-file -p "$3/rel" "$3/base" "$3/lane" > "$3/out" 2>/dev/null || rc=$?
  [ "$rc" = 0 ] && cmp -s "$3/out" "$3/rel"
}
# When a lane's copy does not merge into the release copy by itself (a
# hunk of another lane sits next to its own, which git merge-file calls
# a conflict), replay the merge as dev/rel087-merge.sh made it: from
# 51f65ffe's blob, every lane that takes the path, in merge order. The
# release copy must be what the replay gives.
replays_clean() {  # path lanes tmpdir
  local q rc
  git -C "$R/frmtmb-wt-rel087" show "$BASE:$1" 2>/dev/null | tr -d '\r' > "$3/base" || : > "$3/base"
  cp "$3/base" "$3/cur"
  for q in $LANES; do
    case " $2 " in *" $q "*) ;; *) continue ;; esac
    tr -d '\r' < "$R/frmtmb-wt-$q/$1" > "$3/lane"
    rc=0; git merge-file -q "$3/cur" "$3/base" "$3/lane" 2>/dev/null || rc=$?
    [ "$rc" = 0 ] || return 1
  done
  cmp -s "$3/cur" <(tr -d '\r' < "$R/frmtmb-wt-rel087/$1")
}
drift_check() {
  local l lst n all="" single p bad=0 nsingle=0 tmp
  for l in $LANES; do
    lst=$(take_list "$l") || return 1
    n=$(printf '%s\n' "$lst" | grep -c .)
    [ "$n" = "${MERGED[$l]:-none}" ] ||
      { echo "wt-$l: takes $n paths, the merge took ${MERGED[$l]:-none}" >&2; return 1; }
    all="$all$(printf '%s\n' "$lst" | sed "s#^#$l #")"$'\n'
  done
  tmp=$(mktemp -d "$R/frmtmb-wt-rel087/dev/rel087-log/drift.XXXXXX") || return 1
  single=$(printf '%s' "$all" |
             awk 'NF { c[$2]++; w[$2] = $1 } END { for (p in c) if (c[p] == 1) print w[p], p }' |
             sort)
  while read -r l p; do
    [ -n "$p" ] || continue
    nsingle=$((nsingle + 1))
    case "$CONS_EDITS" in *[[:space:]]"$p"[[:space:]]*) continue ;; esac
    if [ ! -e "$R/frmtmb-wt-rel087/$p" ] ||
         ! cmp -s <(tr -d '\r' < "$R/frmtmb-wt-$l/$p") <(tr -d '\r' < "$R/frmtmb-wt-rel087/$p"); then
      echo "DRIFT wt-$l $p: differs from the release tree" >&2
      bad=$((bad + 1))
    fi
  done <<< "$single"
  [ "$bad" = 0 ] || { rm -rf "$tmp"; echo "$bad single-lane paths drifted; re-merge them" >&2; return 1; }
  # A path several lanes take: each lane's copy, merged three-way into the
  # release copy over 51f65ffe's blob, must give the release copy back, or
  # the lane holds a change the release tree lacks. NEWS.md and the
  # backlog were merged with --union and rebuilt; man/ and NAMESPACE are
  # roxygen's.
  local multi nmulti=0 nexempt=0 nreplay=0 takers
  multi=$(printf '%s' "$all" |
            awk 'NF { c[$2]++; w[$2] = w[$2] " " $1 } END { for (p in c) if (c[p] > 1) { n = split(w[p], l, " "); for (i = 1; i <= n; i++) print l[i], p } }' |
            sort)
  while read -r l p; do
    [ -n "$p" ] || continue
    case "$p" in NEWS.md|extensions/*/NEWS.md|dev/test-backlog.md|dev/upstream-bugs.md|man/*.Rd|NAMESPACE) nexempt=$((nexempt + 1)); continue ;; esac
    case "$MULTI_EXEMPT" in *[[:space:]]"$l:$p"[[:space:]]*) nexempt=$((nexempt + 1)); continue ;; esac
    nmulti=$((nmulti + 1))
    merges_clean "$l" "$p" "$tmp" || {
      takers=$(printf '%s\n' "$multi" | awk -v p="$p" '$2 == p { print $1 }' | tr '\n' ' ')
      if replays_clean "$p" "$takers" "$tmp"; then nreplay=$((nreplay + 1))
      else echo "DRIFT wt-$l $p: its copy does not merge into the release copy unchanged" >&2; bad=$((bad + 1)); fi; }
  done <<< "$multi"
  rm -rf "$tmp"
  [ "$bad" = 0 ] || { echo "$bad multi-lane pairs drifted; re-merge them" >&2; return 1; }
  echo "drift guard: 8 lane counts as merged; $nsingle single-lane paths equal the release tree (consolidation edits aside); $nmulti multi-lane lane-path pairs merge into the release copy unchanged, $nreplay of them by a replay of the merge ($nexempt exempt)"
}
drift_check || exit 1
# the release tree takes the count dev/round-20261203.md records, so that
# nothing new (a reviewer's scratch, a stray file) rides into the release
# commit unseen (release review of 0.86.0, L7)
REL_PATHS=722
lst=$(take_list rel087) || exit 1
n=$(printf '%s\n' "$lst" | grep -c .)
[ "$n" = "$REL_PATHS" ] ||
  { echo "wt-rel087: takes $n paths, the record expects $REL_PATHS"; exit 1; }
echo "wt-rel087: takes $n paths, as the record expects"
if $DRY; then
  mkdir -p "$R/frmtmb-wt-rel087/dev/rel087-log"
  for l in $LANES rel087; do
    lst=$(take_list "$l") || exit 1
    printf '%s\n' "$lst" | sed "s#^#   #" \
      > "$R/frmtmb-wt-rel087/dev/rel087-log/commit-dry-$l.txt"
    n=$(grep -c '' "$R/frmtmb-wt-rel087/dev/rel087-log/commit-dry-$l.txt")
    left=$(cd "$R/frmtmb-wt-$l" && git ls-files -z --others --exclude-standard | tr '\0' '\n' |
             { grep -E "$OUTDIR" || true; } | sed 's#/[^/]*$#/#' | sort -u | tr '\n' ' ')
    echo "wt-$l: git add would take $n paths; left untracked: ${left:-none}"
  done
  echo "main: clean; fast-forward to the release commit possible:" \
       "$(git -C "$R/frmtmb" merge-base --is-ancestor "$RELBASE" HEAD && echo yes)"
  after=$(index_sums) || exit 1
  [ "$before" = "$after" ] ||
    { echo "AN INDEX MOVED IN THE DRY RUN"; exit 1; }
  echo "index sha256 of all 10 trees unchanged"
  echo "DRY RUN DONE (no git write, no lock)"
  exit 0
fi
# the paths now staged in a tree against HEAD, as take_list spells them
# (plumbing: reads the index against HEAD, refreshes nothing)
staged_list() {
  ( cd "$R/frmtmb-wt-$1" &&
      git diff-index --cached --name-only --no-renames -z HEAD | tr '\0' '\n' | sed '/^$/d' | sort -u )
}
# git add must stage exactly what take_list listed before it, or the
# commit would hold something the dry run did not show
add_checked() {
  local want got
  want=$(take_list "$1") || exit 1
  ( cd "$R/frmtmb-wt-$1" && git add -A "${SPEC[@]}" )
  got=$(staged_list "$1") || { echo "wt-$1: git diff-index --cached failed"; exit 1; }
  [ "$want" = "$got" ] ||
    { echo "wt-$1: the staged paths differ from the list; nothing committed here"; exit 1; }
}
commit_lane() {
  local n="$1" subject="$2" body="$3"
  add_checked "$n"
  git -C "$R/frmtmb-wt-$n" commit -q -F - <<EOF
$subject

$body

$trailer
EOF
  echo "wt-r87-$n: $(git -C "$R/frmtmb-wt-$n" log --oneline -1) | $(git -C "$R/frmtmb-wt-$n" show --stat --format= HEAD | tail -1)"
}
rec() { echo "Lane record: dev/$1-findings.md; last review: dev/reviews/${LASTREV[$1]}."; }
commit_lane trunc "frmtmb: trunc() and cens() windows in the small tail; log-scale CDFs" \
"BREAKING: a trunc() window or a cens() interval is formed in the small
tail at its lower edge, as brms 2.24.0 does (#1956); exponential(),
weibull(), frechet(), gen_extreme_value() and discrete_weibull() give
both CDF tails on the log scale (#1899); nonlinear log-space helpers
take Stan's edge values; frmtmb.sample log_lik() warns on an infinite
cell. $(rec trunc)"
commit_lane compois "frmtmb: brms's com_poisson is the mode form; compois() stays the mean form" \
"BREAKING: brmsfamily(\"com_poisson\") and family = \"com_poisson\" give
brms 2.24.0's mode-form family with dpar shape (#1927, #1938);
compois() keeps glmmTMB's mean form; both families' CDFs are tail sums
under trunc's window rule; frmtmb.sample's default priors follow brms's
shape. $(rec compois)"
commit_lane ordinal "frmtmb: ordinal densities finite to the double range; cauchit atan2" \
"The ordinal densities and their one-step densities are formed per
category in log space (#1962, #1192); cauchit categories are one
atan2() angle; BREAKING: probit past |eta| = 1000 reads log_Phi()'s
tail; dirichlet() and multinomial() survive a softmax underflow.
$(rec ordinal)"
commit_lane ordbeta "frmtmb: ordbeta(), brms 2.24.0's ordered beta family" \
"New family ordbeta() (brms#1852) with brms's parameters, links,
density, mean, CDF and draws; exact log density; warns when the designs
prove no maximum in the cutpoints; frm_sample() defaults for xi and
kappa. $(rec ordbeta)"
commit_lane misc "frmtmb: refcat = NA, smooth newdata by label, weight SEs, optim controls" \
"mixture(refcat = NA) as brms 2.24.0; BREAKING: smooth newdata read by
label (#1935), the mixing-weight SE through every theta predictor (core
and frmtmb.latent), optimizer = \"optim\" refuses names L-BFGS-B does not
read; D3 pooling documented; mrf over a factor matrix fits.
$(rec misc)"
commit_lane cox "frmtmb: refit() rebuilds aterm data; cox() knots at event times" \
"BREAKING: refit() calls a family's aterm_data() again with the new
response (cox() and gddm() refits); frmtmb.survival cox() places its
internal knots on event-time quantiles as brms 2.24.0 does (#1898),
with splines2's rule and brms's fallbacks. $(rec cox)"
commit_lane gpby "frmtmb: a joint second start for fits with two or more exact gp() blocks" \
"BREAKING: a fit with two or more exact gp() blocks (gp(x, by = g))
descends from a second start found by a joint sweep of the length
scales and keeps the higher end; gp(by = ) predictions add the other
gp() terms, as brms 2.24.0 now does (#1979). $(rec gpby)"
commit_lane ppout "frmtmb: posterior_predict() and predict() output = ; bayes_R2() method" \
"posterior_predict() and predict() take brms 2.24.0's output, q, p,
lower.tail, log.p and log (CDF, PIT, density, quantile); BREAKING:
output is posterior_predict()'s twelfth argument; bayes_R2() takes
brms's method, \"model\" by default for gaussian and bernoulli.
$(rec ppout)"

REL="$R/frmtmb-wt-rel087"
add_checked rel087
tree=$(git -C "$REL" write-tree)
msg=$(cat <<EOF
Release frmtmb 0.87.0: match brms 2.24.0 (round of 2026-12-03)

Merges the eight reviewed lanes (trunc, compois, ordinal, ordbeta, misc,
cox, gpby, ppout), all on 51f65ffe, onto 51f65ffe. frmtmb 0.87.0
(BREAKING); frmtmb.eam 0.15.0, frmtmb.latent 0.8.0, frmtmb.sample
0.31.0 and frmtmb.survival 0.5.0, each needing frmtmb 0.87.0;
frmtmb.spatial 0.5.2 (help only). Suggests brms (>= 2.24.0) in core,
frmtmb.sample and frmtmb.survival. The brms 2.23.0 pin is removed from
the 12 workflows, which are again as at fa9d0a46.

Consolidation: set_prior() refuses argument lengths other than 1 or the
common one, as brms 2.24.0 does (BREAKING); optim_lbfgsb_names() read by
allFit(); restart_rel_tol() no longer reads reltol under optim; the
version named in user-facing text is brms 2.24.0 where its behavior is
unchanged; upstream entries renumbered; the ported brms suite
regenerated against brms 2.24.0 (dev/rel087-merge.sh,
dev/rel087-release-fix.sh, dev/rel087-backlog.pl, dev/rel087-upstream.pl).

Record: dev/round-20261203.md.

$trailer
EOF
)
ps=(-p "$RELBASE")
for l in $LANES; do ps+=(-p "wt-r87-$l"); done
rel=$(git -C "$REL" commit-tree "$tree" "${ps[@]}" -m "$msg")
echo "release commit: $rel"
git -C "$REL" reset -q "$rel"
echo "wt-rel087 now: $(git -C "$REL" log --oneline -1) | left: $(bash "$REL/dev/rel087-list.sh" "$REL" | wc -l)"
git -C "$M" merge --ff-only -q "$rel"
echo "main now: $(git -C "$M" log --oneline -1)"
