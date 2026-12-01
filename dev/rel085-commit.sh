#!/usr/bin/env bash
# Commit each lane of the round of 2026-11-22 on its branch, then the
# tested release tree as one merge commit with 00c68f48 and the eight
# lanes as parents, and fast-forward main. Modeled on dev/rel084-commit.sh.
# NOT RUN by the consolidation: run it only on the user's OK. It pushes
# nothing. The wt-r86-* branches and trees (the next round's lanes) are
# not read, not committed and not parents.
#
#   bash dev/rel085-commit.sh            # commit
#   bash dev/rel085-commit.sh --dry-run  # check the HEADs and list what
#                                        # each commit would take; no
#                                        # git write, no lock taken, and
#                                        # each tree's index sha256 stays
#
# The lanes, the release tree and main are all on 00c68f48 (frmtmb 0.84.0
# plus the covr test fixes and the pkgcheck CI change). Each lane commits
# its whole tree but the machine output that dev/.gitignore lets through:
# a reviewer's output folder (dev/review-*-out*/), a lane's copy of the
# equivalence survey's output (dev/*-equiv-out*/), a reviewer's
# trial-merge folder (dev/review-*-merge/), lane compat's race folders of
# 0.81.0 (dev/compat-m-race*/), *.progress and *.done, the Python
# byte-code cache a reviewer's script can leave in
# .github/scripts/__pycache__/, reviewers' copies of base files
# (dev/reviews/*-review-base/), this round's reviewers' copies of base and
# lane files (dev/reviews/quadanchor-review-files/,
# dev/reviews/quadanchor-short*-files/). Every `git add` here excludes
# those, and the script stops if one would still be taken. The Stan cache
# and the brms suite (dev/stan-cache/, dev/brms-suite/) are left out by
# .gitignore, which the script checks in every tree; they are NOT in the
# pathspec, because `git add -A` exits 1 on an exclude pathspec that names
# an ignored directory ("The following paths are ignored ...") although it
# stages the rest (git 2.51.0, dev/rel085-log/addrepo.txt), which stopped
# the first real run at its first lane. The release tree carries copies of the lanes'
# records, reviews and evidence scripts (dev/rel085-merge.sh).
#
# main's checkout holds one uncommitted edit, dev/machine-library.md (the
# ninth library loss), which the release tree took with one paragraph
# added (dev/round-20261122.md). The script stops before any write if main
# holds any other change, or if that file moved since the release tree
# took it (its LF-normalized sha256 is MAIN_ML_SHA below). Before the
# fast-forward it puts main's copy back to HEAD's, so that the merge can
# write the release's copy, which holds main's text.
#
# Resuming after a partial run. The lane commits are made one at a time.
# If the script stops after some of them, those lanes' branches are one
# commit past 00c68f48, and the HEAD checks stop a rerun. Do not reset
# them. For each lane already committed, check `git -C <tree> log
# --oneline -2` (its commit, then 00c68f48) and that bash
# dev/rel085-list.sh <tree> lists nothing but the excluded paths. Then
# run the remaining commit_lane calls and the release block by hand, in
# this file's order: the release commit's parents are 00c68f48 and the
# eight wt-r85-<lane> branches, whichever run made them. If the release
# commit exists and main did not move, run only the checkout of
# dev/machine-library.md in main and
# `git -C <main checkout> merge --ff-only <release commit>`.
#
# The dry run takes no lock and writes nothing in git: its git calls are
# rev-parse, branch --show-current, ls-files, hash-object (no -w), show,
# merge-file on scratch copies and merge-base --is-ancestor, under
# GIT_OPTIONAL_LOCKS=0; never git status or git diff, which refresh an
# index's stat data. It reads the index's sha256 of every tree before and
# after, and stops if one moved. It writes its lists to
# dev/rel085-log/commit-dry-<tree>.txt.
set -eu
# a failing git or filter inside a pipeline fails the pipeline, so a
# list built from one is never silently short
set -o pipefail
export GIT_OPTIONAL_LOCKS=0
R=/c/Users/adf44/source/r
BASE=00c68f48
RELBASE=00c68f48
DRY=false
[ "${1:-}" = --dry-run ] && DRY=true
trailer="Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
LANES="gratia cumse slopecenter parity3 smoothsd aldglobal nlpole quadanchor"
# the sha256 of main's dev/machine-library.md, CR dropped, when the
# release tree took it (2026-11-30)
MAIN_ML=dev/machine-library.md
MAIN_ML_SHA=1cc9a3adc91274da69b95455aa7fa0f1e50100b18fa556b3e1a65ff48892c2c3
SPEC=(-- . ':(exclude,glob)dev/review-*-out*/**' ':(exclude,glob)dev/*-equiv-out*/**'
      ':(exclude,glob)dev/review-*-merge/**' ':(exclude,glob)dev/compat-m-race*/**'
      ':(exclude,glob)dev/*.progress' ':(exclude,glob)dev/*.done'
      ':(exclude,glob).github/scripts/__pycache__/**'
      ':(exclude,glob)dev/reviews/*-review-base/**'
      ':(exclude,glob)dev/reviews/quadanchor-review-files/**'
      ':(exclude,glob)dev/reviews/quadanchor-short*-files/**')
# the two gitignored folders the pathspec does not name (see the header)
IGNORED_DIRS="dev/stan-cache dev/brms-suite"
OUTDIR='^(dev/(review-[^/]*-out[^/]*/|[^/]*-equiv-out[^/]*/|review-[^/]*-merge/|compat-m-race[^/]*/|reviews/[^/]*-review-base/|reviews/quadanchor-(review|short[0-9]*)-files/|stan-cache/|brms-suite/)|\.github/scripts/__pycache__/)'
# The paths `git add -A "${SPEC[@]}"` would take in a tree, read-only,
# without git status or git diff (both refresh the index's stat data,
# whatever GIT_OPTIONAL_LOCKS says). First list: git ls-files names the
# untracked files that are not ignored, the deleted files, and the
# tracked files whose stat data moved; of those, a tracked file is kept
# only when its content (git hash-object --stdin-paths, no -w; it applies
# the path's CRLF filter) differs from the blob git ls-files -s holds.
# Second list, made independently: the content of EVERY tracked file
# against its blob, whatever its stat data says. The two must agree on the
# tracked files, or the script stops; it stops too when a listing fails or
# when the list is empty (every tree here has work to commit). Called as
# `lst=$(take_list l) || exit 1`, never inside a pipeline, so its refusal
# reaches the script.
# [dir] (default .): git -C, so that main is read without a shell cd into it
blob_moved() {  # paths on stdin; prints those whose content left the index
  local p g=(git -C "${1:-.}")
  p=$(cat)
  [ -n "$p" ] || return 0
  paste -d '\t' <(printf '%s\n' "$p") <(printf '%s\n' "$p" | "${g[@]}" hash-object --stdin-paths) |
    awk -F'\t' 'NR == FNR { split($1, m, " "); blob[$2] = m[2]; next }
                !($1 in blob) || blob[$1] != $2 { print $1 }' \
      <("${g[@]}" ls-files -s -z | tr '\0' '\n') -
}
take_list() {
  local d a del mod moved all_moved
  d="$R/frmtmb-wt-$1"
  a=$(cd "$d" && git ls-files -z --others --exclude-standard "${SPEC[@]}" | tr '\0' '\n' | sed '/^$/d') ||
    { echo "wt-$1: git ls-files --others failed" >&2; return 1; }
  del=$(cd "$d" && git ls-files -z --deleted "${SPEC[@]}" | tr '\0' '\n' | sed '/^$/d' | sort -u) ||
    { echo "wt-$1: git ls-files --deleted failed" >&2; return 1; }
  mod=$(cd "$d" && git ls-files -z --modified "${SPEC[@]}" | tr '\0' '\n' | sed '/^$/d' | sort -u) ||
    { echo "wt-$1: git ls-files --modified failed" >&2; return 1; }
  [ -z "$del" ] || mod=$(comm -23 <(printf '%s\n' "$mod") <(printf '%s\n' "$del"))
  moved=$(cd "$d" && printf '%s' "$mod" | blob_moved | sort -u) ||
    { echo "wt-$1: git hash-object or git ls-files -s failed" >&2; return 1; }
  all_moved=$(cd "$d" && git ls-files -z "${SPEC[@]}" | tr '\0' '\n' | sed '/^$/d' |
                { if [ -n "$del" ]; then grep -vxF -f <(printf '%s\n' "$del"); else cat; fi; } |
                blob_moved | sort -u) ||
    { echo "wt-$1: the full content compare failed" >&2; return 1; }
  [ "$moved" = "$all_moved" ] ||
    { echo "wt-$1: the stat listing and the content compare disagree" >&2; return 1; }
  a=$(printf '%s\n%s\n%s\n' "$a" "$del" "$moved" | sed '/^$/d' | sort -u)
  [ -n "$a" ] ||
    { echo "wt-$1: the list of paths to commit is empty" >&2; return 1; }
  printf '%s\n' "$a"
}
# the sha256 of each tree's index, to show the dry run moved none
index_sums() {
  for t in frmtmb $(for l in $LANES rel085; do printf 'frmtmb-wt-%s ' "$l"; done); do
    sha256sum "$(git -C "$R/$t" rev-parse --path-format=absolute --git-path index)" ||
      { echo "$t: no index to read" >&2; return 1; }
  done
}
# read before the first git call on any tree, so that the dry run's
# "unchanged" covers every read the script makes
before=$(index_sums) || exit 1
for l in $LANES; do
  [ "$(git -C "$R/frmtmb-wt-$l" rev-parse --short=8 HEAD)" = "$BASE" ] ||
    { echo "wt-r85-$l is not on $BASE"; exit 1; }
  [ "$(git -C "$R/frmtmb-wt-$l" branch --show-current)" = "wt-r85-$l" ] ||
    { echo "frmtmb-wt-$l is not on branch wt-r85-$l"; exit 1; }
done
[ "$(git -C "$R/frmtmb-wt-rel085" rev-parse --short=8 HEAD)" = "$RELBASE" ] ||
  { echo "wt-rel085 is not on $RELBASE"; exit 1; }
[ "$(git -C "$R/frmtmb-wt-rel085" branch --show-current)" = wt-rel085 ] ||
  { echo "frmtmb-wt-rel085 is not on branch wt-rel085"; exit 1; }
[ "$(git -C "$R/frmtmb" rev-parse --short=8 HEAD)" = "$RELBASE" ] ||
  { echo "main is not on $RELBASE"; exit 1; }
[ "$(git -C "$R/frmtmb" branch --show-current)" = main ] ||
  { echo "the main checkout is not on branch main"; exit 1; }
# main may hold its one known edit and nothing else, read as take_list
# reads a lane (no git status)
M="$R/frmtmb"
mst=$({ git -C "$M" ls-files -z --others --exclude-standard | tr '\0' '\n'
        git -C "$M" ls-files -z --deleted | tr '\0' '\n'
        git -C "$M" ls-files -z --modified | tr '\0' '\n' | sed '/^$/d' | blob_moved "$M"
      } | sed '/^$/d' | sort -u) || { echo "main: git ls-files failed"; exit 1; }
[ -z "$mst" ] || [ "$mst" = "$MAIN_ML" ] ||
  { echo "main has uncommitted changes besides $MAIN_ML; not fast-forwarding:"; echo "$mst"; exit 1; }
if [ "$mst" = "$MAIN_ML" ]; then
  [ "$(tr -d '\r' < "$M/$MAIN_ML" | sha256sum | cut -d' ' -f1)" = "$MAIN_ML_SHA" ] ||
    { echo "main's $MAIN_ML moved since the release tree took it; copy it again"; exit 1; }
  # the release copy holds main's text: every line of it, in order
  tr -d '\r' < "$M/$MAIN_ML" > "$R/frmtmb-wt-rel085/dev/rel085-log/main-ml.txt"
  cmp -s "$R/frmtmb-wt-rel085/dev/rel085-log/main-ml.txt" \
    <(tr -d '\r' < "$R/frmtmb-wt-rel085/$MAIN_ML" |
        head -n "$(grep -c '' "$R/frmtmb-wt-rel085/dev/rel085-log/main-ml.txt")") ||
    { echo "the release tree's $MAIN_ML does not begin with main's"; exit 1; }
fi
# the folders left out by .gitignore alone must be ignored in every tree,
# or `git add -A` would take them
for t in $LANES rel085; do
  for dd in $IGNORED_DIRS; do
    git -C "$R/frmtmb-wt-$t" check-ignore -q "$dd/probe" ||
      { echo "wt-$t: $dd is not gitignored; it would be committed"; exit 1; }
  done
done
declare -A LASTREV=([gratia]=2026-11-30-gratia-short3.md
  [cumse]=2026-11-29-cumse-rereview.md
  [slopecenter]=2026-11-30-slopecenter-short.md
  [parity3]=2026-11-29-parity3-short3.md
  [smoothsd]=2026-11-30-smoothsd-short3.md
  [aldglobal]=2026-11-30-aldglobal-short2.md
  [nlpole]=2026-11-30-nlpole-short5.md
  [quadanchor]=2026-11-30-quadanchor-short3.md)
for l in $LANES; do
  [ -f "$R/frmtmb-wt-rel085/dev/reviews/${LASTREV[$l]}" ] ||
    { echo "no last review of $l in wt-rel085"; exit 1; }
  [ -f "$R/frmtmb-wt-rel085/dev/$l-findings.md" ] ||
    { echo "no findings of $l in wt-rel085"; exit 1; }
done
for f in dev/round-20261122.md dev/rel085-merge.sh dev/rel085-list.sh \
         dev/rel085-release-fix.sh dev/rel085-news.R dev/rel085-backlog.R \
         dev/rel085-log.md "$MAIN_ML"; do
  [ -f "$R/frmtmb-wt-rel085/$f" ] || { echo "no $f in wt-rel085"; exit 1; }
done
# no machine output in any commit
for l in $LANES rel085; do
  lst=$(take_list "$l") || exit 1
  bad=$(printf '%s\n' "$lst" | { grep -E "$OUTDIR" || true; })
  [ -z "$bad" ] || { echo "wt-$l: machine output would be committed:"; echo "$bad"; exit 1; }
done
# The drift guard (0.82.0's release review, major 2). A lane that moved
# after the merge would be committed on its branch and made a parent of a
# release commit whose tree lacks the move; git would then count the
# change as merged, and no later merge would bring it in. So each lane
# must take the number of paths the merge took (dev/rel085-merge.sh, its
# taken list), and every path that one lane alone takes must equal the
# release tree's copy, line endings aside, but the paths the consolidation
# edited after the merge (CONS_EDITS, listed in dev/round-20261122.md).
declare -A MERGED=([gratia]=42 [cumse]=69 [slopecenter]=124 [parity3]=128
  [smoothsd]=76 [aldglobal]=65 [nlpole]=109 [quadanchor]=90)
# DESCRIPTION: lane gratia's Suggests, then the version (rel085-release-fix.sh);
# codemeta.json: regenerated (codemetar); extensions/frmtmb.spatial/NEWS.md:
# rebuilt (dev/rel085-news.R); R/autoscale.R and
# tests/testthat/test-slope-center.R: merge step 2 (slopecenter's text and
# test naming ranef(condVar = TRUE), which parity3 removes);
# dev/upstream-bugs.md: the quantreg entry (the release review, F3);
# man/ranef.Rd: roxygen of the ?ranef sentence on centered fits (F1)
CONS_EDITS=" DESCRIPTION codemeta.json extensions/frmtmb.spatial/NEWS.md
  dev/upstream-bugs.md man/ranef.Rd
  R/autoscale.R tests/testthat/test-slope-center.R "
# lane:path pairs whose lane lines the consolidation rewrote (merge step
# 2, the conflicts of dev/rel085-merge.sh and the readers after it):
# joint_cov_whole() (R/se-reparam.R); the vcov() REML branch, the
# condVar block and re_cov_ctx() (R/methods-fit.R); se_sd_move() beside
# se_sd_on_y_scale() (R/se-check.R); emm_basis()'s held test
# (R/interop.R); the autoscale text of ?frmtmb_control (R/fit.R)
MULTI_EXEMPT=" cumse:R/se-reparam.R slopecenter:R/se-reparam.R
  cumse:R/methods-fit.R slopecenter:R/methods-fit.R parity3:R/methods-fit.R
  slopecenter:R/se-check.R smoothsd:R/se-check.R cumse:R/interop.R
  slopecenter:R/fit.R "
merges_clean() {  # lane path tmpdir: the lane's copy merges into the release copy unchanged
  local rc=0
  git -C "$R/frmtmb-wt-rel085" show "$BASE:$2" 2>/dev/null | tr -d '\r' > "$3/base" || : > "$3/base"
  tr -d '\r' < "$R/frmtmb-wt-rel085/$2" > "$3/rel"
  tr -d '\r' < "$R/frmtmb-wt-$1/$2" > "$3/lane"
  git merge-file -p "$3/rel" "$3/base" "$3/lane" > "$3/out" 2>/dev/null || rc=$?
  [ "$rc" = 0 ] && cmp -s "$3/out" "$3/rel"
}
# When a lane's copy does not merge into the release copy by itself (a
# hunk of another lane sits next to its own, which git merge-file calls
# a conflict), replay the merge as dev/rel085-merge.sh made it: from
# 00c68f48's blob, every lane that takes the path, in merge order. The
# release copy must be what the replay gives.
replays_clean() {  # path lanes tmpdir
  local q rc
  git -C "$R/frmtmb-wt-rel085" show "$BASE:$1" 2>/dev/null | tr -d '\r' > "$3/base" || : > "$3/base"
  cp "$3/base" "$3/cur"
  for q in $LANES; do
    case " $2 " in *" $q "*) ;; *) continue ;; esac
    tr -d '\r' < "$R/frmtmb-wt-$q/$1" > "$3/lane"
    rc=0; git merge-file -q "$3/cur" "$3/base" "$3/lane" 2>/dev/null || rc=$?
    [ "$rc" = 0 ] || return 1
  done
  cmp -s "$3/cur" <(tr -d '\r' < "$R/frmtmb-wt-rel085/$1")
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
  tmp=$(mktemp -d) || return 1
  single=$(printf '%s' "$all" |
             awk 'NF { c[$2]++; w[$2] = $1 } END { for (p in c) if (c[p] == 1) print w[p], p }' |
             sort)
  while read -r l p; do
    [ -n "$p" ] || continue
    nsingle=$((nsingle + 1))
    case "$CONS_EDITS" in *[[:space:]]"$p"[[:space:]]*) continue ;; esac
    if [ ! -e "$R/frmtmb-wt-rel085/$p" ] ||
         ! cmp -s <(tr -d '\r' < "$R/frmtmb-wt-$l/$p") <(tr -d '\r' < "$R/frmtmb-wt-rel085/$p"); then
      echo "DRIFT wt-$l $p: differs from the release tree" >&2
      bad=$((bad + 1))
    fi
  done <<< "$single"
  [ "$bad" = 0 ] || { rm -rf "$tmp"; echo "$bad single-lane paths drifted; re-merge them" >&2; return 1; }
  # A path several lanes take: each lane's copy, merged three-way into the
  # release copy over 00c68f48's blob, must give the release copy back, or
  # the lane holds a change the release tree lacks. NEWS files, the
  # backlog and dev/upstream-bugs.md were merged with --union and rebuilt,
  # and the consolidation rewrote lanes' lines in the pairs of MULTI_EXEMPT.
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
if $DRY; then
  mkdir -p "$R/frmtmb-wt-rel085/dev/rel085-log"
  for l in $LANES rel085; do
    lst=$(take_list "$l") || exit 1
    printf '%s\n' "$lst" | sed "s#^#   #" \
      > "$R/frmtmb-wt-rel085/dev/rel085-log/commit-dry-$l.txt"
    n=$(grep -c '' "$R/frmtmb-wt-rel085/dev/rel085-log/commit-dry-$l.txt")
    left=$(cd "$R/frmtmb-wt-$l" && git ls-files -z --others --exclude-standard | tr '\0' '\n' |
             { grep -E "$OUTDIR" || true; } | sed 's#/[^/]*$#/#' | sort -u | tr '\n' ' ')
    echo "wt-$l: git add would take $n paths; left untracked: ${left:-none}"
  done
  echo "main: its uncommitted paths: ${mst:-none};" \
       "fast-forward to the release commit possible:" \
       "$(git -C "$R/frmtmb" merge-base --is-ancestor "$RELBASE" HEAD && echo yes)"
  after=$(index_sums) || exit 1
  [ "$before" = "$after" ] ||
    { echo "AN INDEX MOVED IN THE DRY RUN"; exit 1; }
  echo "index sha256 of all 10 trees unchanged"
  echo "DRY RUN DONE (no git write, no lock)"
  exit 0
fi
# the paths now staged in a tree, as take_list spells them (plumbing:
# reads the index against HEAD, refreshes nothing)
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
  echo "wt-r85-$n: $(git -C "$R/frmtmb-wt-$n" log --oneline -1) | $(git -C "$R/frmtmb-wt-$n" show --stat --format= HEAD | tail -1)"
}
rec() { echo "Lane record: dev/$1-findings.md; last review: dev/reviews/${LASTREV[$1]}."; }
commit_lane gratia "frmtmb: test-curve-gratia.R against gratia 0.12.1" \
"gratia 0.12.1 changed confint(type = \"simultaneous\") by design: it
holds the other columns at their means and divides by that quantity's
own SE. The test compares against that construction; frm_curve() does
not change. Suggests gratia (>= 0.12.1). $(rec gratia)"
commit_lane cumse "frmtmb: REML standard errors widened to the tier-3 verdict" \
"BREAKING: a REML fit whose threshold or variance direction is not
resolved by the Hessian is measured by the objective and widened to the
se_tier3() verdict; vcov(full = TRUE) and summary() read the repaired
joint covariance; predictions that move along a lost direction get none.
$(rec cumse)"
commit_lane slopecenter "frmtmb: random slopes far from zero centered in the pre-fit" \
"BREAKING: a random slope on a column far from zero is centered exactly
in the pre-fit; the outer Hessian and the joint covariance of the group
effects are taken in the centered coordinates; route (b) reports a fit
at the pre-fit's optimum; marginaleffects get_coef() gives the centered
coefficients. $(rec slopecenter)"
commit_lane parity3 "frmtmb: ranef() and coef() in brms's shape" \
"BREAKING: ranef() and coef() return brms's arrays (levels x Estimate,
Est.Error, quantiles x coefficients); ranef(condVar = ) is refused; the
covstruct expand slot condsd is removed (frmtmb.spatial's car() drops
it); se() beside a latent ar() with cov = FALSE is refused, as brms.
$(rec parity3)"
commit_lane smoothsd "frmtmb: a smooth's sd refit across its boundary" \
"BREAKING: a fit with a smooth runs the optimizer again once for each
smooth's sd moved across its boundary and keeps the higher maximum
(frmtmb_control(smooth_sd_refit = TRUE)); the scale of a component's sd
is the residual's only on the response's location predictors.
$(rec smoothsd)"
commit_lane aldglobal "frmtmb: asym_laplace() and quantile_elf() global checks" \
"BREAKING: the sawtooth scan of quantile_elf() fits and the asym_laplace()
global checks; confint() and the SE clauses follow. $(rec aldglobal)"
commit_lane nlpole "frmtmb: nonlinear poles: jump starts and carried warnings" \
"BREAKING: a nonlinear fit with a pole also starts in each jump gap of
the response and keeps a pole fit by the wall rule; a pole that one or
two rows carry warns (frmtmb_nl_pole_carried, frmtmb_nl_pole_wall);
a nonlinear separation certificate. $(rec nlpole)"
commit_lane quadanchor "frmtmb: quadrature run-off anchored; skew_normal log Phi tails" \
"BREAKING: the stationary escape ranks restarts by their score, pulls
back and holds a run-off at a point the rule tapes, and warns
(frmtmb_quad_runoff, frmtmb_quad_unanchored); skew_normal()'s log Phi
keeps its tails on the tape. $(rec quadanchor)"

REL="$R/frmtmb-wt-rel085"
add_checked rel085
tree=$(git -C "$REL" write-tree)
msg=$(cat <<EOF
Release frmtmb 0.85.0: eight lanes of the round of 2026-11-22

Merges the eight reviewed lanes (gratia, cumse, slopecenter, parity3,
smoothsd, aldglobal, nlpole, quadanchor), all on 00c68f48. frmtmb 0.85.0
(BREAKING). frmtmb.spatial 0.5.1 (car() drops its condsd slot),
frmtmb.sample 0.30.1, frmtmb.ode 0.7.5 and frmtmb.survival 0.4.1 (their
tests read the new ranef() shape) need frmtmb 0.85.0.

The joint covariance readers of ranef(), coef(), emmeans() and summary()
go through the centered sdreport on a centered fit (merge step 2).
dev/machine-library.md: main's record of the ninth library loss, and the
restore's CRAN binaries.

Consolidation: dev/rel085-merge.sh, dev/rel085-news.R,
dev/rel085-backlog.R, dev/rel085-release-fix.sh.

Record: dev/round-20261122.md.

$trailer
EOF
)
ps=(-p "$RELBASE")
for l in $LANES; do ps+=(-p "wt-r85-$l"); done
rel=$(git -C "$REL" commit-tree "$tree" "${ps[@]}" -m "$msg")
echo "release commit: $rel"
git -C "$REL" reset -q "$rel"
echo "wt-rel085 now: $(git -C "$REL" log --oneline -1) | left: $(bash "$REL/dev/rel085-list.sh" "$REL" | wc -l)"
# main's one edit is in the release commit; put main's copy back to HEAD's
# so that the fast-forward can write it
if [ "$mst" = "$MAIN_ML" ]; then
  [ "$(tr -d '\r' < "$M/$MAIN_ML" | sha256sum | cut -d' ' -f1)" = "$MAIN_ML_SHA" ] ||
    { echo "main's $MAIN_ML moved during the run; not fast-forwarding"; exit 1; }
  git -C "$M" checkout -- "$MAIN_ML"
fi
git -C "$M" merge --ff-only -q "$rel"
echo "main now: $(git -C "$M" log --oneline -1)"
