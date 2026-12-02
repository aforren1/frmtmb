#!/usr/bin/env bash
# Commit each lane of the round of 2026-11-30 on its branch, then the
# tested release tree as one merge commit with f4dddeef and the four
# lanes as parents, and fast-forward main. Modeled on dev/rel085-commit.sh.
# NOT RUN by the consolidation: run it only on the user's OK. It pushes
# nothing.
#
#   bash dev/rel086-commit.sh            # commit
#   bash dev/rel086-commit.sh --dry-run  # check the HEADs and list what
#                                        # each commit would take; no
#                                        # git write, no lock taken, and
#                                        # each tree's index sha256 stays
#
# The four lanes are on cdef52b7 (0.85.0), where main moved them on
# 2026-12-01. The release tree and main are on f4dddeef (cdef52b7 plus
# the mitml test fix: DESCRIPTION Suggests and test-pooled-anova.R, which
# no lane touches). Each lane commits its whole tree but the machine
# output that dev/.gitignore lets through: a reviewer's output folder
# (dev/review-*-out*/), a lane's copy of the equivalence survey's output
# (dev/*-equiv-out*/), a reviewer's trial-merge folder
# (dev/review-*-merge/), *.progress and *.done, the Python byte-code
# cache in .github/scripts/__pycache__/, and the reviewers' copies of
# base files of this round (dev/reviews/*-rv-base/ and
# dev/reviews/*-rv-base-*, which dev/rel086-merge.sh skipped). Every
# `git add` here excludes those, and the script stops if one would still
# be taken. The Stan cache and the brms suite (dev/stan-cache/,
# dev/brms-suite/) are left out by .gitignore, which the script checks in
# every tree; they are NOT in the pathspec, because `git add -A` exits 1
# on an exclude pathspec that names an ignored directory although it
# stages the rest (git 2.51.0, dev/rel085-log.md), which stopped the
# first real run of 0.85.0 at its first lane. The release tree carries
# copies of the lanes' records, reviews and evidence scripts
# (dev/rel086-merge.sh).
#
# A lane tree's index may still hold the blob of before the move for a
# path (main moved the lanes by a fast-forward plus a 3-way merge of
# overlapping files). So take_list reads every path against HEAD's tree,
# not the index, and `git add -A` stages the working tree: a path whose
# working copy equals HEAD's blob is then no change, whatever its index
# entry held. The index-based listing of dev/rel085-commit.sh is kept as a
# second, independent list, and must agree where the index equals HEAD.
#
# main's checkout must be clean: the script stops before any write if
# it holds any change.
#
# Resuming after a partial run. The lane commits are made one at a time.
# If the script stops after some of them, those lanes' branches are one
# commit past cdef52b7, and the HEAD checks stop a rerun. Do not reset
# them. For each lane already committed, check `git -C <tree> log
# --oneline -2` (its commit, then cdef52b7) and that bash
# dev/rel086-list.sh <tree> lists nothing but the excluded paths. Then
# run the remaining commit_lane calls and the release block by hand, in
# this file's order: the release commit's parents are f4dddeef and the
# four wt-r86-<lane> branches, whichever run made them. If the release
# commit exists and main did not move, run only
# `git -C <main checkout> merge --ff-only <release commit>`.
#
# The dry run takes no lock and writes nothing in git: its git calls are
# rev-parse, branch --show-current, ls-files, ls-tree, hash-object (no
# -w), show, check-ignore, merge-file on scratch copies and merge-base
# --is-ancestor, under GIT_OPTIONAL_LOCKS=0; never git status or git
# diff, which refresh an index's stat data. It reads the index's sha256
# of every tree before and after, and stops if one moved. It writes its
# lists to dev/rel086-log/commit-dry-<tree>.txt.
set -eu
# a failing git or filter inside a pipeline fails the pipeline, so a
# list built from one is never silently short
set -o pipefail
export GIT_OPTIONAL_LOCKS=0
R=/c/Users/adf44/source/r
BASE=cdef52b7
RELBASE=f4dddeef
DRY=false
[ "${1:-}" = --dry-run ] && DRY=true
trailer="Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
LANES="smallsilent ordmix drawlaw gp"
SPEC=(-- . ':(exclude,glob)dev/review-*-out*/**' ':(exclude,glob)dev/*-equiv-out*/**'
      ':(exclude,glob)dev/review-*-merge/**'
      ':(exclude,glob)dev/*.progress' ':(exclude,glob)dev/*.done'
      ':(exclude,glob).github/scripts/__pycache__/**'
      ':(exclude,glob)dev/reviews/*-rv-base/**'
      ':(exclude,glob)dev/reviews/*-rv-base-*')
# the two gitignored folders the pathspec does not name (see the header)
IGNORED_DIRS="dev/stan-cache dev/brms-suite"
OUTDIR='^(dev/(review-[^/]*-out[^/]*/|[^/]*-equiv-out[^/]*/|review-[^/]*-merge/|reviews/[^/]*-rv-base/|reviews/[^/]*-rv-base-[^/]*$|stan-cache/|brms-suite/|[^/]*\.progress$|[^/]*\.done$)|\.github/scripts/__pycache__/)'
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
EXCLRE='^(dev/review-[^/]*-out[^/]*/|dev/[^/]*-equiv-out[^/]*/|dev/review-[^/]*-merge/|dev/[^/]*\.progress$|dev/[^/]*\.done$|\.github/scripts/__pycache__/|dev/reviews/[^/]*-rv-base/|dev/reviews/[^/]*-rv-base-[^/]*$)'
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
  for t in frmtmb $(for l in $LANES rel086; do printf 'frmtmb-wt-%s ' "$l"; done); do
    sha256sum "$(git -C "$R/$t" rev-parse --path-format=absolute --git-path index)" ||
      { echo "$t: no index to read" >&2; return 1; }
  done
}
# read before the first git call on any tree, so that the dry run's
# "unchanged" covers every read the script makes
before=$(index_sums) || exit 1
for l in $LANES; do
  [ "$(git -C "$R/frmtmb-wt-$l" rev-parse --short=8 HEAD)" = "$BASE" ] ||
    { echo "wt-r86-$l is not on $BASE"; exit 1; }
  [ "$(git -C "$R/frmtmb-wt-$l" branch --show-current)" = "wt-r86-$l" ] ||
    { echo "frmtmb-wt-$l is not on branch wt-r86-$l"; exit 1; }
done
[ "$(git -C "$R/frmtmb-wt-rel086" rev-parse --short=8 HEAD)" = "$RELBASE" ] ||
  { echo "wt-rel086 is not on $RELBASE"; exit 1; }
[ "$(git -C "$R/frmtmb-wt-rel086" branch --show-current)" = wt-rel086 ] ||
  { echo "frmtmb-wt-rel086 is not on branch wt-rel086"; exit 1; }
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
[ -z "$mst" ] || { echo "main has uncommitted changes; not fast-forwarding:"; echo "$mst"; exit 1; }
# the folders left out by .gitignore alone must be ignored in every tree,
# or `git add -A` would take them
for t in $LANES rel086; do
  for dd in $IGNORED_DIRS; do
    git -C "$R/frmtmb-wt-$t" check-ignore -q "$dd/probe" ||
      { echo "wt-$t: $dd is not gitignored; it would be committed"; exit 1; }
  done
done
declare -A LASTREV=([smallsilent]=2026-11-30-smallsilent-short.md
  [ordmix]=2026-11-30-ordmix-short.md
  [drawlaw]=2026-11-30-drawlaw-short2.md
  [gp]=2026-12-01-gp-short4.md)
for l in $LANES; do
  [ -f "$R/frmtmb-wt-rel086/dev/reviews/${LASTREV[$l]}" ] ||
    { echo "no last review of $l in wt-rel086"; exit 1; }
  [ -f "$R/frmtmb-wt-rel086/dev/$l-findings.md" ] ||
    { echo "no findings of $l in wt-rel086"; exit 1; }
done
for f in dev/round-20261130.md dev/rel086-merge.sh dev/rel086-list.sh \
         dev/rel086-release-fix.sh dev/rel086-backlog.pl dev/rel086-log.md; do
  [ -f "$R/frmtmb-wt-rel086/$f" ] || { echo "no $f in wt-rel086"; exit 1; }
done
# no machine output in any commit
for l in $LANES rel086; do
  lst=$(take_list "$l") || exit 1
  bad=$(printf '%s\n' "$lst" | { grep -E "$OUTDIR" || true; })
  [ -z "$bad" ] || { echo "wt-$l: machine output would be committed:"; echo "$bad"; exit 1; }
done
# The drift guard (0.82.0's release review, major 2). A lane that moved
# after the merge would be committed on its branch and made a parent of a
# release commit whose tree lacks the move; git would then count the
# change as merged, and no later merge would bring it in. So each lane
# must take the number of paths the merge took (dev/rel086-merge.sh, its
# taken list), and every path that one lane alone takes must equal the
# release tree's copy, line endings aside, but the paths the consolidation
# edited after the merge (CONS_EDITS, listed in dev/round-20261130.md).
declare -A MERGED=([smallsilent]=66 [ordmix]=69 [drawlaw]=64 [gp]=87)
# single-lane paths the consolidation edited after the merge, all after
# the release review (dev/reviews/2026-12-02-rel086-fix.md): the
# "through 0.84.0" comments (L3) and the M1 test
CONS_EDITS=" R/ce-levels.R R/conditional-effects.R
  tests/testthat/test-gp-exact-white.R "
# lane:path pairs whose lane lines the consolidation rewrote (every
# multi-lane file merged clean, dev/rel086-log/merge/conflicts.txt; after
# the release review, L3 changed a comment line of ordmix in
# R/families.R and of drawlaw in R/predict-brms.R)
MULTI_EXEMPT=" ordmix:R/families.R drawlaw:R/predict-brms.R "
merges_clean() {  # lane path tmpdir: the lane's copy merges into the release copy unchanged
  local rc=0
  git -C "$R/frmtmb-wt-rel086" show "$BASE:$2" 2>/dev/null | tr -d '\r' > "$3/base" || : > "$3/base"
  tr -d '\r' < "$R/frmtmb-wt-rel086/$2" > "$3/rel"
  tr -d '\r' < "$R/frmtmb-wt-$1/$2" > "$3/lane"
  git merge-file -p "$3/rel" "$3/base" "$3/lane" > "$3/out" 2>/dev/null || rc=$?
  [ "$rc" = 0 ] && cmp -s "$3/out" "$3/rel"
}
# When a lane's copy does not merge into the release copy by itself (a
# hunk of another lane sits next to its own, which git merge-file calls
# a conflict), replay the merge as dev/rel086-merge.sh made it: from
# cdef52b7's blob, every lane that takes the path, in merge order. The
# release copy must be what the replay gives.
replays_clean() {  # path lanes tmpdir
  local q rc
  git -C "$R/frmtmb-wt-rel086" show "$BASE:$1" 2>/dev/null | tr -d '\r' > "$3/base" || : > "$3/base"
  cp "$3/base" "$3/cur"
  for q in $LANES; do
    case " $2 " in *" $q "*) ;; *) continue ;; esac
    tr -d '\r' < "$R/frmtmb-wt-$q/$1" > "$3/lane"
    rc=0; git merge-file -q "$3/cur" "$3/base" "$3/lane" 2>/dev/null || rc=$?
    [ "$rc" = 0 ] || return 1
  done
  cmp -s "$3/cur" <(tr -d '\r' < "$R/frmtmb-wt-rel086/$1")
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
  tmp=$(mktemp -d "$R/frmtmb-wt-rel086/dev/rel086-log/drift.XXXXXX") || return 1
  single=$(printf '%s' "$all" |
             awk 'NF { c[$2]++; w[$2] = $1 } END { for (p in c) if (c[p] == 1) print w[p], p }' |
             sort)
  while read -r l p; do
    [ -n "$p" ] || continue
    nsingle=$((nsingle + 1))
    case "$CONS_EDITS" in *[[:space:]]"$p"[[:space:]]*) continue ;; esac
    if [ ! -e "$R/frmtmb-wt-rel086/$p" ] ||
         ! cmp -s <(tr -d '\r' < "$R/frmtmb-wt-$l/$p") <(tr -d '\r' < "$R/frmtmb-wt-rel086/$p"); then
      echo "DRIFT wt-$l $p: differs from the release tree" >&2
      bad=$((bad + 1))
    fi
  done <<< "$single"
  [ "$bad" = 0 ] || { rm -rf "$tmp"; echo "$bad single-lane paths drifted; re-merge them" >&2; return 1; }
  # A path several lanes take: each lane's copy, merged three-way into the
  # release copy over cdef52b7's blob, must give the release copy back, or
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
  echo "drift guard: 4 lane counts as merged; $nsingle single-lane paths equal the release tree (consolidation edits aside); $nmulti multi-lane lane-path pairs merge into the release copy unchanged, $nreplay of them by a replay of the merge ($nexempt exempt)"
}
drift_check || exit 1
# the release tree takes the count dev/round-20261130.md records, so that
# nothing new (a reviewer's scratch, a stray file) rides into the release
# commit unseen (release review of 0.86.0, L7)
REL_PATHS=378
lst=$(take_list rel086) || exit 1
n=$(printf '%s\n' "$lst" | grep -c .)
[ "$n" = "$REL_PATHS" ] ||
  { echo "wt-rel086: takes $n paths, the record expects $REL_PATHS"; exit 1; }
echo "wt-rel086: takes $n paths, as the record expects"
if $DRY; then
  mkdir -p "$R/frmtmb-wt-rel086/dev/rel086-log"
  for l in $LANES rel086; do
    lst=$(take_list "$l") || exit 1
    printf '%s\n' "$lst" | sed "s#^#   #" \
      > "$R/frmtmb-wt-rel086/dev/rel086-log/commit-dry-$l.txt"
    n=$(grep -c '' "$R/frmtmb-wt-rel086/dev/rel086-log/commit-dry-$l.txt")
    left=$(cd "$R/frmtmb-wt-$l" && git ls-files -z --others --exclude-standard | tr '\0' '\n' |
             { grep -E "$OUTDIR" || true; } | sed 's#/[^/]*$#/#' | sort -u | tr '\n' ' ')
    echo "wt-$l: git add would take $n paths; left untracked: ${left:-none}"
  done
  echo "main: clean; fast-forward to the release commit possible:" \
       "$(git -C "$R/frmtmb" merge-base --is-ancestor "$RELBASE" HEAD && echo yes)"
  after=$(index_sums) || exit 1
  [ "$before" = "$after" ] ||
    { echo "AN INDEX MOVED IN THE DRY RUN"; exit 1; }
  echo "index sha256 of all 6 trees unchanged"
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
  echo "wt-r86-$n: $(git -C "$R/frmtmb-wt-$n" log --oneline -1) | $(git -C "$R/frmtmb-wt-$n" show --stat --format= HEAD | tail -1)"
}
rec() { echo "Lane record: dev/$1-findings.md; last review: dev/reviews/${LASTREV[$1]}."; }
commit_lane smallsilent "frmtmb: GEV and Frechet tails, anova() same data, boot band" \
"The tape-safe minimum and maximum keep their bound far out
(gen_extreme_value() log density); the log survivor of
gen_extreme_value() and frechet() is -w past w = 600. BREAKING: anova()
refuses fits whose likelihoods read other cens() codes, interval ends or
weights(); conditional_effects(band = \"boot\") at an observed level
redraws the term and adds its prediction error. $(rec smallsilent)"
commit_lane ordmix "frmtmb: weights below 1 scale the objective; ordinal mixture checks" \
"BREAKING: a fit whose positive weights have a mean below 1 optimizes
the objective divided by that mean. An ordinal mixture whose SE check
waits tests its thresholds at the first SE use; the gap floor is 1e-60;
the SE warning names a lost threshold of another component.
$(rec ordmix)"
commit_lane drawlaw "frmtmb: predict() draw law: narrowing and a per-fit pool" \
"BREAKING: where only variance-component directions fire the draw check,
the draws are narrowed on the steep side of that direction; where
predict() reweights, the log-likelihood is evaluated once per fit on a
pool of 4000 proposals. $(rec drawlaw)"
commit_lane gp "frmtmb: gp() profile start, white limit, names, influence" \
"BREAKING: an exact gp() beside a predictor of another parameter gets a
second start from the profile of its length scale; a length scale at
the white limit is a boundary fit (frmtmb_gp_white); separated fits get
the basis warning; influence() keeps the field's scale; REML and profile
predict() draw the field at its mode; repeated gp() terms get brms's
names. $(rec gp)"

REL="$R/frmtmb-wt-rel086"
add_checked rel086
tree=$(git -C "$REL" write-tree)
msg=$(cat <<EOF
Release frmtmb 0.86.0: four lanes of the round of 2026-11-30

Merges the four reviewed lanes (smallsilent, ordmix, drawlaw, gp), all
on cdef52b7, onto f4dddeef. frmtmb 0.86.0 (BREAKING). No extension
changed; their versions stay.

re_centered_exact() asks that K has the joint precision's dimensions and
that Qc factors (the 0.85.0 short checks, L3 and N1). After the release
review (dev/reviews/2026-12-02-rel086.md): the pre-fit covariance of an
autoscale-centered fit applies an exact gp()'s white limit (M1).

Consolidation: dev/rel086-merge.sh, dev/rel086-backlog.pl,
dev/rel086-release-fix.sh.

Record: dev/round-20261130.md.

$trailer
EOF
)
ps=(-p "$RELBASE")
for l in $LANES; do ps+=(-p "wt-r86-$l"); done
rel=$(git -C "$REL" commit-tree "$tree" "${ps[@]}" -m "$msg")
echo "release commit: $rel"
git -C "$REL" reset -q "$rel"
echo "wt-rel086 now: $(git -C "$REL" log --oneline -1) | left: $(bash "$REL/dev/rel086-list.sh" "$REL" | wc -l)"
git -C "$M" merge --ff-only -q "$rel"
echo "main now: $(git -C "$M" log --oneline -1)"
