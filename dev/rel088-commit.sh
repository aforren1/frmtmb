#!/usr/bin/env bash
# Commit each lane of the round of 2026-12-05 on its
# branch, then the tested release tree as one merge commit with 259949fc
# and the ten lanes as parents, and fast-forward main. Modeled on
# dev/rel087-commit.sh. NOT RUN by the consolidation: run it only on the
# user's OK. It pushes nothing.
#
#   bash dev/rel088-commit.sh            # commit
#   bash dev/rel088-commit.sh --dry-run  # check the HEADs and list what
#                                        # each commit would take; no
#                                        # git write, no lock taken, and
#                                        # each tree's index sha256 stays
#
# The ten lanes, the release tree and main are all on 259949fc (0.87.1
# plus the dev/ cleanup). Each lane commits its whole tree
# but the machine output that dev/.gitignore lets through: a reviewer's
# output folder (dev/review-*-out*/), a lane's copy of the equivalence
# survey's output (dev/*-equiv-out*/), a reviewer's trial-merge folder
# (dev/review-*-merge/), *.progress and *.done, the Python byte-code
# cache in .github/scripts/__pycache__/, and the reviewers' copies of
# base files (dev/reviews/*-rv-base/ and dev/reviews/*-rv-base-*, which
# dev/rel088-merge.sh skipped: lane cox's dev/reviews/cox-rv-base/), and
# the key-table outputs (dev/rel088-kt/out/, whose .tsv files no ignore
# rule covers). Every
# `git add` here excludes those, and the script stops if one would still
# be taken. The Stan cache and the brms suite (dev/stan-cache/,
# dev/brms-suite/) are left out by .gitignore, which the script checks in
# every tree; they are NOT in the pathspec, because `git add -A` exits 1
# on an exclude pathspec that names an ignored directory although it
# stages the rest (git 2.51.0, dev/rel085-log.md). The release tree
# carries copies of the lanes' records, reviews and evidence scripts
# (dev/rel088-merge.sh).
#
# take_list reads every path against HEAD's tree, not the index, and
# `git add -A` stages the working tree: a path whose working copy equals
# HEAD's blob is then no change, whatever its index entry held. The
# index-based listing of dev/rel085-commit.sh is kept as a second,
# independent list, and must agree where the index equals HEAD.
#
# main's checkout must be clean: any change stops the script before
# any write.
#
# Resuming after a partial run. The lane commits are made one at a time.
# If the script stops after some of them, those lanes' branches are one
# commit past 259949fc, and the HEAD checks stop a rerun. Do not reset
# them. For each lane already committed, check `git -C <tree> log
# --oneline -2` (its commit, then 259949fc) and that bash
# dev/rel088-list.sh <tree> lists nothing but the excluded paths. Then
# run the remaining commit_lane calls and the release block by hand, in
# this file's order: the release commit's parents are 259949fc and the
# ten wt-r88-<lane> branches, whichever run made them. If the release
# commit exists and main did not move, run only
# `git -C <main checkout> merge --ff-only <release commit>`.
#
# The dry run takes no lock and writes nothing in git: its git calls are
# rev-parse, branch --show-current, ls-files, ls-tree, hash-object (no
# -w), show, check-ignore, merge-file on scratch copies and merge-base
# --is-ancestor, under GIT_OPTIONAL_LOCKS=0; never git status or git
# diff, which refresh an index's stat data. It reads the index's sha256
# of every tree before and after, and stops if one moved. It writes its
# lists to dev/rel088-log/commit-dry-<tree>.txt.
set -eu
# a failing git or filter inside a pipeline fails the pipeline, so a
# list built from one is never silently short
set -o pipefail
export GIT_OPTIONAL_LOCKS=0
R=/c/Users/adf44/source/r
BASE=259949fc
RELBASE=259949fc
DRY=false
[ "${1:-}" = --dry-run ] && DRY=true
trailer="Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
LANES="port224 compoisk parity4 aldglobal2 gpjoint slopes2 nlpole2 gpdraw silent3 seremeas"
SPEC=(-- . ':(exclude,glob)dev/review-*-out*/**' ':(exclude,glob)dev/*-equiv-out*/**'
      ':(exclude,glob)dev/review-*-merge/**'
      ':(exclude,glob)dev/*.progress' ':(exclude,glob)dev/*.done'
      ':(exclude,glob).github/scripts/__pycache__/**'
      ':(exclude,glob)dev/reviews/*-rv-base/**'
      ':(exclude,glob)dev/reviews/*-rv-base-*'
      ':(exclude,glob)dev/rel088-kt/out/**'
      ':(exclude,glob)dev/rel088-kt/cost2/out/**'
      ':(exclude,glob)dev/release/*-files/**'
      ':(exclude,glob)dev/release/*-sessions/**')
# the two gitignored folders the pathspec does not name (see the header)
IGNORED_DIRS="dev/stan-cache dev/brms-suite"
OUTDIR='^(dev/(rel088-kt/out/|rel088-kt/cost2/out/|release/[^/]*-files/|release/[^/]*-sessions/|review-[^/]*-out[^/]*/|[^/]*-equiv-out[^/]*/|review-[^/]*-merge/|reviews/[^/]*-rv-base/|reviews/[^/]*-rv-base-[^/]*$|stan-cache/|brms-suite/|[^/]*\.progress$|[^/]*\.done$)|\.github/scripts/__pycache__/)'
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
EXCLRE='^(dev/rel088-kt/out/|dev/rel088-kt/cost2/out/|dev/release/[^/]*-files/|dev/release/[^/]*-sessions/|dev/review-[^/]*-out[^/]*/|dev/[^/]*-equiv-out[^/]*/|dev/review-[^/]*-merge/|dev/[^/]*\.progress$|dev/[^/]*\.done$|\.github/scripts/__pycache__/|dev/reviews/[^/]*-rv-base/|dev/reviews/[^/]*-rv-base-[^/]*$)'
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
  for t in frmtmb $(for l in $LANES rel088; do printf 'frmtmb-wt-%s ' "$l"; done); do
    sha256sum "$(git -C "$R/$t" rev-parse --path-format=absolute --git-path index)" ||
      { echo "$t: no index to read" >&2; return 1; }
  done
}
# read before the first git call on any tree, so that the dry run's
# "unchanged" covers every read the script makes
before=$(index_sums) || exit 1
for l in $LANES; do
  [ "$(git -C "$R/frmtmb-wt-$l" rev-parse --short=8 HEAD)" = "$BASE" ] ||
    { echo "wt-r88-$l is not on $BASE"; exit 1; }
  [ "$(git -C "$R/frmtmb-wt-$l" branch --show-current)" = "wt-r88-$l" ] ||
    { echo "frmtmb-wt-$l is not on branch wt-r88-$l"; exit 1; }
done
[ "$(git -C "$R/frmtmb-wt-rel088" rev-parse --short=8 HEAD)" = "$RELBASE" ] ||
  { echo "wt-rel088 is not on $RELBASE"; exit 1; }
[ "$(git -C "$R/frmtmb-wt-rel088" branch --show-current)" = wt-rel088 ] ||
  { echo "frmtmb-wt-rel088 is not on branch wt-rel088"; exit 1; }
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
for t in $LANES rel088; do
  for dd in $IGNORED_DIRS; do
    git -C "$R/frmtmb-wt-$t" check-ignore -q "$dd/probe" ||
      { echo "wt-$t: $dd is not gitignored; it would be committed"; exit 1; }
  done
done
# each lane's review, whose last section (short check or fix-round
# check) holds its last verdict, FIX for all ten, each fix round done
declare -A LASTREV=([port224]=2026-12-06-port224.md [compoisk]=2026-12-06-compoisk.md
  [parity4]=2026-12-06-parity4.md [aldglobal2]=2026-12-06-aldglobal2.md
  [gpjoint]=2026-12-06-gpjoint.md [slopes2]=2026-12-06-slopes2.md
  [nlpole2]=2026-12-06-nlpole2.md [gpdraw]=2026-12-06-gpdraw.md
  [silent3]=2026-12-06-silent3.md [seremeas]=2026-12-06-seremeas.md)
for l in $LANES; do
  [ -f "$R/frmtmb-wt-rel088/dev/reviews/${LASTREV[$l]}" ] ||
    { echo "no last review of $l in wt-rel088"; exit 1; }
  [ -f "$R/frmtmb-wt-rel088/dev/$l-findings.md" ] ||
    { echo "no findings of $l in wt-rel088"; exit 1; }
done
for f in dev/round-20261205.md dev/rel088-merge.sh dev/rel088-list.sh \
         dev/rel088-remerge.sh dev/rel088-msg.sh dev/rel088-log.md; do
  [ -f "$R/frmtmb-wt-rel088/$f" ] || { echo "no $f in wt-rel088"; exit 1; }
done
# no machine output in any commit
for l in $LANES rel088; do
  lst=$(take_list "$l") || exit 1
  bad=$(printf '%s\n' "$lst" | { grep -E "$OUTDIR" || true; })
  [ -z "$bad" ] || { echo "wt-$l: machine output would be committed:"; echo "$bad"; exit 1; }
done
# The drift guard (0.82.0's release review, major 2). A lane that moved
# after the merge would be committed on its branch and made a parent of a
# release commit whose tree lacks the move; git would then count the
# change as merged, and no later merge would bring it in. So each lane
# must take the number of paths the merge took (dev/rel088-merge.sh, its
# taken list), and every path that one lane alone takes must equal the
# release tree's copy, line endings aside, but the paths the consolidation
# edited after the merge (CONS_EDITS, listed in dev/round-20261205.md).
declare -A MERGED=([port224]=55 [compoisk]=74 [parity4]=82 [aldglobal2]=82
  [gpjoint]=73 [slopes2]=61 [nlpole2]=62 [gpdraw]=45 [silent3]=67 [seremeas]=109)
# single-lane paths the consolidation edited after the merge
# (dev/round-20261205.md, "Consolidation edits"): the alias test added to
# silent3's test-se-lost-re-predict.R, port224's test name shortened, and
# the extension NEWS headings (eam and learn silent3's, sample parity4's)
# and, after the merge of lane routeb, the cost edit of gpjoint's R/sugar.R
# help and routeb's changes to seremeas's man/diagnose.Rd and slopes2's
# test-slope-center.R (its commit follows the release commit), and the
# man pages roxygen writes from the cost edits (refit.Rd, frmtmb_control.Rd), and
# the release review's cost and multiplier edits of 2026-12-08 in
# aldglobal2's R/families-quantile.R and gpjoint's R/gp-by.R, with their pages
CONS_EDITS="  tests/testthat/test-se-lost-re-predict.R tests/testthat/test-cens-trunc.R extensions/frmtmb.eam/NEWS.md extensions/frmtmb.learn/NEWS.md extensions/frmtmb.sample/NEWS.md R/sugar.R man/diagnose.Rd tests/testthat/test-slope-center.R man/refit.Rd man/frmtmb_control.Rd R/families-quantile.R man/quantile_elf.Rd R/gp-by.R man/frmtmb-gp.Rd man/predict.frmtmb_fit.Rd "
# lane:path pairs whose lane lines the consolidation rewrote, so neither
# the lane's copy nor a replay of the merge gives the release copy
# (dev/round-20261205.md): R/predict.R, where jcs_alias_add() changes
# silent3's re_alias_null(); R/fit.R, the hand-resolved signature of
# fit_assembled() (gpjoint, slopes2) and gp_relin in slopes2's recursive call
# and, after routeb's merge, the cost edits in gpjoint's lines of
# R/bootstrap.R, compoisk's of R/families.R and slopes2's of R/autoscale.R
# (which routeb also changes), and seremeas's R/se-check.R, where routeb's
# insertion sits next to seremeas's lines; routeb_check() covers both;
# and aldglobal2's R/families.R, whose quantile cost lines the release
# review's F3 edit (#' lines only); and gpdraw's R/predict-brms.R and aldglobal2's
# R/bootstrap.R, whose cost lines the merged-build remeasure edits (#' lines)
MULTI_EXEMPT="  silent3:R/predict.R gpjoint:R/fit.R slopes2:R/fit.R gpjoint:R/bootstrap.R compoisk:R/families.R slopes2:R/autoscale.R seremeas:R/se-check.R aldglobal2:R/families.R gpdraw:R/predict-brms.R aldglobal2:R/bootstrap.R "
merges_clean() {  # lane path tmpdir: the lane's copy merges into the release copy unchanged
  local rc=0
  git -C "$R/frmtmb-wt-rel088" show "$BASE:$2" 2>/dev/null | tr -d '\r' > "$3/base" || : > "$3/base"
  tr -d '\r' < "$R/frmtmb-wt-rel088/$2" > "$3/rel"
  tr -d '\r' < "$R/frmtmb-wt-$1/$2" > "$3/lane"
  git merge-file -p "$3/rel" "$3/base" "$3/lane" > "$3/out" 2>/dev/null || rc=$?
  [ "$rc" = 0 ] && cmp -s "$3/out" "$3/rel"
}
# When a lane's copy does not merge into the release copy by itself (a
# hunk of another lane sits next to its own, which git merge-file calls
# a conflict), replay the merge as dev/rel088-merge.sh made it: from
# 259949fc's blob, every lane that takes the path, in merge order. The
# release copy must be what the replay gives.
replays_clean() {  # path lanes tmpdir
  local q rc
  git -C "$R/frmtmb-wt-rel088" show "$BASE:$1" 2>/dev/null | tr -d '\r' > "$3/base" || : > "$3/base"
  cp "$3/base" "$3/cur"
  for q in $LANES; do
    case " $2 " in *" $q "*) ;; *) continue ;; esac
    tr -d '\r' < "$R/frmtmb-wt-$q/$1" > "$3/lane"
    rc=0; git merge-file -q "$3/cur" "$3/base" "$3/lane" 2>/dev/null || rc=$?
    [ "$rc" = 0 ] || return 1
  done
  cmp -s "$3/cur" <(tr -d '\r' < "$R/frmtmb-wt-rel088/$1")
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
  tmp=$(mktemp -d "$R/frmtmb-wt-rel088/dev/rel088-log/drift.XXXXXX") || return 1
  single=$(printf '%s' "$all" |
             awk 'NF { c[$2]++; w[$2] = $1 } END { for (p in c) if (c[p] == 1) print w[p], p }' |
             sort)
  while read -r l p; do
    [ -n "$p" ] || continue
    nsingle=$((nsingle + 1))
    case "$CONS_EDITS" in *[[:space:]]"$p"[[:space:]]*) continue ;; esac
    if [ ! -e "$R/frmtmb-wt-rel088/$p" ] ||
         ! cmp -s <(tr -d '\r' < "$R/frmtmb-wt-$l/$p") <(tr -d '\r' < "$R/frmtmb-wt-rel088/$p"); then
      echo "DRIFT wt-$l $p: differs from the release tree" >&2
      bad=$((bad + 1))
    fi
  done <<< "$single"
  [ "$bad" = 0 ] || { rm -rf "$tmp"; echo "$bad single-lane paths drifted; re-merge them" >&2; return 1; }
  # A path several lanes take: each lane's copy, merged three-way into the
  # release copy over 259949fc's blob, must give the release copy back, or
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
  echo "drift guard: 10 lane counts as merged; $nsingle single-lane paths equal the release tree (consolidation edits aside); $nmulti multi-lane lane-path pairs merge into the release copy unchanged, $nreplay of them by a replay of the merge ($nexempt exempt)"
}
drift_check || exit 1
# the release tree takes the count dev/round-20261205.md records, so that
# nothing new (a reviewer's scratch, a stray file) rides into the release
# commit unseen (release review of 0.86.0, L7)
REL_PATHS=875
lst=$(take_list rel088) || exit 1
n=$(printf '%s\n' "$lst" | grep -c .)
[ "$n" = "$REL_PATHS" ] ||
  { echo "wt-rel088: takes $n paths, the record expects $REL_PATHS"; exit 1; }
echo "wt-rel088: takes $n paths, as the record expects"
# Lane routeb ran on a plain copy of the release tree (no git) after the
# ten-lane build, and its change is merged into the release tree. Its
# commit follows the release commit and holds exactly its paths: its
# eight files, the 37 scripts its record and review cite, and the two. The release commit
# holds the eight files as routeb found them (dev/rel088-preroutb.sh
# rebuilt them; dev/rel088-log/preroutb/), with the consolidation's cost
# edits where those touch them (dev/rel088-log/preroutb-rel/). The guard:
# each script equals routeb's and is new; for each file, the lines routeb
# changed against its base are the lines the release tree changes against
# the release commit's copy, so the second commit is routeb's change and
# nothing else but the recorded hunks below (EXTRA_PATHS).
RB="$R/frmtmb-wt-routeb"
RB_PATHS="NEWS.md R/autoscale.R R/confint.R R/fit.R R/se-check.R man/diagnose.Rd dev/test-backlog.md tests/testthat/test-slope-center.R"
RB_SCRIPTS="dev/routeb-bndcost.R dev/routeb-check.sh dev/routeb-clampulp.R
  dev/routeb-designs.R dev/routeb-final.sh dev/routeb-final2.sh
  dev/routeb-grid.R dev/routeb-gridcmp.R dev/routeb-gridprobe.sh
  dev/routeb-install.sh dev/routeb-lme4chk.R dev/routeb-measure.sh
  dev/routeb-ms.R dev/routeb-mscost.R dev/routeb-mscostsum.R
  dev/routeb-mssum.R dev/routeb-priorobj.R dev/routeb-r.sh
  dev/routeb-readers.R dev/routeb-refrun.sh dev/routeb-remeasure.sh
  dev/routeb-remlconst.R dev/routeb-revert.R dev/routeb-review-diag.R
  dev/routeb-review-misc.R dev/routeb-review-probe.R dev/routeb-review-reml.R
  dev/routeb-review-room.R dev/routeb-review-short.R dev/routeb-review-why.R
  dev/routeb-rowcmp.R dev/routeb-rox.R dev/routeb-startsgap.R dev/routeb-tmp.R
  dev/routeb-twinse.R dev/routeb-ulp.R dev/routeb-ulprun.sh"
# routeb's record and review, committed with its change (the release review
# of 2026-12-08, F2): the review byte-equal to routeb's, renamed; the record
# routeb's but for its citation of the review's new path
RB_RECORDS="dev/routeb-findings.md dev/reviews/2026-12-07-routeb.md"
RB_CITE='< Review: `dev/routeb-review-2026-12-07.md`. Build f2 holds every change
> Review: `dev/reviews/2026-12-07-routeb.md`. Build f2 holds every change'
PRE="$R/frmtmb-wt-rel088/dev/rel088-log/preroutb"
PREREL="$R/frmtmb-wt-rel088/dev/rel088-log/preroutb-rel"
# The routeb commit also carries one consolidation hunk in each of these:
# slopes2's "256 of 256" own-start fits bit for bit, which is 251 of 256
# once routeb's boundary route takes 5 of them (main, 2026-12-08: the final
# NEWS is true of the final tree; the release commit keeps 256 of 256,
# true there). Each hunk is recorded as the diff of the release tree
# against its copy before the edit (dev/rel088-log/preroutb-extra/), and
# that copy must carry routeb's change alone.
EXTRA_PATHS="NEWS.md R/autoscale.R"
EXTRA="$R/frmtmb-wt-rel088/dev/rel088-log/preroutb-extra"
routeb_check() {
  local p a b
  [ -f "$RB/dev/routeb-findings.md" ] || { echo "no routeb findings" >&2; return 1; }
  for p in $RB_SCRIPTS; do
    cmp -s <(tr -d '\r' < "$RB/$p") <(tr -d '\r' < "$R/frmtmb-wt-rel088/$p") ||
      { echo "ROUTEB $p differs from routeb's" >&2; return 1; }
    ! git -C "$R/frmtmb-wt-rel088" cat-file -e "HEAD:$p" 2>/dev/null ||
      { echo "ROUTEB $p is in HEAD already" >&2; return 1; }
  done
  # the records: both new; the review routeb's byte for byte (LF), renamed;
  # the record routeb's but for the one line that cites the review's path
  for p in $RB_RECORDS; do
    ! git -C "$R/frmtmb-wt-rel088" cat-file -e "HEAD:$p" 2>/dev/null ||
      { echo "ROUTEB $p is in HEAD already" >&2; return 1; }
  done
  cmp -s <(tr -d '\r' < "$RB/dev/routeb-review-2026-12-07.md") \
         <(tr -d '\r' < "$R/frmtmb-wt-rel088/dev/reviews/2026-12-07-routeb.md") ||
    { echo "ROUTEB the review differs from routeb's" >&2; return 1; }
  [ "$(diff <(tr -d '\r' < "$RB/dev/routeb-findings.md") \
             <(tr -d '\r' < "$R/frmtmb-wt-rel088/dev/routeb-findings.md") |
        { grep -E '^[<>]' || true; })" = "$RB_CITE" ] ||
    { echo "ROUTEB the record differs from routeb's by more than the review's path" >&2; return 1; }
  for p in $RB_PATHS; do
    [ -f "$PRE/$p" ] && [ -f "$PREREL/$p" ] || { echo "ROUTEB no base copy of $p" >&2; return 1; }
    a=$(diff "$PRE/$p" <(tr -d '\r' < "$RB/$p") | { grep -E '^[<>]' || true; })
    case " $EXTRA_PATHS " in
      *" $p "*)
        # the release tree is its pre-edit copy plus the recorded hunk
        # exactly, and that copy carries routeb's change alone
        [ -f "$EXTRA/base/$p" ] && [ -f "$EXTRA/$p.diff" ] ||
          { echo "ROUTEB no extra-hunk record of $p" >&2; return 1; }
        cmp -s "$EXTRA/$p.diff" <(diff "$EXTRA/base/$p" <(tr -d '\r' < "$R/frmtmb-wt-rel088/$p")) ||
          { echo "ROUTEB $p: the release tree differs from its pre-edit copy by more than the recorded hunk" >&2; return 1; }
        b=$(diff "$PREREL/$p" "$EXTRA/base/$p" | { grep -E '^[<>]' || true; }) ;;
      *)
        b=$(diff "$PREREL/$p" <(tr -d '\r' < "$R/frmtmb-wt-rel088/$p") | { grep -E '^[<>]' || true; }) ;;
    esac
    [ -n "$a" ] && [ "$a" = "$b" ] ||
      { echo "ROUTEB $p: the release tree's change against the release commit's copy is not routeb's" >&2; return 1; }
  done
  echo "routeb guard: $(echo $RB_SCRIPTS | wc -w) scripts equal routeb's and new; the record and the review checked; 8 paths change by routeb's lines alone, and NEWS.md and R/autoscale.R by one recorded hunk each besides"
}
routeb_check || exit 1
if $DRY; then
  mkdir -p "$R/frmtmb-wt-rel088/dev/rel088-log"
  for l in $LANES rel088; do
    lst=$(take_list "$l") || exit 1
    printf '%s\n' "$lst" | sed "s#^#   #" \
      > "$R/frmtmb-wt-rel088/dev/rel088-log/commit-dry-$l.txt"
    n=$(grep -c '' "$R/frmtmb-wt-rel088/dev/rel088-log/commit-dry-$l.txt")
    left=$(cd "$R/frmtmb-wt-$l" && git ls-files -z --others --exclude-standard | tr '\0' '\n' |
             { grep -E "$OUTDIR" || true; } | sed 's#/[^/]*$#/#' | sort -u | tr '\n' ' ')
    echo "wt-$l: git add would take $n paths; left untracked: ${left:-none}"
  done
  echo "main: clean; fast-forward to the release commit possible:" \
       "$(git -C "$R/frmtmb" merge-base --is-ancestor "$RELBASE" HEAD && echo yes)"
  after=$(index_sums) || exit 1
  [ "$before" = "$after" ] ||
    { echo "AN INDEX MOVED IN THE DRY RUN"; exit 1; }
  echo "index sha256 of all 12 trees unchanged"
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
# Each lane's message is its findings' "## Commit message" section,
# verbatim (dev/rel088-msg.sh, which adds the trailer where a lane left
# it out), read from the release tree's copy of the findings, which the
# drift guard holds equal to the lane's.
commit_lane() {
  local n="$1" msgf
  msgf=$(mktemp "$R/frmtmb-wt-rel088/dev/rel088-log/msg-$n.XXXXXX")
  TMPDIR="$R/frmtmb-wt-rel088/dev/rel088-log" \
    bash "$R/frmtmb-wt-rel088/dev/rel088-msg.sh" "$R/frmtmb-wt-rel088/dev/$n-findings.md" > "$msgf" ||
    { echo "wt-$n: no commit message"; exit 1; }
  add_checked "$n"
  git -C "$R/frmtmb-wt-$n" commit -q -F "$msgf"
  rm -f "$msgf"
  echo "wt-r88-$n: $(git -C "$R/frmtmb-wt-$n" log --oneline -1) | $(git -C "$R/frmtmb-wt-$n" show --stat --format= HEAD | tail -1)"
}
for l in $LANES; do commit_lane "$l"; done

REL="$R/frmtmb-wt-rel088"
add_checked rel088
# the final tree (the release with routeb) from the index; the release
# commit's tree from a copy of that index with routeb's paths set back
tree=$(git -C "$REL" write-tree)
TIDX=$(mktemp "$REL/dev/rel088-log/relindex.XXXXXX")
cp "$(git -C "$REL" rev-parse --path-format=absolute --git-path index)" "$TIDX"
for p in $RB_PATHS; do
  blob=$(git -C "$REL" hash-object -w --path="$p" "$PREREL/$p")
  GIT_INDEX_FILE="$TIDX" git -C "$REL" update-index --cacheinfo "100644,$blob,$p"
done
for p in $RB_SCRIPTS $RB_RECORDS; do
  GIT_INDEX_FILE="$TIDX" git -C "$REL" update-index --force-remove -- "$p"
done
reltree=$(GIT_INDEX_FILE="$TIDX" git -C "$REL" write-tree)
rm -f "$TIDX"
msg=$(cat <<EOM
Release frmtmb 0.88.0 (round of 2026-12-05)

Merges the ten reviewed lanes (port224, compoisk, parity4, aldglobal2,
gpjoint, slopes2, nlpole2, gpdraw, silent3, seremeas), all on 259949fc,
onto 259949fc. frmtmb 0.88.0 (BREAKING); frmtmb.eam 0.16.0 and
frmtmb.learn 0.8.0, each needing frmtmb 0.88.0 (their .onLoad() passes
frmtmb_register_aterm(observed =)); frmtmb.sample 0.32.0 (BREAKING:
rhat() and neff_ratio() refuse unknown arguments).

Consolidation: the alias null of group terms is added on the sparse
joint covariance of a centered random-slope fit too (before, a
prediction through one of two aliased centered blocks read a finite SE,
0.26 to 0.28, with no warning; seeds 1 and 2 of the test); the
multi-start's recursive fit passes gp_relin; one test name shortened to
80 columns; NEWS grouped; codemeta.json regenerated; the ported brms
suite regenerated, with a dev/ citation taken out of a generated test's
source row. NEWS and the help state fit costs measured on the merged
build, one fit at a time, so that each figure describes the code this
release ships rather than a lane's build on a loaded machine: the
COM-Poisson fit times, the bootstrap of gp() models, the random-slope
starts, the quantile-regression search, its work cap and the refused
quadrature attempt, and the gp() start multipliers. NEWS sentences are
split to 25 words or fewer.

Record: dev/round-20261205.md.

$trailer
EOM
)
ps=(-p "$RELBASE")
for l in $LANES; do ps+=(-p "wt-r88-$l"); done
rel=$(git -C "$REL" commit-tree "$reltree" "${ps[@]}" -m "$msg")
echo "release commit: $rel"
# routeb's commit, its message verbatim from its findings
rbmsg=$(mktemp "$REL/dev/rel088-log/msg-routeb.XXXXXX")
TMPDIR="$REL/dev/rel088-log" bash "$REL/dev/rel088-msg.sh" "$REL/dev/routeb-findings.md" > "$rbmsg" ||
  { echo "routeb: no commit message"; exit 1; }
rb=$(git -C "$REL" commit-tree "$tree" -p "$rel" -F "$rbmsg")
rm -f "$rbmsg"
got=$(git -C "$REL" diff-tree --no-commit-id --name-only -r "$rel" "$rb" | sort)
want=$(printf '%s\n' $RB_PATHS $RB_SCRIPTS $RB_RECORDS | sort)
# exactly its 47 paths: 8 files, 37 scripts, the record and the review
[ "$got" = "$want" ] && [ "$(printf '%s\n' "$got" | grep -c .)" = 47 ] ||
  { echo "routeb commit $rb takes other paths than routeb's 47; not moving any branch"; echo "$got"; exit 1; }
echo "routeb commit: $rb (on $rel)"
git -C "$REL" reset -q "$rb"
echo "wt-rel088 now: $(git -C "$REL" log --oneline -1) | left: $(bash "$REL/dev/rel088-list.sh" "$REL" | wc -l)"
git -C "$M" merge --ff-only -q "$rb"
echo "main now: $(git -C "$M" log --oneline -1)"
