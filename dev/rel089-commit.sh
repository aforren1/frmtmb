#!/usr/bin/env bash
# Commit each lane of round R1 on its branch, then the tested release
# tree as one merge commit whose parents are bb39de74, the five R1 lane
# commits and the five branch heads of design round d089, and
# fast-forward main. Modeled on dev/rel088-commit.sh. NOT RUN by the
# consolidation: run it only on the user's OK. It pushes nothing.
#
#   bash dev/rel089-commit.sh            # commit
#   bash dev/rel089-commit.sh --dry-run  # check the HEADs and list what
#                                        # each commit would take; no
#                                        # git write, no lock taken, and
#                                        # each tree's index sha256 stays
#
# The five R1 lanes, the release tree and main are all on bb39de74
# (0.88.0 plus two test fixes). The five d089 branches are committed
# already, one commit each on bb39de74, dev/ only; the release tree holds
# their files as their commits hold them (dev/rel089-d089.sh) and their
# backlog subsections in one section (dev/rel089-d089-backlog.pl), so
# they enter the release commit as parents and are not committed again.
#
# Each lane commits its whole tree but the machine output that
# dev/.gitignore lets through: a reviewer's output folder
# (dev/review-*-out*/), a lane's equivalence output (dev/*-equiv-out*/),
# a reviewer's trial-merge folder (dev/review-*-merge/), *.progress and
# *.done, the Python byte-code cache, the reviewers' copies of base files
# (dev/reviews/*-rv-base/ and dev/reviews/*-rv-base-*), and, new in this
# round, the lanes' copies of the fit corpus (dev/<lane>-corpus/), lane
# flat's copies of base test files (dev/flat-basetests/), lane nestq's
# copies of base files (dev/nestq-orig/) and check trees (dev/*-check*/),
# none of which dev/rel089-merge.sh took, and
# the flat fix's review-4 copies of R/ and test sources
# (dev/rel089-flatfix/r4/files/ and r4/before/, which r4.diff records)
# and its OpenBLAS build's scripts (dev/rel089-flatfix/review/ob/), and
# three copies of R sources that no record cites
# (dev/rel089-flatfix/cert-flat-mid.R, cert-punch0.R, se-check-punch0.R;
# the copies a probe or the log reads are taken). Every
# `git add` here excludes those, and the script stops if one would still
# be taken. The Stan cache and the brms suite (dev/stan-cache/,
# dev/brms-suite/) are left out by .gitignore, which the script checks in
# every tree; they are NOT in the pathspec, because `git add -A` exits 1
# on an exclude pathspec that names an ignored directory although it
# stages the rest (git 2.51.0, dev/rel085-log.md). The log folders
# (dev/*-log/) are left out by .gitignore too, but for dev/brmsport-log/,
# the ported brms suite's run logs, which the release regenerates and
# takes (OUTKEEP).
#
# Lane cert's tree holds its stub R/cert-flat.R; lane flat's holds the
# test itself, which the release tree takes whole. Each lane commit holds
# its own tree; the release commit holds the merged one.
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
# commit past bb39de74, and the HEAD checks stop a rerun. Do not reset
# them. For each lane already committed, check `git -C <tree> log
# --oneline -2` (its commit, then bb39de74) and that bash
# dev/rel089-list.sh <tree> lists nothing but the excluded paths. Then
# run the remaining commit_lane calls and the release block by hand, in
# this file's order: the release commit's parents are bb39de74, the five
# wt-r89-<lane> branches and the five wt-d89-<lane> heads. If the release
# commit exists and main did not move, run only
# `git -C <main checkout> merge --ff-only <release commit>`.
#
# The dry run takes no lock and writes nothing in git: its git calls are
# rev-parse, branch --show-current, ls-files, ls-tree, hash-object (no
# -w), show, cat-file, check-ignore, merge-file on scratch copies and
# merge-base --is-ancestor, under GIT_OPTIONAL_LOCKS=0; never git status
# or git diff, which refresh an index's stat data. It reads the index's
# sha256 of every tree before and after, and stops if one moved. It
# writes its lists to dev/rel089-log/commit-dry-<tree>.txt.
set -eu
# a failing git or filter inside a pipeline fails the pipeline, so a
# list built from one is never silently short
set -o pipefail
export GIT_OPTIONAL_LOCKS=0
R=/c/Users/adf44/source/r
BASE=bb39de74
RELBASE=bb39de74
DRY=false
[ "${1:-}" = --dry-run ] && DRY=true
trailer="Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
LANES="flat hmmst nestq cert sedrop"
# the d089 branches and the commit each must still point at
declare -A D89=([dcorpus]=cecd0b061bd70e9b3c8dbad90d6db9b8c146279f
  [dstarts]=2c972b8d1e2177b2805e5d5b36c84312403782cf
  [dcert]=b7185a0766c8398b485043941c7fbe3267f1bb3c
  [dcond]=9ca0e1366ceb804673ed439e66f13f42931a34fa
  [dsynth]=2baaff07aad908602c592f7b2c528b6fcd4a84cd)
D89_ORDER="dcorpus dstarts dcert dcond dsynth"
SPEC=(-- . ':(exclude,glob)dev/review-*-out*/**' ':(exclude,glob)dev/*-equiv-out*/**'
      ':(exclude,glob)dev/review-*-merge/**'
      ':(exclude,glob)dev/*.progress' ':(exclude,glob)dev/*.done'
      ':(exclude,glob).github/scripts/__pycache__/**'
      ':(exclude,glob)dev/reviews/*-rv-base/**'
      ':(exclude,glob)dev/reviews/*-rv-base-*'
      ':(exclude,glob)dev/*-corpus/**'
      ':(exclude,glob)dev/flat-basetests/**'
      ':(exclude,glob)dev/nestq-orig/**'
      ':(exclude,glob)dev/*-check*/**'
      ':(exclude,glob)dev/rel089-kt/out/**'
      ':(exclude,glob)dev/rel089-flatfix/out/**'
      ':(exclude,glob)dev/rel089-flatfix/review/out/**'
      ':(exclude,glob)dev/rel089-flatfix/NEWS-before.md'
      ':(exclude,glob)dev/rel089-flatfix/r4/files/**'
      ':(exclude,glob)dev/rel089-flatfix/r4/before/**'
      ':(exclude,glob)dev/rel089-flatfix/review/ob/**'
      ':(exclude,glob)dev/rel089-flatfix/cert-flat-mid.R'
      ':(exclude,glob)dev/rel089-flatfix/cert-punch0.R'
      ':(exclude,glob)dev/rel089-flatfix/se-check-punch0.R'
      ':(exclude,glob)dev/docsci-site-*/**'
      ':(exclude,glob)dev/release/*-files/**'
      ':(exclude,glob)dev/release/*-sessions/**')
# the two gitignored folders the pathspec does not name (see the header)
IGNORED_DIRS="dev/stan-cache dev/brms-suite"
OUTDIR='^(dev/(rel089-kt/out/|rel089-flatfix/out/|rel089-flatfix/review/out/|rel089-flatfix/NEWS-before.md$|rel089-flatfix/cert-flat-mid\.R$|rel089-flatfix/cert-punch0\.R$|rel089-flatfix/se-check-punch0\.R$|rel089-flatfix/r4/files/|rel089-flatfix/r4/before/|rel089-flatfix/review/ob/|docsci-site-[^/]*/|release/[^/]*-files/|release/[^/]*-sessions/|review-[^/]*-out[^/]*/|[^/]*-equiv-out[^/]*/|review-[^/]*-merge/|reviews/[^/]*-rv-base/|reviews/[^/]*-rv-base-[^/]*$|stan-cache/|brms-suite/|[^/]*-corpus/|flat-basetests/|nestq-orig/|[^/]*-check[^/]*/|[^/]*-log/|[^/]*-out/|[^/]*\.progress$|[^/]*\.done$)|\.github/scripts/__pycache__/)'
# the one log folder dev/.gitignore lets through: the ported brms suite's
# run logs, tracked since 0.66.0, which a release regenerates
OUTKEEP='^dev/brmsport-log/'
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
EXCLRE='^(dev/rel089-kt/out/|dev/rel089-flatfix/out/|dev/rel089-flatfix/review/out/|dev/rel089-flatfix/NEWS-before.md$|dev/rel089-flatfix/cert-flat-mid\.R$|dev/rel089-flatfix/cert-punch0\.R$|dev/rel089-flatfix/se-check-punch0\.R$|dev/rel089-flatfix/r4/files/|dev/rel089-flatfix/r4/before/|dev/rel089-flatfix/review/ob/|dev/docsci-site-[^/]*/|dev/release/[^/]*-files/|dev/release/[^/]*-sessions/|dev/review-[^/]*-out[^/]*/|dev/[^/]*-equiv-out[^/]*/|dev/review-[^/]*-merge/|dev/[^/]*\.progress$|dev/[^/]*\.done$|\.github/scripts/__pycache__/|dev/reviews/[^/]*-rv-base/|dev/reviews/[^/]*-rv-base-[^/]*$|dev/[^/]*-corpus/|dev/flat-basetests/|dev/nestq-orig/|dev/[^/]*-check[^/]*/)'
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
  for t in frmtmb $(for l in $LANES rel089; do printf 'frmtmb-wt-%s ' "$l"; done); do
    sha256sum "$(git -C "$R/$t" rev-parse --path-format=absolute --git-path index)" ||
      { echo "$t: no index to read" >&2; return 1; }
  done
}
# read before the first git call on any tree, so that the dry run's
# "unchanged" covers every read the script makes
before=$(index_sums) || exit 1
for l in $LANES; do
  [ "$(git -C "$R/frmtmb-wt-$l" rev-parse --short=8 HEAD)" = "$BASE" ] ||
    { echo "wt-r89-$l is not on $BASE"; exit 1; }
  [ "$(git -C "$R/frmtmb-wt-$l" branch --show-current)" = "wt-r89-$l" ] ||
    { echo "frmtmb-wt-$l is not on branch wt-r89-$l"; exit 1; }
done
[ "$(git -C "$R/frmtmb-wt-rel089" rev-parse --short=8 HEAD)" = "$RELBASE" ] ||
  { echo "wt-rel089 is not on $RELBASE"; exit 1; }
[ "$(git -C "$R/frmtmb-wt-rel089" branch --show-current)" = wt-rel089 ] ||
  { echo "frmtmb-wt-rel089 is not on branch wt-rel089"; exit 1; }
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
for t in $LANES rel089; do
  for dd in $IGNORED_DIRS; do
    git -C "$R/frmtmb-wt-$t" check-ignore -q "$dd/probe" ||
      { echo "wt-$t: $dd is not gitignored; it would be committed"; exit 1; }
  done
done
# The d089 heads: each branch still at its commit, one commit on
# bb39de74, and every file it adds in the release tree as the commit
# holds it (dev/test-backlog.md, which four of them change, is rebuilt
# from all four by dev/rel089-d089-backlog.pl and checked in the record)
REL="$R/frmtmb-wt-rel089"
nd=0
for b in $D89_ORDER; do
  s=${D89[$b]}
  [ "$(git -C "$REL" rev-parse "wt-d89-$b")" = "$s" ] ||
    { echo "wt-d89-$b is not at $s"; exit 1; }
  [ "$(git -C "$REL" rev-parse --short=8 "$s^")" = "$BASE" ] ||
    { echo "wt-d89-$b is not one commit on $BASE"; exit 1; }
  while IFS=$'\t' read -r st p; do
    [ -n "$p" ] || continue
    case "$st" in
      A) cmp -s <(git -C "$REL" show "$s:$p" | tr -d '\r') <(tr -d '\r' < "$REL/$p") ||
           { echo "D089 $b: $p differs from its commit"; exit 1; }
         nd=$((nd + 1)) ;;
      M) [ "$p" = dev/test-backlog.md ] || { echo "D089 $b changes $p"; exit 1; } ;;
      *) echo "D089 $b: $st $p"; exit 1 ;;
    esac
  done < <(git -C "$REL" show --name-status --format= "$s")
done
echo "d089 guard: 5 heads at their commits, $nd added files equal in the release tree"
# each lane's review, whose "Punch verification" section holds its last
# verdict (MERGEABLE for all five), and its findings, in the release tree
declare -A LASTREV=([flat]=2026-12-09-flat.md [hmmst]=2026-12-09-hmmst.md
  [nestq]=2026-12-10-nestq.md [cert]=2026-12-10-cert.md
  [sedrop]=2026-12-10-sedrop.md)
for l in $LANES; do
  [ -f "$REL/dev/reviews/${LASTREV[$l]}" ] ||
    { echo "no last review of $l in wt-rel089"; exit 1; }
  [ -f "$REL/dev/$l-findings.md" ] ||
    { echo "no findings of $l in wt-rel089"; exit 1; }
done
for f in dev/round-20261209.md dev/rel089-merge.sh dev/rel089-list.sh \
         dev/rel089-msg.sh dev/rel089-log.md dev/rel089-d089.sh \
         dev/rel089-d089-backlog.pl dev/rel089-backlog.pl \
         dev/rel089-stamp.sh dev/rel089-merge-stamp.txt; do
  [ -f "$REL/$f" ] || { echo "no $f in wt-rel089"; exit 1; }
done
# no machine output in any commit
for l in $LANES rel089; do
  lst=$(take_list "$l") || exit 1
  bad=$(printf '%s\n' "$lst" | { grep -E "$OUTDIR" || true; } | { grep -vE "$OUTKEEP" || true; })
  [ -z "$bad" ] || { echo "wt-$l: machine output would be committed:"; echo "$bad"; exit 1; }
done
# The merge stamp: every lane path as it was merged (sha256 of its LF
# content, dev/rel089-merge-stamp.txt). It covers the paths the merge
# resolved by hand, which the drift guard below exempts.
bash "$REL/dev/rel089-stamp.sh" check || exit 1
# The drift guard (0.82.0's release review, major 2). A lane that moved
# after the merge would be committed on its branch and made a parent of a
# release commit whose tree lacks the move; git would then count the
# change as merged, and no later merge would bring it in. So each lane
# must take the number of paths the merge took (dev/rel089-merge.sh, its
# taken list; lane cert one more, its stub R/cert-flat.R, which the merge
# skipped), and every path that one lane alone takes must equal the
# release tree's copy, line endings aside, but the paths the consolidation
# edited after the merge (CONS_EDITS, listed in dev/round-20261209.md).
# The ten after test-nl-starts-control.R are the release review's F1 fix
# (certificate records for the family fit-end warnings;
# test-prior-bounds-ends.R is in no lane)
# and its L7 edit of the vignette's list of checks. After them, the
# re-check's G1 fix (man/frmtmb_control.Rd, test-weights-unbounded.R) and
# the provenance sweep of shipped comments; of these only R/autoscale.R,
# R/mixture-starts.R and man/frmtmb_control.Rd are lane paths (cert), the
# rest are listed so that the guard records every edit. R/fit.R (G1, the
# sweep) and R/fit-restart.R are covered already (MULTI_EXEMPT, the F1
# entries).
declare -A MERGED=([flat]=43 [hmmst]=19 [nestq]=36 [cert]=110 [sedrop]=35)
CONS_EDITS="  extensions/frmtmb.latent/R/hmm-starts.R extensions/frmtmb.latent/man/hmm_starts.Rd extensions/frmtmb.latent/NEWS.md extensions/frmtmb.latent/tests/testthat/test-hmm-starts.R extensions/frmtmb.latent/tests/testthat/helper-warnings.R tests/testthat/test-separation-prior.R tests/testthat/test-se-precedence.R R/cert.R R/gp-start.R R/par-template.R tests/testthat/test-cert.R man/frmtmb-certificate.Rd tests/testthat/test-cert-flat.R tests/testthat/test-se-reparam.R tests/testthat/test-fit-restart.R tests/testthat/test-se-conv.R tests/testthat/test-family-fitend.R tests/testthat/test-se-flags.R tests/testthat/test-se-tier.R tests/testthat/test-nl-starts-control.R R/conditions.R R/families-ordbeta.R R/fit-restart.R R/thres.R man/frm.Rd man/frmtmb-conditions.Rd tests/testthat/test-ordinal-mixture.R tests/testthat/test-quadrature-defects.R tests/testthat/test-prior-bounds-ends.R vignettes/diagnostics.Rmd R/autoscale.R R/mixture-starts.R man/frmtmb_control.Rd R/predict-brms.R R/fit-smooth-sd.R R/frame.R R/interop.R R/priors.R R/re-formula.R R/simulate-newdata.R R/brms-postfit.R R/fit-open-ends.R extensions/frmtmb.sample/R/methods-draws.R extensions/frmtmb.sample/man/posterior_epred.Rd extensions/frmtmb.survival/R/rp-check.R tests/testthat/test-weights-unbounded.R "
# lane:path pairs the merge resolved by hand or the consolidation
# rewrote in several lanes' lines (dev/round-20261209.md): the three
# conflicts (R/fit.R, R/fit-end.R, R/families-extreme.R), the separation
# verdict in R/fit.R and R/se-check.R, cert's stub R/cert-flat.R, and
# flat's R/cert-flat.R, which the flat fix rewrote, and R/families.R, whose
# ord_unplaced record (cert's and sedrop's lines) the flat fix's defect
# decisions rewrote
MULTI_EXEMPT="  cert:R/fit.R nestq:R/fit.R sedrop:R/fit.R cert:R/fit-end.R sedrop:R/fit-end.R cert:R/families-extreme.R sedrop:R/families-extreme.R cert:R/se-check.R sedrop:R/se-check.R cert:R/cert-flat.R flat:R/cert-flat.R cert:R/families.R sedrop:R/families.R "
merges_clean() {  # lane path tmpdir: the lane's copy merges into the release copy unchanged
  local rc=0
  git -C "$REL" show "$BASE:$2" 2>/dev/null | tr -d '\r' > "$3/base" || : > "$3/base"
  tr -d '\r' < "$REL/$2" > "$3/rel"
  tr -d '\r' < "$R/frmtmb-wt-$1/$2" > "$3/lane"
  git merge-file -p "$3/rel" "$3/base" "$3/lane" > "$3/out" 2>/dev/null || rc=$?
  [ "$rc" = 0 ] && cmp -s "$3/out" "$3/rel"
}
replays_clean() {  # path lanes tmpdir
  local q rc
  git -C "$REL" show "$BASE:$1" 2>/dev/null | tr -d '\r' > "$3/base" || : > "$3/base"
  cp "$3/base" "$3/cur"
  for q in $LANES; do
    case " $2 " in *" $q "*) ;; *) continue ;; esac
    tr -d '\r' < "$R/frmtmb-wt-$q/$1" > "$3/lane"
    rc=0; git merge-file -q "$3/cur" "$3/base" "$3/lane" 2>/dev/null || rc=$?
    [ "$rc" = 0 ] || return 1
  done
  cmp -s "$3/cur" <(tr -d '\r' < "$REL/$1")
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
  tmp=$(mktemp -d "$REL/dev/rel089-log/drift.XXXXXX") || return 1
  single=$(printf '%s' "$all" |
             awk 'NF { c[$2]++; w[$2] = $1 } END { for (p in c) if (c[p] == 1) print w[p], p }' |
             sort)
  while read -r l p; do
    [ -n "$p" ] || continue
    nsingle=$((nsingle + 1))
    case "$CONS_EDITS" in *[[:space:]]"$p"[[:space:]]*) continue ;; esac
    if [ ! -e "$REL/$p" ] ||
         ! cmp -s <(tr -d '\r' < "$R/frmtmb-wt-$l/$p") <(tr -d '\r' < "$REL/$p"); then
      echo "DRIFT wt-$l $p: differs from the release tree" >&2
      bad=$((bad + 1))
    fi
  done <<< "$single"
  [ "$bad" = 0 ] || { rm -rf "$tmp"; echo "$bad single-lane paths drifted; re-merge them" >&2; return 1; }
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
  echo "drift guard: 5 lane counts as merged; $nsingle single-lane paths equal the release tree (consolidation edits aside); $nmulti multi-lane lane-path pairs merge into the release copy unchanged, $nreplay of them by a replay of the merge ($nexempt exempt)"
}
drift_check || exit 1
# the release tree takes the count dev/round-20261209.md records, so that
# nothing new (a reviewer's scratch, a stray file) rides into the release
# commit unseen (release review of 0.86.0, L7). Set by hand, after the
# dry run's list is diffed against the last reviewed one: 1908 reviewed,
# plus 34 (the 14 run logs of dev/brmsport-log/, release review F2, and
# 20 source, Rd and test paths of the F1 work and the comment sweep),
# less the three uncited source copies (L9), plus the release review's
# own copy in dev/reviews/.
REL_PATHS=1940
lst=$(take_list rel089) || exit 1
n=$(printf '%s\n' "$lst" | grep -c .)
[ "$n" = "$REL_PATHS" ] ||
  { echo "wt-rel089: takes $n paths, the record expects $REL_PATHS"; exit 1; }
echo "wt-rel089: takes $n paths, as the record expects"
if $DRY; then
  mkdir -p "$REL/dev/rel089-log"
  for l in $LANES rel089; do
    lst=$(take_list "$l") || exit 1
    printf '%s\n' "$lst" | sed "s#^#   #" \
      > "$REL/dev/rel089-log/commit-dry-$l.txt"
    n=$(grep -c '' "$REL/dev/rel089-log/commit-dry-$l.txt")
    left=$(cd "$R/frmtmb-wt-$l" && git ls-files -z --others --exclude-standard | tr '\0' '\n' |
             { grep -E "$OUTDIR" || true; } | sed 's#/[^/]*$#/#' | sort -u | tr '\n' ' ')
    echo "wt-$l: git add would take $n paths; left untracked: ${left:-none}"
  done
  echo "main: clean; fast-forward to the release commit possible:" \
       "$(git -C "$R/frmtmb" merge-base --is-ancestor "$RELBASE" HEAD && echo yes)"
  after=$(index_sums) || exit 1
  [ "$before" = "$after" ] ||
    { echo "AN INDEX MOVED IN THE DRY RUN"; exit 1; }
  echo "index sha256 of all 7 trees unchanged"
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
# verbatim (dev/rel089-msg.sh, which adds the trailer where a lane left
# it out), read from the release tree's copy of the findings, which the
# drift guard holds equal to the lane's.
commit_lane() {
  local n="$1" msgf
  msgf=$(mktemp "$REL/dev/rel089-log/msg-$n.XXXXXX")
  TMPDIR="$REL/dev/rel089-log" \
    bash "$REL/dev/rel089-msg.sh" "$REL/dev/$n-findings.md" > "$msgf" ||
    { echo "wt-$n: no commit message"; exit 1; }
  add_checked "$n"
  git -C "$R/frmtmb-wt-$n" commit -q -F "$msgf"
  rm -f "$msgf"
  echo "wt-r89-$n: $(git -C "$R/frmtmb-wt-$n" log --oneline -1) | $(git -C "$R/frmtmb-wt-$n" show --stat --format= HEAD | tail -1)"
}
for l in $LANES; do commit_lane "$l"; done

add_checked rel089
tree=$(git -C "$REL" write-tree)
msg=$(cat <<EOM
Release frmtmb 0.89.0 (design round d089 and round R1)

Merges the five dev-only branches of design round d089 (dcorpus,
dstarts, dcert, dcond, dsynth: the fit corpus, the start, certificate
and conditioning inventories, and the design of the start and
certification framework) and the five reviewed lanes of its first
implementation round (flat, hmmst, nestq, cert, sedrop), all on
bb39de74, onto bb39de74. frmtmb 0.89.0 (BREAKING): every fit carries
a certificate, fit\$cert, and raises one condition per level, of class
frmtmb_cert_<level>; 27 condition classes are renamed and one removed.
frmtmb.latent 0.9.0 (BREAKING), needing frmtmb 0.89.0: hmm_starts()
raises its refits' conditions and reads their certificates.
frmtmb.sample 0.32.1 and frmtmb.spatial 0.5.3 need frmtmb 0.89.0 for
their tests, which catch the new classes. frmtmb.survival 0.6.0
(BREAKING) needs it for its code too: a floored royston_parmar() fit
reads "short" through frm_warning(cert =), new in 0.89.0.

Consolidation: a separation that only a proper prior holds is a verdict
of its own, "separation_held", at level "undetermined" (the user's
decision of 2026-12-10). separation_check() returns those hits apart,
with their own text; they do not end check_convergence() early, so the
code, gradient and Newton checks run, and their coefficients' standard
errors stay NaN through sdr_sep_lost() and se_sep_named. On a bernoulli
y ~ z that z separates (100 rows, seed 801, 20 ulp draws per scale),
normal(0, s) on z: s = 1e3 certified and quiet; 1e5 undetermined,
both SEs NaN, no edge condition; 1e7 (code 1) the same. The no-prior
fit stays an edge. gp_stop_doubted() reads the new reason. The Frechet
and GEV edge verdicts name the outer coefficients whose SEs they drop.
cert_prior_concave() takes an explicit flat prior as log-concave.
hmm_starts() groups the conditions of the certificate by class and
reasons, and its "warned" status, its pick of the original and its help
read the refit's certificate level. The three text conflicts of the
merge (R/fit.R, R/fit-end.R, R/families-extreme.R) are resolved as the
lanes' reviews ask. NEWS grouped; codemeta.json regenerated; the ported
brms suite regenerated; ?frmtmb-certificate enters the pkgdown reference
index. frmtmb.sample's test-stan-control.R no longer counts divergences
on its centered funnel, only the median step ratio: tmbstan compiled
against RcppEigen 0.5 (Eigen 5) gave 42 divergences at adapt_delta 0.8
and 69 at 0.99 over seeds 11 to 50, against 376 and 7 on Eigen 3.4, two
seeds giving 320 of the 376, so the count does not measure adapt_delta;
the step ratio was 0.28 and 0.32.

Flat fix, made on the merged tree after the merge (the release
coordinator's choice of a follow-up lane; its review ends MERGEABLE).
Wired into frm(), the flat-direction test called identified but
ill-conditioned fits undetermined (a covariate far from zero read
2.29e-12 at unit diagonal; raw polynomials; shifted columns) and folded
edge verdicts on the same direction into "undetermined": 87 failed
expectations in 11 core test files of the merged build. Now one
direction has one verdict: the parameters another verdict names (those
the SE check lost, a fit-end verdict's, a separation's, and those of
every other record of the certificate but "short" and "moved") are held,
and the test reads the rest. A natural flat reading is cleared only by a
re-read at or above cert_flat_tol (1e-6): the SE check's tier-4
spectrum, the design re-read (the Hessian along the designs' whitened
coordinates), or the tier-3/4 spectrum with no eigenvalue below it. The
named SEs are NaN, and the other parameters take the inverse with the
flat directions removed (flat_kept_cov()): on a nonlinear ridge
theta_1's SE is 0.3048, where the full inverse gave 15.77. check_se =
"ignore" skips the test. On the corpus draws the flat fix flags 37 of
197 silent wrong draws (an exact alias of two group sds 20, a nonlinear
ridge 17), 0 of 44 right and 0 of 755 controls. On the 151 controls,
frm() takes 1.289 times 0.88.0's time summed on the final build (median
1.186, largest 1.88; one warm-up, then the minimum of 5 fits per
library). On 2026-12-10, on the same 151 models, it took 1.312 (median
1.204, largest 1.91), and the flat test alone accounted for 1.311. The
release coordinator's decisions: the two gp() cases short of a maximum
elsewhere read "edge", since a field proved at its white limit reads the
same at its point (40 silent draws not flagged); a probe of the
objective along an asymmetric reading's eigenvectors is withdrawn (it
cleared an exact ridge, its directions 1 to 9 degrees off); one
identified nonlinear body beside a raw polynomial, whose design re-read
is too asymmetric to trust, reads "undetermined", a false alarm, under
its test's allowance: its SEs, within 0.6 percent of lm()'s, become NaN.
Five tests' allowances take a correct flat verdict.

Three defects of the flat test that the full suites and OpenBLAS
found, fixed by the release coordinator's decisions of 2026-12-11. A
gp() term's edge or white-limit record now holds the sd and length
scales of its blocks out of the test: an mvbf fit with a gp() term at
its white limit read "undetermined" and now reads "edge". An ordinal
mixture's ord_unplaced record names the parameters its directions move
(a step function's mu, disc and thresholds; the other degenerate
components' thresholds), so the test does not name them again. Where the
SE check waits, a flat natural reading first runs that check
(se_fit_analysis(force = TRUE)) and reads again without what it names.
On OpenBLAS a Laplace fit with an sd at its boundary read "undetermined"
with all nine coefficients' SEs NaN, and now matches lm()'s SEs to
1.4e-7; no corpus draw and no control takes that path.
?frmtmb-certificate and NEWS say so. The allowances of test-gp-by.R,
test-nl-starts-control.R and test-fit-restart.R (two fits) take the flat
text, and test-cert.R no longer depends on which ulp draw stops short.
The acceptance numbers are unchanged: 37 of 197 silent draws flagged, 0
of 44 right, 0 of 755 controls.

Review 4 of the flat fix (the release coordinator's decisions of
2026-12-11). The defect fix found a gp() record's blocks by their label;
one label can name blocks on several responses, dpars or nlpars, so the
record now holds the blocks it judged, by their outer names (the
record's held, gp_block_outer()). On mvbf(ys ~ gp(x, k = 6, c = 5/4) +
gp(x, k = 6, c = 1.25), y2 ~ gp(x, k = 6)), whose two ys fields trade
exactly, the label hold read 0.932 and the fit "edge"; now the reading
with only y2's block held is -9.51e-7 on 80 of 80 fits (20 ulp draws,
check at the fit and waiting, two BLAS) and the fit reads "se" at frm(),
where the SE check names the two ys sds. When the flat test runs the
waiting SE check, its report comes at the fit (cert_se_first_report()):
the analysis is already computed, and holding its verdict to the first
use showed "edge" or "certified" at frm() on a fit whose SE loss was
known; no corpus row takes the path. A step-function component of an
ordinal mixture loses the SEs of its mu, disc and thresholds through
cert_flat_lose(why = "degenerate"), NaN in vcov(), fixef(), summary()
and confint() with that reason (they were 1.75e5 to 7.28e135 on the
reference BLAS, 1.64e4 to 3.78e4 on OpenBLAS); a curvature reason the
Hessian gave one of them becomes "degenerate", as for a separation. The
other degenerate endings hold only the thresholds they name: the flat
reading is 0.0162 on both BLAS with the four placed thresholds in. A row
of brms_fixef_extra_vcov() with a variance of 0 is NaN: a lost threshold
showed SE 0 and a zero-width interval on the reference BLAS (also in
0.88.0).

Review 5 of the flat fix. A degenerate component of an ordinal mixture
that no threshold's SE names gave a plain warning and left no record,
so under check_se = "ignore" a step-function mixture read "certified"
while it warned that its estimates run off; the verdict is now a record
on every path, ord_unplaced where a threshold's SE names the component
and the new ord_degenerate (level SE) otherwise, holding the same
parameters. On that fit the level is "se" under "ignore", "warning"
and the default, on both BLAS. 0.88.0 had no certificate, so no level
regressed; the plain branch had left no record since the certificate
came in. A fit-end check that waits for the first SE use now adds what
it says to the certificate there, as the waiting SE report does; before,
its verdict at that use left fit_cert() at "certified".

Quadrature settle fix, made on the merged tree. nlminb() can return a
failure code at a true maximum, so the settle test of a quadrature rule
now reads the Newton gain, not the return code. With RTMB built on TMB
1.9.27's headers (CRAN's binaries of 2026-12-10), a skew normal whose
group sd a restart took off zero stopped at "false convergence" after 4
iterations, with the rule's gradient 0.005 along a nearly flat
direction, and quad_settle() warned frmtmb_quad_unsettled that the
estimate was not the maximum; built on 1.9.25's headers, the same fit
ran 27 iterations to "relative convergence", 3.8e-8 lower. Where the
optimizer stops on a failure code without a step the rule resolves, the
rule taped at the estimate is now settled when a Newton step on it,
g'H^-1 g / 2 (the AD Hessian, else central differences), would gain at
most quad_settle_tol (1e-5); an H that is not finite or not positive
definite stays unsettled. That fit's gain is 3.2e-7, its log-likelihood
unchanged, and it no longer warns. The mi() runaway on 15 ulp draws, on
both header builds, still warns on every draw: its gain is 5.3e8 or
more, or H is not positive definite or not finite.

Release review fix: family fit-end warnings, fixed before the release by
the user's decision of 2026-12-12. A warning that says an estimate does
not exist, runs off, or has a standard error that means nothing was a
plain frm_warning() that did not pass through the certificate, so the
fit read "certified" beside the warning. Each such site is now a
certificate record with a reason and the parameters it explains,
collected at the fit or by the deferred fit-end checks, with no check_se
special case; the warning texts stay, and a class a site had stays in
front. Level se: ordbeta() with no exact 0 or 1,
zero_one_inflated_beta() with no 0 or no 1, an xbeta() kappa the data do
not place, an ordinal disc intercept, the three ordinal mixtures whose
components the data do not tell apart, thres() thresholds that bound
only empty categories, and an observation-level random effect whose
variance the data cannot tell apart from sigma's. Level edge: a group
term with one level whose column lies in its predictor's fixed design
(its sd at 0, its SE NaN). Level short: a quadrature rule that did not
settle, could not be taped or ran off; a MAP fit at a local mode of a
posterior with no maximum; a MAP stop at the end of an infinite-density
prior's support (code 1, which the measured-maximum rule could certify);
and a floored royston_parmar() objective in frmtmb.survival. ordbeta()
and thres() read se, not edge: their run-off cutpoints keep finite SEs
(8870 for one thres() threshold), and edge says that the SE does not
exist. An extension cannot reach the internal signal, so frm_warning()
takes cert and pars, and the fit_check contract in ?frmtmb_family says
to use them. In the 128 core and 16 frmtmb.survival test files run, 73
fits that read "certified" read se, edge or short before the re-check
below, and test-se-precedence.R's coi fit reads se, not edge from a
group sd at its boundary (its assertion that the warning is not of class
frmtmb_cert_se is replaced). Fit-end warnings about approximations,
inputs, starts or post-fit use stay plain: none says that the estimate
is not the maximum or that an SE means nothing. Also from the review: an
error of the flat-direction test is kept in the certificate's evidence;
?frm gives 0.89.0's count of T3 corpus cases with a silent draw (8);
?frmtmb-certificate's T2 list names the flat-direction test, as the
diagnostics vignette now does, with mo() terms under T3. The release
review's re-check found that the observation-level and one-level
verdicts fired on identified models, so each now fires only where the
parameters are confounded: the observation-level effect only with an
identity link where sigma is constant within the cells of its factors
(no term of its own) and the weights and the sigma offset do not differ
inside a cell, so sigma ~ g is caught (a second re-check) and sigma ~ x
is not; the one-level group term only where its column lies in the span
of the fixed design (y ~ 0 + x + (1 | g1) estimates its sd, 1.0065, and
is certified). Shipped comments that cited a decision date, a case or
the backlog now give the why instead.

Shipped below R1's three silent-draw targets, by the user's decision of
2026-12-11. On the fit corpus run of 2026-12-10, rellib-r30 against
0.88.0's 197 silent wrong DEFECT draws: 160 silent (the limit is 120),
in 8 of 41 cases (the limit is 6), and 40 on the [JOIN] sample (the
limit is 30). Of the 160, 120 are in the six step cases (three gp() and
three nonlinear cases, all certified; R2 and R3 address them) and 40 in
the two gp() cases that read "edge" under one direction, one verdict.
Without those 40, all three targets are met exactly. The 37 draws
flagged are all the flat test's: an alias of two group sds 20, a
nonlinear ridge 17. Controls: 0 of 3020 warned (0 of 151 on [JOIN]); no
draw on that run is worse than at 0.88.0. Cost: frm() on the 151
[JOIN] controls 1.289 times 0.88.0's summed on the final build (median
1.186, largest 1.88; on 2026-12-10, 1.312, 1.204 and 1.91), within R1's
limit of 1.32 times 1.5. R2's first lane is the gp() short fit that
reads as a field at its white limit.

The final build's corpus run (2026-12-12) gives 161 silent in 9 cases,
41 on [JOIN], 0 of 3020 controls warned, and 11 draws worse than
0.88.0's baseline, all in four gaussian correlated-slope cases. The
library caused the 11, not this release. The restore of 2026-12-11
put in CRAN's RTMB 2.0 binary, built against TMB 1.9.27's headers;
the baseline and the run of 2026-12-10 used an RTMB built against
TMB 1.9.25's headers. 0.88.0 gives the same 11 on the restored library,
and the final build on the old RTMB gives 0 worse and 0 better. A
draw multiplies the response by 1 + 2e-15 k, so the RTMB build moves
which draws fall in which outcome: one draw of a correlation-limit
case is newly silent (it is the 161st), a factor-by-year slope case
has 2 right draws fewer, and the other two cases are unchanged.

Record: dev/round-20261209.md.

$trailer
EOM
)
ps=(-p "$RELBASE")
for l in $LANES; do ps+=(-p "wt-r89-$l"); done
for b in $D89_ORDER; do ps+=(-p "${D89[$b]}"); done
rel=$(git -C "$REL" commit-tree "$tree" "${ps[@]}" -m "$msg")
echo "release commit: $rel"
git -C "$REL" reset -q "$rel"
echo "wt-rel089 now: $(git -C "$REL" log --oneline -1) | left: $(bash "$REL/dev/rel089-list.sh" "$REL" | wc -l)"
git -C "$M" merge --ff-only -q "$rel"
echo "main now: $(git -C "$M" log --oneline -1)"
