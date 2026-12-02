#!/usr/bin/env bash
# Lane drawlaw, after the move onto frmtmb 0.85.0: on the lane library
# (core and the 8 extensions installed from this tree), every suite one
# file per process (dev/drawlaw-jobs-085.lst), the gated files of that
# run (each file whose plain run skipped on the brms or drmTMB gate),
# one session per suite three ways, and R CMD check --as-cran of core,
# whose whole log is kept. At most two R processes at a time. Progress
# lines go to dev/drawlaw-out/final085-driver.txt; the last is
# "FINAL DONE".
#   bash dev/drawlaw-final085.sh
set -u
# started detached (Start-Process), the shell has no Git Bash PATH
export PATH="/usr/bin:/bin:$PATH"
: "${TMP:=C:/Users/adf44/AppData/Local/Temp/2}"; export TMP TEMP="$TMP"
ROOT=C:/Users/adf44/source/r/frmtmb-wt-drawlaw
cd "$ROOT" || exit 1
L=C:/Users/adf44/source/r/wt-drawlaw-lib
LOG=dev/drawlaw-out/final085-driver.txt
say() { echo "$(date '+%H:%M:%S') $*" >> "$LOG"; }
: > "$LOG"
say "start pid $$"
say "lib: $L, frmtmb $(grep '^Version' $L/frmtmb/DESCRIPTION)"
( export NOT_CRAN=true
  bash dev/drawlaw-run-par.sh all dev/drawlaw-jobs-085.lst 2 \
    > dev/drawlaw-out/final085-suite.txt 2>&1 )
say "suite: $(tail -1 dev/drawlaw-all.log)"
# the gated files: those whose plain run skipped on a fit gate
: > dev/drawlaw-jobs-gated085.lst
for o in dev/drawlaw-all-out/*.txt; do
  if grep -q "^DETAIL SKIP.*\(FRMTMB_BRMS_FIT_TESTS\|FRMTMB_DRMTMB_FIT_TESTS\)" "$o"; then
    b=$(basename "$o" .txt)
    p=${b%%--*}
    f=${b#*--}
    grep "^$p .*/$f.R$" dev/drawlaw-jobs-085.lst >> dev/drawlaw-jobs-gated085.lst
  fi
done
say "gated files: $(wc -l < dev/drawlaw-jobs-gated085.lst)"
( export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true FRMTMB_DRMTMB_FIT_TESTS=true
  bash dev/drawlaw-run-par.sh gated dev/drawlaw-jobs-gated085.lst 2 \
    > dev/drawlaw-out/final085-gated.txt 2>&1 )
say "gated: $(tail -1 dev/drawlaw-gated.log)"
( export NOT_CRAN=true FRMTMB_RELLIB=$L
  bash dev/release/run-sessions.sh drawlaw 2 \
    > dev/drawlaw-out/final085-sessions.txt 2>&1 )
say "sessions: $(tail -1 dev/release/drawlaw.log)"
{ echo "lib: R_LIBS $L;C:/Users/adf44/source/r/rellib-r23;user library";
  bash dev/drawlaw-check.sh; } > dev/drawlaw-out/final085-check.txt 2>&1
if [ -f dev/drawlaw-check/check.txt ]; then
  cp dev/drawlaw-check/check.txt dev/drawlaw-out/final085-check-full.txt
  [ -f dev/drawlaw-check/frmtmb.Rcheck/00check.log ] &&
    cp dev/drawlaw-check/frmtmb.Rcheck/00check.log \
      dev/drawlaw-out/final085-00check.log
  rm -rf dev/drawlaw-check
fi
say "check: $(grep '^Status' dev/drawlaw-out/final085-check.txt)"
say "FINAL DONE"
