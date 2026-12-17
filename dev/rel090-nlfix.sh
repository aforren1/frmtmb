#!/usr/bin/env bash
# nl_limit off the start check's no-maximum list (main's decision with
# the user's approval, 2026-12-15): roxygen core again (frmtmb_control's
# `starts` text moved), install core into a scratch library ahead of
# rellib-r32 (rellib-r32 is read by runs in progress), and run the three
# test files the change touches, every gate on, one process each.
#   bash dev/rel090-nlfix.sh
set -u
. C:/Users/adf44/source/r/frmtmb-wt-r90merge/dev/rel090-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-r90merge || exit 1
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
L=dev/rel090-log/nlfix; mkdir -p $L
SL=C:/Users/adf44/source/r/frmtmb-wt-r90merge/dev/rel090-out/nlfix-lib
rm -rf "$SL"; mkdir -p "$SL"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
for f in man/*.Rd NAMESPACE; do echo "$(git hash-object "$f") $f"; done > $L/rox-before.txt
REL090_LIB=C:/Users/adf44/source/r/rellib-r32 "$RS" dev/rel090-rox.R frmtmb > $L/rox.txt 2>&1
for f in man/*.Rd NAMESPACE; do echo "$(git hash-object "$f") $f"; done > $L/rox-after.txt
echo "roxygen moved: $(diff $L/rox-before.txt $L/rox-after.txt | grep '^>' | awk '{print $3}' | tr '\n' ' ')"
R_LIBS="$SL;C:/Users/adf44/source/r/rellib-r32;C:/Users/adf44/AppData/Local/R/win-library/4.6" \
  "$R" CMD INSTALL --library="$SL" --no-multiarch . > $L/install.txt 2>&1
echo "install: $(grep -E 'DONE|ERROR' $L/install.txt | head -2 | tr '\n' ' ')"
for t in test-fit-restart.R test-nl-start.R test-cert-starts.R; do
  NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true FRMTMB_DRMTMB_FIT_TESTS=true \
  FRMTMB_FUZZ=true FRMTMB_SCALE_TESTS=true FRMTMB_RELLIB="$SL" \
    "$RS" dev/release/run-tests.R frmtmb tests/testthat/$t < /dev/null > $L/$t.txt 2>&1
  echo "$(grep -a '^lib:' $L/$t.txt | cut -c1-120)"
  echo "$t $(grep -a '^RESULT' $L/$t.txt)"
  grep -a '^DETAIL' $L/$t.txt | cut -c1-300
done
echo "NLFIX END"
