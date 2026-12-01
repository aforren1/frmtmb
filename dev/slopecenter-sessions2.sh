#!/usr/bin/env bash
# Lane slopecenter: core's forward and preload sessions again, through
# dev/release/run-session.R, after the disk filled during the first run
# (dev/release/slopecenter-sessions.log). Same environment as
# dev/release/run-sessions.sh.
# Usage: bash dev/slopecenter-sessions2.sh
ROOT=/c/Users/adf44/source/r/frmtmb-wt-slopecenter
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
OUT="$ROOT/dev/release/slopecenter-sessions2-sessions"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-slopecenter-lib
rm -rf "$OUT"; mkdir -p "$OUT"
for o in forward preload; do
  ( "$RS" "$ROOT/dev/release/run-session.R" frmtmb "$o" \
      "$ROOT/tests/testthat" > "$OUT/frmtmb--$o.txt" 2>&1 ) &
done
wait
for o in forward preload; do grep -a "^SESSION" "$OUT/frmtmb--$o.txt" | tail -1; done
echo SESSIONS2 DONE
