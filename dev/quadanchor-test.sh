#!/usr/bin/env bash
# Lane quadanchor: one test file in one R process through
# dev/release/run-tests.R, on the lane library (lib) or rellib-r23 alone
# (base), under the reference BLAS or an OpenBLAS build.
#   bash dev/quadanchor-test.sh <ref|0.3.26|0.3.32> <lib|base> <pkg> <file> [tag]
# Log dev/quadanchor-log/t-<tag><arm>-<ver>-<basename>.txt
set -u
VER="$1"; ARM="$2"; PKG="$3"; FILE="$4"; TAG="${5:-}"
cd C:/Users/adf44/source/r/frmtmb-wt-quadanchor
export FRMTMB_BRMS_FIT_TESTS=true
if [ "$ARM" = lib ]; then
  export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-quadanchor-lib
else
  export FRMTMB_RELLIB=
fi
bash dev/quadanchor-run.sh "$VER" "t-$TAG$ARM-$VER-$(basename "$FILE" .R)" \
  dev/release/run-tests.R "$PKG" "$FILE"
