#!/usr/bin/env bash
# Run the named core test files on the lane build ("after") or on
# rellib-r31 ("before"), two processes at a time.
#   bash dev/runoff-focus.sh <after|before> <tier> file...
set -u
arm="$1"; tier="$2"; shift 2
WT=C:/Users/adf44/source/r/frmtmb-wt-runoff
cd "$WT" || exit 1
mkdir -p dev/runoff-tests
list=dev/runoff-tests/$tier.lst
: > "$list"
for f in "$@"; do echo "frmtmb tests/testthat/$f" >> "$list"; done
export NOT_CRAN=true
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
if [ "$arm" = after ]; then
  export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-runoff-lib
else
  unset FRMTMB_RELLIB
fi
bash dev/runoff-run-par.sh "$tier" "$list" 2
