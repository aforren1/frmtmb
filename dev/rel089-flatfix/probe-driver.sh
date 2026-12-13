#!/usr/bin/env bash
# rel089 flat fix: dev/rel089-flatfix/probe-tests.R over the 11 core files
# the flat verdict fails and test-cert-flat.R, two R processes at a time.
# Rows in dev/rel089-flatfix/out/<tag>/<file>.tsv, logs beside them.
#   bash dev/rel089-flatfix/probe-driver.sh <tag> [lib]
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT" || exit 1
export NOT_CRAN=true TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
tag=$1; lib=${2:-C:/Users/adf44/source/r/rellib-r30}
O=dev/rel089-flatfix/out/$tag
mkdir -p "$O"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
files="test-se-limit.R test-optrap.R test-se-reparam.R test-mixture-refcat-na.R
test-slope-center.R test-design-offset.R test-se-tier.R test-gp-white-limit.R
test-family-fitend.R test-se-check.R test-se-flags.R test-cert-flat.R"
run() {
  for f in $1; do
    "$R" dev/rel089-flatfix/probe-tests.R "$f" "$O/$f.tsv" "$lib" > "$O/$f.log" 2>&1
    echo "$f rc=$? $(grep '^file' "$O/$f.log")"
  done
}
set -- $files
a=""; b=""; i=0
for f in "$@"; do
  if [ $((i % 2)) -eq 0 ]; then a="$a $f"; else b="$b $f"; fi
  i=$((i + 1))
done
run "$a" &
pa=$!
run "$b" &
pb=$!
wait $pa $pb
echo "PROBE DRIVER DONE $tag"
