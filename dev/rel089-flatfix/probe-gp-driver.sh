#!/usr/bin/env bash
# rel089 flat fix, main's item (2): where cert's gp_basis_undetermined
# reason fires, on lane cert's build (wt-cert-lib over rellib-r29) and on
# rellib-r30 with the fix: probe-tests.R (cert_build() traced) over this
# tree's gp test files and test-cert.R, one build after the other, one
# process at a time per build (two at once). Rows in
# dev/rel089-flatfix/out/gp-<build>/.
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT" || exit 1
export NOT_CRAN=true TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
files=$(grep -l 'gp_basis_undetermined\|spacing its basis resolves' tests/testthat/test-*.R | xargs -n1 basename)
files="$files test-cert.R"
run() {
  tag=$1; lib=$2
  O=dev/rel089-flatfix/out/gp-$tag
  mkdir -p "$O"
  for f in $files; do
    "$R" dev/rel089-flatfix/probe-tests.R "$f" "$O/$f.tsv" "$lib" > "$O/$f.log" 2>&1
    echo "$tag $f rc=$? $(grep '^file' "$O/$f.log")"
  done
}
run cert "C:/Users/adf44/source/r/wt-cert-lib;C:/Users/adf44/source/r/rellib-r29" &
pa=$!
run fix "C:/Users/adf44/source/r/rellib-r30" &
pb=$!
wait $pa $pb
echo "PROBE GP DRIVER DONE"
