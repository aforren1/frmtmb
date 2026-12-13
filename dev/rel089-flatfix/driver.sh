#!/usr/bin/env bash
# rel089 flat fix: the measurements behind the hand-back, one detached
# driver, two R processes at a time:
#  1. dev/rel089-flatfix/accept.R on lane dcert's [CERT 6.4] draws: the 34
#     DEFECT cases at every draw beside the 158 CONTROL and NOREPRO cases
#     at draws 0 to 4 (ids-defect.txt, ids-control.txt);
#  2. dev/rel089-flatfix/timing.R on the 151 CONTROL cases at draw 0;
#  3. the whole-suite plain scan: every test file of core and the eight
#     extensions, one per process, NOT_CRAN only, through
#     dev/release/run-par.sh at 2 (as dev/rel089-scan1.sh, at 3 there).
# Rows in dev/rel089-flatfix/out/{accept,timing}/, the scan's log
# dev/release/rel089-flatfix-scan.log. Final line "FLATFIX DRIVER DONE".
#   nohup bash dev/rel089-flatfix/driver.sh > dev/rel089-flatfix/driver.log 2>&1 &
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT" || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/rel089-flatfix/out
mkdir -p $O/accept $O/accept-log $O/timing $O/timing-log
echo "== accept $(date +%T)"
lane() {
  list=$1; maxd=$2; name=$3
  while read -r id; do
    [ -z "$id" ] && continue
    timeout 3600 "$R" dev/rel089-flatfix/accept.R "$id" "$maxd" $O/accept \
      > "$O/accept-log/$id.log" 2>&1
    echo "$name $id rc=$?"
  done < "$list"
}
lane dev/rel089-flatfix/ids-defect.txt 20 A &
pa=$!
lane dev/rel089-flatfix/ids-control.txt 5 B &
pb=$!
wait $pa $pb
echo "accept files: $(ls $O/accept/*.tsv | wc -l)"
echo "== timing $(date +%T)"
ls dev/fitcorpus/cases | grep '^c-' | sed 's/[.]R$//' > $O/timing-ids.txt
tl() {
  awk -v p="$1" 'NR % 2 == p' $O/timing-ids.txt | while read -r id; do
    timeout 3600 "$R" dev/rel089-flatfix/timing.R "$id" $O/timing \
      > "$O/timing-log/$id.log" 2>&1
    echo "t$1 $id rc=$?"
  done
}
tl 0 &
pa=$!
tl 1 &
pb=$!
wait $pa $pb
echo "timing files: $(ls $O/timing/*.tsv | wc -l) of $(wc -l < $O/timing-ids.txt)"
echo "== scan $(date +%T)"
export NOT_CRAN=true
J=$O/scan.jobs
{
  for f in tests/testthat/test-*.R; do echo "frmtmb $ROOT/$f"; done
  for d in extensions/*/; do
    p=$(basename "$d")
    for f in "$d"tests/testthat/test-*.R; do echo "$p $ROOT/$f"; done
  done
} > $J
echo "jobs: core $(ls tests/testthat/test-*.R | wc -l), extensions $(ls extensions/*/tests/testthat/test-*.R | wc -l), total $(wc -l < $J)"
bash dev/release/run-par.sh rel089-flatfix-scan $J 2 | tail -2
grep -v 'fail=0 err=0' dev/release/rel089-flatfix-scan.log > $O/scan-bad.txt || true
echo "files not clean: $(grep -c '^RESULT\|^NO RESULT' $O/scan-bad.txt)"
echo "FLATFIX DRIVER DONE $(date '+%F %T')"
