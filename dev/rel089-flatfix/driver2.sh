#!/usr/bin/env bash
# rel089 flat fix, second build (cert_flat_check(fit) as lane flat's
# interface, the explained names kept on the fit; sdr_flat_lost(); the SE
# analysis not read at a short stop): the focus files (focus3.jobs), the
# [CERT 6.4] rerun into out/accept2/, then the whole-suite plain scan,
# two R processes at a time. Final line "FLATFIX DRIVER2 DONE".
#   bash dev/rel089-flatfix/driver2.sh > dev/rel089-flatfix/driver2.log 2>&1
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT" || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/rel089-flatfix/out
echo "== focus $(date +%T)"
NOT_CRAN=true bash dev/release/run-par.sh rel089-flatfix-focus3 $O/focus3.jobs 2 | tail -1
echo "== accept $(date +%T)"
mkdir -p $O/accept2 $O/accept2-log
lane() {
  list=$1; maxd=$2; name=$3
  while read -r id; do
    [ -z "$id" ] && continue
    timeout 3600 "$R" dev/rel089-flatfix/accept.R "$id" "$maxd" $O/accept2 \
      > "$O/accept2-log/$id.log" 2>&1
    echo "$name $id rc=$?"
  done < "$list"
}
lane dev/rel089-flatfix/ids-defect.txt 20 A &
pa=$!
lane dev/rel089-flatfix/ids-control.txt 5 B &
pb=$!
wait $pa $pb
echo "accept2 files: $(ls $O/accept2/*.tsv | wc -l)"
echo "== scan $(date +%T)"
export NOT_CRAN=true
bash dev/release/run-par.sh rel089-flatfix-scan2 $O/scan.jobs 2 | tail -1
grep -v 'fail=0 err=0' dev/release/rel089-flatfix-scan2.log > $O/scan2-bad.txt || true
echo "files not clean: $(grep -c '^RESULT\|^NO RESULT' $O/scan2-bad.txt)"
echo "FLATFIX DRIVER2 DONE $(date '+%F %T')"
