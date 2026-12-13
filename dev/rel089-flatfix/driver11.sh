#!/usr/bin/env bash
# rel089 flat fix, main's defect decisions (gp term, step-function
# record, waiting SE check): two R processes at a time.
#  1. whole-suite scan, plain (NOT_CRAN only), then gated (every gate),
#     reference BLAS, every test file of the nine suites, one per process;
#  2. accept.R on all 34 DEFECT cases at 20 draws and the 158 CONTROL and
#     NOREPRO cases at 5 draws (out/acceptH/), with se_first recorded;
#  3. the reviewer's probe6, probe8 and probe9 (out/d-probes/).
# Then dev/ciharden-out/ (the OpenBLAS R copy) is deleted.
# Final line "FLATFIX DRIVER11 DONE".
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT" || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r30
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/rel089-flatfix/out
echo "== plain $(date +%T)"
CIHARDEN_UNGATED=true bash dev/ciharden-scan.sh flatfix-plain ref base 2
echo "== gated $(date +%T)"
bash dev/ciharden-scan.sh flatfix-gated ref base 2
echo "== accept $(date +%T)"
mkdir -p $O/acceptH $O/acceptH-log
lane() {
  list=$1; maxd=$2; name=$3
  while read -r id; do
    [ -z "$id" ] && continue
    NOT_CRAN=true timeout 3600 "$R" dev/rel089-flatfix/accept.R "$id" "$maxd" $O/acceptH \
      > "$O/acceptH-log/$id.log" 2>&1
    echo "$name $id rc=$?"
  done < "$list"
}
lane dev/rel089-flatfix/ids-defect.txt 20 A > $O/acceptH-lanes-A.txt &
pa=$!
lane dev/rel089-flatfix/ids-control.txt 5 B > $O/acceptH-lanes-B.txt &
pb=$!
wait $pa $pb
echo "accept files: $(ls $O/acceptH/*.tsv | wc -l)"
echo "== probes $(date +%T)"
mkdir -p $O/d-probes
( NOT_CRAN=true "$R" dev/rel089-flatfix/review/probe9.R > $O/d-probes/probe9.log 2>&1; echo "probe9 rc=$?" ) &
pa=$!
( NOT_CRAN=true "$R" dev/rel089-flatfix/review/probe6.R > $O/d-probes/probe6.log 2>&1; echo "probe6 rc=$?"
  NOT_CRAN=true "$R" dev/rel089-flatfix/review/probe8.R > $O/d-probes/probe8.log 2>&1; echo "probe8 rc=$?" ) &
pb=$!
wait $pa $pb
rm -rf dev/ciharden-out
echo "ciharden-out removed: $([ -d dev/ciharden-out ] && echo no || echo yes)"
echo "FLATFIX DRIVER11 DONE $(date '+%F %T')"
