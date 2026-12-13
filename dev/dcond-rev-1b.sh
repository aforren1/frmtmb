#!/bin/bash
# Reviewer, lane dcond phase 1b: two queues of dev/dcond-rev-1b.R runs,
# one R process per queue. Final line "FINAL rev1b".
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/dcond-rev-1b-out
one() { echo "START $(date +%T) $*"; timeout 2400 "$RS" dev/dcond-rev-1b.R "$1" "$2" "$3" "$O/$2$5-$1.rds" $4 > "$O/$2$5-$1.log" 2>&1; echo "END $(date +%T) rc=$? $*"; }
q1() {
  export R_PARALLEL_PORT=11891
  for c in d-slope-yz30 d-slope-prior d-nl-pole-reslope; do one $c start 0; done
  for c in d-nb-plateau-start25 d-gp-by-step; do one $c ref 0; done
  one n-slope-neg-reml ablate 0,1,2,3,4 noauto -noauto
  one d-alias-slope-cor ablate 0,1,2,3,4 noauto -noauto
  one d-slope-facyear ablate 0,1,2,3,4 nobasis -nobasis
}
q2() {
  export R_PARALLEL_PORT=11892
  for c in d-nl-hill3-probe-dense14 d-nl-hill3-probe-hole19 d-nl-pole-ownside d-nl-ridge-weakprior d-slope-bnd-prop d-slope-facyear d-slope-grbyz; do one $c draws 1,2,3,4; done
}
q1 > $O/q1.log 2>&1 &
p1=$!
q2 > $O/q2.log 2>&1 &
p2=$!
wait $p1 $p2
echo "FINAL rev1b $(date +%T)"
