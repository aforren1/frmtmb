#!/usr/bin/env bash
# frmtmb 0.85.0 consolidation: the two OpenBLAS arms of quadanchor's
# 189-fit sweep (item 5259) on the merged build, then the shortfall table
# (dev/quadanchor-short.R) and the 5259 table (dev/quadanchor-table.R) over
# all three BLAS builds. Run AFTER run-queue.sh has written the reference
# arm (dev/rel085-log/kt/quadanchor-sw-r24-ref-<case>.txt). ONE R process
# at a time, each Rscript from a script file and alone in its command.
# Per sweep log: OPENBLAS_NUM_THREADS=4, OPENBLAS_CORETYPE unset and
# QA_EXACT_TOL=1e-9, as dev/quadanchor-run.sh and dev/quadanchor-sweep.sh
# set them (the lane ran 0.3.32 before 0.3.26 for each case; so does this).
#
# Usage: bash dev/rel085-kt/quadanchor-ob-sweep.sh [Rscript-0.3.26] [Rscript-0.3.32]
#   Defaults: the builds of dev/ciharden-openblas.sh <ver> lapack,
#   dev/ciharden-out/Rob<ver>-lapack/bin/Rscript.exe in the release tree.
# Driver lines: "KT <item> start/end <time> exit <code>", the item's lib
# and BLAS lines, then "KT OB END".
set -u
REL=/c/Users/adf44/source/r/frmtmb-wt-rel085
cd "$REL" || exit 1
. "$REL/dev/rel085-env.sh"
export TMP=C:/Users/adf44/AppData/Local/Temp/2
export TEMP=C:/Users/adf44/AppData/Local/Temp/2
export NOT_CRAN=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-rel085/dev/stan-cache
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
OB26="${1:-$REL/dev/ciharden-out/Rob0.3.26-lapack/bin/Rscript.exe}"
OB32="${2:-$REL/dev/ciharden-out/Rob0.3.32-lapack/bin/Rscript.exe}"
K=dev/rel085-kt
O=dev/rel085-log/kt
mkdir -p "$O"
for r in "$OB26" "$OB32"; do
  [ -x "$r" ] || { echo "KT OB missing Rscript: $r"; exit 2; }
done

run() { # <item> <command ...>
  local item=$1
  shift
  echo "KT $item start $(date '+%Y-%m-%d %H:%M:%S')"
  "$@" > "$O/$item.txt" 2>&1
  local rc=$?
  echo "KT $item end $(date '+%Y-%m-%d %H:%M:%S') exit $rc"
  grep -a '^lib\|^BLAS' "$O/$item.txt" | head -n 4 | sed "s|^|KT $item |"
  return 0
}

for cs in alphax symsmall weak; do
  run quadanchor-sw-r24-0.3.32-$cs env -u OPENBLAS_CORETYPE OPENBLAS_NUM_THREADS=4 \
    QA_EXACT_TOL=1e-9 "$OB32" $K/quadanchor-quadanchor-probe.R lib $cs 0:20
  run quadanchor-sw-r24-0.3.26-$cs env -u OPENBLAS_CORETYPE OPENBLAS_NUM_THREADS=4 \
    QA_EXACT_TOL=1e-9 "$OB26" $K/quadanchor-quadanchor-probe.R lib $cs 0:20
done
# both tables read only the sweep logs (no frmtmb): reference Rscript
run quadanchor-short "$RS" $K/quadanchor-quadanchor-short.R r24
run quadanchor-table-all "$RS" $K/quadanchor-quadanchor-table.R r24
echo "KT OB END"
