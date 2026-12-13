#!/usr/bin/env bash
# scratch probes: drv.sh <tag> <probe numbers...>; ref and OpenBLAS 0.3.32 in parallel (2 R processes)
S=C:/Users/adf44/AppData/Local/Temp/2/claude/s/890528857052/scratchpad
export PROBE_LIB="$S/lib"
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export NOT_CRAN=true OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
unset OPENBLAS_CORETYPE
REF="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
OB=C:/Users/adf44/source/r/frmtmb-wt-rel089/dev/rel089-flatfix/review/ob/dev/ciharden-out/Rob0.3.32-lapack/bin/x64/Rscript.exe
tag=$1; shift
for p in "$@"; do
  a=""; [ "$p" = 15 ] && a="$S/lib"
  "$REF" $S/pr/probe$p.R $a > $S/out/$tag-probe$p-ref.log 2>&1 &
  "$OB" $S/pr/probe$p.R $a > $S/out/$tag-probe$p-ob32.log 2>&1
  wait
  echo "probe$p done $(date +%T)"
done
echo "DRV $tag END"
