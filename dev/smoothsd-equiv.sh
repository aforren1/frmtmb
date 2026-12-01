#!/bin/bash
# Lane smoothsd: the equivalence-survey pairs with a smooth, through
# dev/smoothsd-equiv-wrap.R (dev/equiv-measure.R with every fit timed),
# one pair at a time (each pair runs 2 R processes), the before arm
# (rellib-r23) and the after arm (the lane's build) interleaved pair by
# pair, into dev/smoothsd-equiv-<arm>-out/.
# Usage: [SMOOTHSD_TAG=-fx1] bash dev/smoothsd-equiv.sh
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
cd /c/Users/adf44/source/r/frmtmb-wt-smoothsd
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-smoothsd/dev/stan-cache
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
T=${SMOOTHSD_TAG:-}
mkdir -p dev/smoothsd-equiv-before$T-out dev/smoothsd-equiv-after$T-out
for id in p042 p043 p044 p047 p048 p062 p063 p067 p076 p090 p098 p105 \
          p106 p110 p143 p148; do
  for arm in before after; do
    if [ "$arm" = after ]; then
      export FRMTMB_EQUIV_LIB="C:/Users/adf44/source/r/wt-smoothsd-lib;C:/Users/adf44/source/r/rellib-r23"
    else
      export FRMTMB_EQUIV_LIB="C:/Users/adf44/source/r/rellib-r23"
    fi
    out=dev/smoothsd-equiv-$arm$T-out
    "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/smoothsd-equiv-wrap.R \
      $id $out --force > $out/$id.log 2>&1
  done
done
echo done > dev/smoothsd-equiv-after$T-out/DONE
