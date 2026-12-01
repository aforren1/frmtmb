#!/usr/bin/env bash
# The floors of the 0.85.0 release, measured as dev/rel084-floor.sh did:
# an extension as built into rellib-r24 is copied into a scratch library
# and loaded over the older core of rellib-r23 (0.84.0), with its floor
# lowered so that it loads, and its own test files are run there one per
# process. A floor is needed where files fail there and pass on
# rellib-r24. Every gate on (ciharden-scan.sh's default).
#   frmtmb.spatial 0.5.1, frmtmb.sample 0.30.1, frmtmb.ode 0.7.5 and
#   frmtmb.survival 0.4.1: floor raised to 0.85.0 (their tests read the
#   new shape of ranef() and coef(); spatial's car() drops its condsd
#   slot)
# The R calls are script files (dev/rel085-floor-load.R,
# dev/rel085-floor-lower.R): Rscript -e segfaults at launch here.
#
#   bash dev/rel085-floor.sh [N]
set -u
export TMP="${TMP:-C:/Users/adf44/AppData/Local/Temp/2}" TEMP="${TEMP:-C:/Users/adf44/AppData/Local/Temp/2}"
export GIT_OPTIONAL_LOCKS=0
. C:/Users/adf44/source/r/frmtmb-wt-rel085/dev/rel085-env.sh
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel085
SCR=C:/Users/adf44/source/r/frmtmb-wt-rel085/dev/rel085-log/floor-lib
R23=C:/Users/adf44/source/r/rellib-r23
RNEW=C:/Users/adf44/source/r/rellib-r24
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
N="${1:-1}"
cd "$ROOT" || exit 1
mkdir -p "$SCR"
jobs_of() {  # <pkg> -> dev/rel085-log/floor-<pkg>.jobs
  : > "dev/rel085-log/floor-$1.jobs"
  for f in extensions/$1/tests/testthat/test-*.R; do
    echo "$1 $f" >> "dev/rel085-log/floor-$1.jobs"
  done
}
# <pkg> <old core lib> <tag>
arm() {
  local p=$1 base=$2 tag=$3 d=$SCR/$3-$1
  echo "== $p $(grep '^Version:' extensions/$p/DESCRIPTION | cut -d' ' -f2 | tr -d '\r'), floor $(grep -o 'frmtmb (>= [0-9.]*)' extensions/$p/DESCRIPTION | head -1); over $base"
  rm -rf "$d"; mkdir -p "$d"
  cp -r "$RNEW/$p" "$d/"
  sed -i -E 's/frmtmb \(>= [0-9.]+\)/frmtmb (>= 0.61.0)/' "$d/$p/DESCRIPTION"
  "$RS" dev/rel085-floor-lower.R "$d/$p"
  out=$("$RS" dev/rel085-floor-load.R "$d" "$base" "$p" 2>&1); echo "$out"
  if echo "$out" | grep -q "LOADED"; then
    jobs_of "$p"
    ROUND_BASE=$base /usr/bin/bash dev/ciharden-scan.sh \
      "r085-floor-$tag-$p" ref "$d" "$N" "dev/rel085-log/floor-$p.jobs"
  fi
}
arm frmtmb.spatial "$R23" r23
arm frmtmb.sample "$R23" r23
arm frmtmb.ode "$R23" r23
arm frmtmb.survival "$R23" r23
rm -rf "$SCR"
echo "FLOOR DONE"
