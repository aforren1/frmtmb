#!/bin/bash
# Lane dcond, punch round 2: after the fix that skips a scan step whose
# differences are all 0 below the parameters' resolution, run again what
# it can change, one R process at a time: the controls, the harvest of
# the 6 test files with such directions (the others are kept), the
# summary, the harm checks, the harm classes, the natural-step rebuild
# of the "coordinates" rows, the classes again, the quick-path sample,
# and the pilot.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
"$RS" dev/dcond-instrument-check.R > dev/dcond-out/instrument-check.txt 2>&1
echo "controls rc=$? $(date +%T)"
for s in test-autoscale test-design-offset test-mixture-starts test-nl test-se-check test-se-conv; do
  rm -f dev/dcond-out/harvest2/$s.R.rds dev/dcond-out/harvest2/$s.R.log
done
bash dev/dcond-harvest2.sh > dev/dcond-out/harvest2-punch2.driverlog 2>&1
echo "harvest $(tail -1 dev/dcond-out/harvest2-punch2.driverlog)"
"$RS" dev/dcond-summarize.R > dev/dcond-out/summary.txt 2>&1
echo "summary rc=$? $(date +%T)"
grep '^harm:' dev/dcond-out/summary.txt | sed 's/.*(//; s/).*//' | tr ',' '\n' | sed 's/^ *//' | grep '#' | sort -u > dev/dcond-out/harm-ids.txt
echo "harm fits $(wc -l < dev/dcond-out/harm-ids.txt)"
rm -f dev/dcond-out/verify-*.tsv dev/dcond-out/verify-*.log dev/dcond-out/rebuild-*.tsv dev/dcond-out/rebuild-*.log
bash dev/dcond-verify3.sh > dev/dcond-out/verify3.driverlog 2>&1
echo "verify $(tail -1 dev/dcond-out/verify3.driverlog)"
bash dev/dcond-rebuild.sh > dev/dcond-out/rebuild.driverlog 2>&1
echo "rebuild $(tail -1 dev/dcond-out/rebuild.driverlog)"
"$RS" dev/dcond-harm.R > dev/dcond-out/harm.txt 2>&1
echo "harm rc=$? $(date +%T)"
rm -f dev/dcond-out/quick-test-*.tsv
bash dev/dcond-quickcheck.sh > dev/dcond-out/quickcheck.driverlog 2>&1
echo "quickcheck $(tail -1 dev/dcond-out/quickcheck.driverlog)"
"$RS" dev/dcond-pilot.R > dev/dcond-out/pilot.txt 2>&1
echo "pilot rc=$? $(date +%T)"
echo "FINAL punch2 $(date +%T)"
