#!/usr/bin/env bash
# Fill the gen: blocks of dev/hmmst-findings.md from the lane's logs.
set -eu
D=/c/Users/adf44/source/r/frmtmb-wt-hmmst/dev
F=$D/hmmst-findings.md
T=$(mktemp -d)
{
  echo '```'
  head -2 $D/hmmst-measure.log
  grep '^CASE' $D/hmmst-measure.log
  echo '```'
} > $T/measure1
{
  echo '```'
  sed -n '/== Part 2/,$p' $D/hmmst-measure.log
  echo '```'
} > $T/measure2
{
  echo 'Before (rellib-r29), `dev/hmmst-repro-before.log`, arm "tight":'
  echo
  echo '```'
  head -2 $D/hmmst-repro-before.log
  sed -n '/^-- tight/,$p' $D/hmmst-repro-before.log
  echo '```'
  echo
  echo 'After (lane build), `dev/hmmst-repro-after.log`, both arms:'
  echo
  echo '```'
  cat $D/hmmst-repro-after.log
  echo '```'
} > $T/repro
{
  echo '```'
  grep -E '^(lib|RESULT)' $D/hmmst-t-starts-before.log
  echo 'DETAIL lines per test:'
  grep '^DETAIL' $D/hmmst-t-starts-before.log | sed 's/\].*/]/' | sort | uniq -c
  grep '^DETAIL' $D/hmmst-t-starts-before.log | grep "refit's warning reaches"
  echo '```'
} > $T/before
{
  echo 'test-hmm-starts.R alone, build 3, `dev/hmmst-t-starts-after.log`:'
  echo
  echo '```'
  grep -E '^(lib|RESULT|DETAIL)' $D/hmmst-t-starts-after.log
  echo '```'
  echo
  echo 'Build 1: one file per process, `dev/release/run-par.sh` with 2 jobs, NOT_CRAN=true'
  echo '(job list built from the test directory at run time), `dev/hmmst-par/`:'
  echo
  echo '```'
  cat $D/hmmst-par/latent.log
  grep -h '^lib:' $D/hmmst-par/files/*.txt | sort | uniq -c
  grep -h '^DETAIL' $D/hmmst-par/files/*.txt
  echo '```'
  echo
  echo 'One session, `dev/release/run-session.R frmtmb.latent forward`,'
  echo '`dev/hmmst-session-forward.log` (no LEAK line):'
  echo
  echo '```'
  grep -E '^(lib:|RESULT|LEAK|SESSION)' $D/hmmst-session-forward.log
  echo '```'
  echo
  echo 'test-hmm-starts.R under OpenBLAS with LAPACK (`dev/ciharden-openblas.sh`,'
  echo 'OPENBLAS_NUM_THREADS=4), `dev/hmmst-t-starts-ob26.log` and `-ob32.log`:'
  echo
  echo '```'
  for v in 26 32; do
    echo "OpenBLAS 0.3.$v lapack:"
    grep -E '^(lib|RESULT|DETAIL)' $D/hmmst-t-starts-ob$v.log
  done
  echo '```'
} > $T/tests
{
  echo '```'
  echo "rellib-r29 (dev/hmmst-rev-probe-base.log, the reviewer's):"
  grep "^frmtmb.latent" $D/hmmst-rev-probe-base.log
  echo "  seeds: $(grep -c '^seed' $D/hmmst-rev-probe-base.log), better optimum (best_gain=8.099291): $(grep -c '^seed.*best_gain=8.099291' $D/hmmst-rev-probe-base.log), LOST-BETTER-MODE: $(grep -c '^seed.*LOST-BETTER-MODE' $D/hmmst-rev-probe-base.log)"
  echo "build 1 (dev/hmmst-rev-probe-lane.log, the reviewer's):"
  grep "^frmtmb.latent" $D/hmmst-rev-probe-lane.log
  echo "  seeds: $(grep -c '^seed' $D/hmmst-rev-probe-lane.log), better optimum (best_gain=8.099291): $(grep -c '^seed.*best_gain=8.099291' $D/hmmst-rev-probe-lane.log), LOST-BETTER-MODE: $(grep -c '^seed.*LOST-BETTER-MODE' $D/hmmst-rev-probe-lane.log)"
  echo "build 2 (dev/hmmst-probe-rev-build2.log):"
  grep "^frmtmb.latent" $D/hmmst-probe-rev-build2.log
  echo "  seeds: $(grep -c '^seed' $D/hmmst-probe-rev-build2.log), better optimum (best_gain=8.099291): $(grep -c '^seed.*best_gain=8.099291' $D/hmmst-probe-rev-build2.log), LOST-BETTER-MODE: $(grep -c '^seed.*LOST-BETTER-MODE' $D/hmmst-probe-rev-build2.log)"
  echo
  echo "build 2, P1 per seed:"
  sed -n '/== P1/,/== P2/p' $D/hmmst-probe-rev-build2.log | grep -v '^== P2'
  echo "build 2, P2:"
  sed -n '/== P2/,/== P3/p' $D/hmmst-probe-rev-build2.log | grep -v '^== P3'
  echo '```'
} > $T/probe
{
  echo '```'
  sed -n '/^print() of the last/,$p' $D/hmmst-measure-f2-build2.log
  echo '```'
} > $T/f2print
{
  echo '```'
  for b in 1 2; do
    echo "build $b (dev/hmmst-measure-f2-build$b.log):"
    sed -n '2p' $D/hmmst-measure-f2-build$b.log
    grep -E '^(draw|invariant)' $D/hmmst-measure-f2-build$b.log
  done
  echo '```'
} > $T/f2
{
  echo '```'
  grep -E '^(lib|RESULT|DETAIL)' $D/hmmst-t-starts-build1.log
  echo '```'
} > $T/build1
{
  echo '```'
  sed -n '/== P5/,/== P6/p' $D/hmmst-probe-rev-build2.log | grep -v '^== P6'
  echo '```'
} > $T/p5
{
  echo '```'
  sed -n '/== P6/,$p' $D/hmmst-probe-rev-build2.log
  echo '```'
} > $T/p6
{
  echo '```'
  sed -n '2p' $D/hmmst-edge-build3.log
  sed -n '/== E1/,/== E2/p' $D/hmmst-edge-build3.log | grep -v '^== E2'
  echo '```'
} > $T/edge3
{
  f=$D/hmmst-probe-rev-build3.log
  echo '```'
  grep "^frmtmb.latent" $f
  echo "  seeds: $(grep -c '^seed' $f), better optimum (best_gain=8.099291): $(grep -c '^seed.*best_gain=8.099291' $f), LOST-BETTER-MODE: $(grep -c '^seed.*LOST-BETTER-MODE' $f)"
  sed -n '/== P1/,/== P2/p' $f | grep -v '^== P2'
  echo '```'
} > $T/probe3
{
  echo '```'
  for m in P2 P1 P0; do
    grep -E '^(lib|mutant|RESULT)' $D/hmmst-mutant-$m.log
    grep '^DETAIL' $D/hmmst-mutant-$m.log | cut -c1-220
  done
  echo '```'
} > $T/mutants
for k in measure1 measure2 repro before tests probe f2print f2 build1 p5 p6 edge3 probe3 mutants; do
  awk -v k="$k" -v f="$T/$k" '
    $0 == "<!-- gen:" k " -->" { print; while ((getline l < f) > 0) print l; skip = 1; next }
    $0 == "<!-- /gen:" k " -->" { skip = 0 }
    !skip { print }' "$F" > "$T/out" && cp "$T/out" "$F"
done
rm -rf "$T"
echo filled
