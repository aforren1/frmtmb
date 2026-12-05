#!/usr/bin/env bash
# Bin 1 of the ported brms suite in record mode on the release build,
# against brms 2.24.0: dev/rel086-record.sh's loop (every file in its
# own R process, the same outputs, dev/brmsport-log/rec-<pkg>-<topic>.tsv
# and run-<pkg>-<topic>.txt), run under bash with Rtools LAST on PATH
# (dev/rel087-env.sh), which the 0.78.0 consolidation found keeps an R
# child from segfaulting at exit (dev/round-handoff.md, 0.78.0). Every
# extension is loaded. brms 2.24.0 comes from the upstream library
# behind the release one, so FRMTMB_PORT_LIB holds both.
#   bash dev/rel087-record.sh <topic ...>
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-env.sh
cd "${REL087_ROOT:-C:/Users/adf44/source/r/frmtmb-wt-rel087}" || exit 1
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export FRMTMB_PORT_LIB="${FRMTMB_PORT_LIB:-C:/Users/adf44/source/r/rellib-r26;C:/Users/adf44/source/r/uplib-r87}"
export FRMTMB_PORT_EXTENSIONS=all
mkdir -p dev/brmsport-log
jobs=""
# at most two R processes at once (another job shares the machine)
running=0
for f in tests/testthat/test-brms-suite-*.R extensions/frmtmb.sample/tests/testthat/test-brms-suite-*.R; do
  topic=$(basename "$f" .R | sed 's/^test-brms-suite-//')
  [ "$topic" = helper-copy ] && continue
  case " $* " in *" $topic "*) ;; *) continue ;; esac
  case "$f" in extensions/*) pkg=frmtmb.sample ;; *) pkg=frmtmb ;; esac
  "$R" dev/brmsport-run.R "$pkg" "$f" "dev/brmsport-log/rec-$pkg-$topic.tsv" \
    > "dev/brmsport-log/run-$pkg-$topic.txt" 2>&1 &
  jobs="$jobs $pkg-$topic"
  running=$((running + 1))
  if [ "$running" -ge "${REC_JOBS:-2}" ]; then wait -n; running=$((running - 1)); fi
done
wait
for j in $jobs; do
  grep -h "^RESULT" "dev/brmsport-log/run-$j.txt" || echo "NO RESULT $j"
  grep -h "extensions loaded" "dev/brmsport-log/run-$j.txt" | head -1
  grep -h "^pkg: brms" "dev/brmsport-log/run-$j.txt" | head -1
done
