#!/usr/bin/env bash
# Lane runoff, after dev/runoff-full.sh (waits for its PID): the ordinal
# mixture records on rellib-r31 (arm A, with the replay arguments) and on
# the lane build (arm L), the 0.88.0 replay, and test-cert-flat.R under
# OpenBLAS 0.3.26 and 0.3.32 with LAPACK. One R process at a time.
# Log dev/runoff-tests/after.log, last line "RUNOFF AFTER DONE".
cd /c/Users/adf44/source/r/frmtmb-wt-runoff || exit 1
LOG=dev/runoff-tests/after.log
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
: > "$LOG"
say "after pid $$, waiting for $1"
while kill -0 "$1" 2>/dev/null; do sleep 30; done
say "full driver ended: $(tail -1 dev/runoff-tests/full.log)"
ARMS="A L" bash dev/runoff-ordeg.sh > dev/runoff-ordeg/driver2.log 2>&1
say "ordeg: $(tail -1 dev/runoff-ordeg/driver2.log)"
OPENBLAS_NUM_THREADS=4 bash dev/runoff-ob-flat.sh > dev/runoff-tests/ob-flat.log 2>&1
say "openblas: $(grep -E '^0.3' dev/runoff-tests/ob-flat.log | sed 's/blas: .*gemm600=[0-9.]* //' | tr '\n' ';')"
rm -rf dev/ciharden-out
say "RUNOFF AFTER DONE"
