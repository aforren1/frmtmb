#!/usr/bin/env bash
# Lane certlow: run one R script under the OpenBLAS copy of R built by
# dev/ciharden-openblas.sh (LAPACK routed too), 4 threads as on the runners.
# Usage: bash dev/certlow-rob.sh <0.3.26|0.3.32> <script> [args]
V="$1"; shift
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export OPENBLAS_NUM_THREADS=4
exec "$ROOT/dev/ciharden-out/Rob$V-lapack/bin/x64/Rscript.exe" "$@"
