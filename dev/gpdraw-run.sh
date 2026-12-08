#!/usr/bin/env bash
# Lane gpdraw: run dev/gpdraw-probe.R for one arm over designs, one R
# process at a time. Args: arm ndraws design...
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
arm=$1; nd=$2; shift 2
for ds in "$@"; do
  "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/gpdraw-probe.R "$arm" "$ds" "$nd" \
    > "dev/gpdraw-out/probe-$arm-$ds-$nd.txt" 2>&1
  grep -E "^(lib|FIT|PLAN|REFCHK|DRAW)" "dev/gpdraw-out/probe-$arm-$ds-$nd.txt"
done
echo "RUN DONE $arm $nd"
