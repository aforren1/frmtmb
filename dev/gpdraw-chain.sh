#!/usr/bin/env bash
# Lane gpdraw: start the final driver once driver 4 has written its last
# line, so that its install never meets an R process reading the library.
cd "$(dirname "$0")/.."
until grep -q "DRV4 DONE" dev/gpdraw-out/drv4.txt 2>/dev/null; do sleep 30; done
echo "chain: driver 4 done $(date)"
bash dev/gpdraw-final.sh
