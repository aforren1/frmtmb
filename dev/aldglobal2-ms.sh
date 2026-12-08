#!/usr/bin/env bash
# Lane aldglobal2, item 1: the multi-start table, base and lane, in two
# processes.  bash dev/aldglobal2-ms.sh <tag>
cd /c/Users/adf44/source/r/frmtmb-wt-aldglobal2
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
tag=${1:-ms}
"$R" dev/aldglobal2-multistart.R base E 1:40 > dev/aldglobal2-out/$tag-base-E.txt 2>&1 &
"$R" dev/aldglobal2-multistart.R lane E 1:40 > dev/aldglobal2-out/$tag-lane-E.txt 2>&1
wait
"$R" dev/aldglobal2-multistart.R base Q,B,T,W 1:20 > dev/aldglobal2-out/$tag-base-QBTW.txt 2>&1 &
"$R" dev/aldglobal2-multistart.R lane Q,B,T,W 1:20 > dev/aldglobal2-out/$tag-lane-QBTW.txt 2>&1
wait
echo "MS DONE $tag"
