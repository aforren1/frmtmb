#!/usr/bin/env bash
# Lane aldglobal2: the prototype on design E seeds 1:40 with the
# multi-start reference, two processes.
cd /c/Users/adf44/source/r/frmtmb-wt-aldglobal2
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
tag=${1:-p40}
"$R" dev/aldglobal2-proto-run.R lane 1:20 1 > dev/aldglobal2-out/$tag-a.txt 2>&1 &
"$R" dev/aldglobal2-proto-run.R lane 21:40 1 > dev/aldglobal2-out/$tag-b.txt 2>&1
wait
echo "PROTO40 DONE"
