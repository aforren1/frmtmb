#!/bin/bash
# Lane gpby (round of 2026-12-03), item 2: the scope grid on both arms,
# two R processes at once (one per arm), then a final line.
#   nohup bash dev/gpby-r87-scope-driver.sh <tag> <classes> <seeds> &
cd /c/Users/adf44/source/r/frmtmb-wt-gpby || exit 1
tag="$1"; classes="$2"; seeds="$3"
out=dev/gpby-r87-out
mkdir -p $out
bash dev/gpby-r87-run.sh $out/scope-$tag-before.log dev/gpby-r87-scope.R before "$classes" "$seeds" &
p1=$!
bash dev/gpby-r87-run.sh $out/scope-$tag-after.log dev/gpby-r87-scope.R after "$classes" "$seeds" &
p2=$!
wait $p1 $p2
echo "SCOPE DRIVER DONE $tag $(date +%H:%M:%S)"
