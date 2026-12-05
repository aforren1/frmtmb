#!/bin/bash
# Review of lane gpby: the reference on the after arm, two processes.
cd /c/Users/adf44/source/r/frmtmb-wt-gpby || exit 1
out=dev/reviews/gpby-rv-out
bash dev/reviews/gpby-rv-run.sh $out/ref-g1-a.log dev/reviews/gpby-rv-ref.R after zby,by3,byhn,bymix,gamby 1 &
p1=$!
bash dev/reviews/gpby-rv-run.sh $out/ref-g1-b.log dev/reviews/gpby-rv-ref.R after by3u,byiso,pois2,binby 1 &
p2=$!
wait $p1 $p2
echo "REF DRIVER DONE $(date +%H:%M:%S)"
