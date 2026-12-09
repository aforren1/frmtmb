#!/usr/bin/env bash
# Lane dsynth (design round d089), punch list: the second detached driver.
#   nohup bash dev/dsynth-drive2.sh > dev/dsynth-drive2.log 2>&1 &
# Run from the worktree root. Two R processes at a time, one per job,
# each Rscript alone in its command. Jobs (built here):
#   seu:    every DEFECT/NOREPRO case with a draw that the gated start
#           check (dev/design-d089/dsynth-gate.tsv, column gate) moves at
#           K = 16 (dev/dsynth-out/policy/*.tsv, moved TRUE, not refused),
#           those draws (dev/dsynth-seu.R)
#   timing: every gated CONTROL case (dev/dsynth-timing.R)
# Final line: "DSYNTH DRIVE2 DONE jobs=<n> nonzero=<m> <time>".
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-dsynth || exit 1
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
LOGD=dev/dsynth-out/logs2
mkdir -p "$LOGD"
echo "DSYNTH DRIVE2 START $(date +%H:%M:%S) pid $$"
J=dev/dsynth-out/jobs2.lst
awk -F'\t' 'NR==FNR{if(FNR==1){for(i=1;i<=NF;i++)g[$i]=i; next} gate[$1]=$g["gate"]; next}
  FNR==1{for(i=1;i<=NF;i++)c[$i]=i; next}
  $c["K"]==16 && $c["moved"]=="TRUE" && $c["pkg_error"]=="FALSE" && gate[$1]=="TRUE" && $c["kind"]!="CONTROL" {n[$1]=n[$1]","$c["k"]}
  END{for(i in n) print "seu " i " " substr(n[i],2)}' dev/design-d089/dsynth-gate.tsv dev/dsynth-out/policy/*.tsv | sort > $J
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)g[$i]=i; next} $g["kind"]=="CONTROL" && $g["gate"]=="TRUE" {print "timing " $1 " 0"}' dev/design-d089/dsynth-gate.tsv >> $J
N=$(wc -l < $J); echo "jobs $N"
run_lane() {
  local lane=$1 port=$2 n=0
  while read -r kind id ks; do
    n=$((n + 1))
    if [ $(( (n + lane) % 2 )) -ne 0 ]; then continue; fi
    export R_PARALLEL_PORT=$port
    if [ "$kind" = "timing" ]; then
      "$RS" "dev/dsynth-$kind.R" "$id" > "$LOGD/$kind-$id.log" 2>&1
    else
      "$RS" "dev/dsynth-$kind.R" "$id" "$ks" > "$LOGD/$kind-$id.log" 2>&1
    fi
    rc=$?
    echo "$(date +%H:%M:%S) lane$lane $kind $id rc=$rc"
    if [ $rc -ne 0 ]; then echo "$kind $id" >> dev/dsynth-out/nonzero2.lst; fi
  done < $J
}
rm -f dev/dsynth-out/nonzero2.lst
run_lane 0 11811 &
P0=$!
run_lane 1 11812 &
P1=$!
wait $P0 $P1
NZ=0
[ -f dev/dsynth-out/nonzero2.lst ] && NZ=$(wc -l < dev/dsynth-out/nonzero2.lst)
echo "DSYNTH DRIVE2 DONE jobs=$N nonzero=$NZ $(date +%H:%M:%S)"
