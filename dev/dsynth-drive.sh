#!/usr/bin/env bash
# Lane dsynth (design round d089): the detached driver of the dsynth runs.
#   nohup bash dev/dsynth-drive.sh > dev/dsynth-drive.log 2>&1 &
# Run from this lane's worktree root. Two R processes at a time, one
# process per case and run, each Rscript alone in its command.
# Job list (built here from the corpus baseline, read-only):
#   policy: every DEFECT case draws 0-4, every NOREPRO case draw 0,
#           every CONTROL case draw 0 (dev/dsynth-policy.R)
#   se:     every DEFECT and NOREPRO case with a draw at its maximum
#           (baseline outcome CORRECT-* or SE-WRONG-*), all its draws
#           (dev/dsynth-se.R)
# Final line: "DSYNTH DRIVE DONE jobs=<n> nonzero=<m> <time>".
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-dsynth || exit 1
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
BASE=/c/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus/data/baseline-088.tsv
LOGD=dev/dsynth-out/logs
mkdir -p "$LOGD"
echo "DSYNTH DRIVE START $(date +%H:%M:%S) pid $$"
md5sum "$BASE"
# columns of the baseline: id kind k status outcome ...
awk -F'\t' 'NR>1 && $2=="DEFECT" {print $1}' "$BASE" | sort -u |
  awk '{print "policy " $1 " 0,1,2,3,4"}' > dev/dsynth-out/jobs.lst
awk -F'\t' 'NR>1 && $2=="NOREPRO" {print $1}' "$BASE" | sort -u |
  awk '{print "policy " $1 " 0"}' >> dev/dsynth-out/jobs.lst
awk -F'\t' 'NR>1 && $2=="CONTROL" {print $1}' "$BASE" | sort -u |
  awk '{print "policy " $1 " 0"}' >> dev/dsynth-out/jobs.lst
awk -F'\t' 'NR>1 && $2!="CONTROL" && $5 ~ /^(CORRECT-QUIET|CORRECT-WARNED|SE-WRONG)/ {print $1}' "$BASE" |
  sort -u > dev/dsynth-out/se-ids.lst
while read -r id; do
  ks=$(awk -F'\t' -v i="$id" 'NR>1 && $1==i {print $3}' "$BASE" | sort -n |
    paste -sd, -)
  echo "se $id $ks" >> dev/dsynth-out/jobs.lst
done < dev/dsynth-out/se-ids.lst
N=$(wc -l < dev/dsynth-out/jobs.lst)
echo "jobs $N"
# two lanes: odd and even lines of the job list
run_lane() {
  local lane=$1 port=$2 n=0
  while read -r kind id ks; do
    n=$((n + 1))
    if [ $(( (n + lane) % 2 )) -ne 0 ]; then continue; fi
    export R_PARALLEL_PORT=$port
    "$RS" "dev/dsynth-$kind.R" "$id" "$ks" > "$LOGD/$kind-$id.log" 2>&1
    rc=$?
    echo "$(date +%H:%M:%S) lane$lane $kind $id rc=$rc"
    if [ $rc -ne 0 ]; then echo "$kind $id" >> dev/dsynth-out/nonzero.lst; fi
  done < dev/dsynth-out/jobs.lst
}
rm -f dev/dsynth-out/nonzero.lst
run_lane 0 11801 &
P0=$!
run_lane 1 11802 &
P1=$!
wait $P0 $P1
NZ=0
[ -f dev/dsynth-out/nonzero.lst ] && NZ=$(wc -l < dev/dsynth-out/nonzero.lst)
echo "DSYNTH DRIVE DONE jobs=$N nonzero=$NZ $(date +%H:%M:%S)"
