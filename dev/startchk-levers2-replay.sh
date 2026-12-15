#!/usr/bin/env bash
# Lane startchk: replay the draws dev/startchk-levers2.R plans, each with
# the first L starts of its check (FC_PREFIX), one process per lever and
# case, two at a time; then bind each lever's rows.
#   bash dev/startchk-levers2-replay.sh <plan.tsv> <root>
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
plan=$1
root=$2
NEW="C:/Users/adf44/source/r/wt-startchk-lib;C:/Users/adf44/source/r/rellib-r31"
mkdir -p $root
# one job per lever and case: "<slug> <id> <k:L,k:L>"
awk -F'\t' 'NR > 1 {
  slug = tolower($1); gsub(/[^a-z0-9]+/, "-", slug)
  key = slug " " $2
  pre[key] = (key in pre ? pre[key] "," : "") $3 ":" $4
} END { for (k in pre) print k, pre[k] }' "$plan" | sort > $root/jobs.txt
echo "JOBS $(wc -l < $root/jobs.txt) $(date +%T)"
cat $root/jobs.txt | xargs -P 2 -L 1 bash -c '
  mkdir -p "$1/$2/logs"
  FC_PREFIX="$4" bash dev/fitcorpus/rscript.sh dev/startchk-corpus/run.R "$0" "$1/$2" "$3" 0 > "$1/$2/logs/$3.log" 2>&1' "$NEW" $root
for d in $root/*/; do
  bash dev/fitcorpus/rscript.sh dev/startchk-corpus/bind.R ${d%/} > ${d%/}/logs/bind.log 2>&1
done
echo "REPLAY DONE $(date +%T)"
