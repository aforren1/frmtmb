#!/usr/bin/env bash
# Lane dcert (d089) phase 1b: runs dev/dcert-probe.R one R process per case,
# two lanes at a time: lane A every draw of the 34 DEFECT cases with a
# scored draw (dev/dcert-1b/defect-ids.txt); lane B draws 0 to 4 of every
# CONTROL and NOREPRO case (dev/dcert-1b/control-ids.txt). Each case has a
# 1-hour limit. Writes dev/dcert-1b/probe/<id>.tsv, logs to
# dev/dcert-1b/probe-log/, and a final line "DRIVER DONE".
# Start from the worktree root:
#   nohup bash dev/dcert-probe-driver.sh > dev/dcert-1b/driver.log 2>&1 &
cd /c/Users/adf44/source/r/frmtmb-wt-dcert || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
mkdir -p dev/dcert-1b/probe dev/dcert-1b/probe-log
lane() {
  list=$1; maxd=$2; name=$3
  while read -r id; do
    [ -z "$id" ] && continue
    t0=$(date +%s)
    timeout 3600 "$R" dev/dcert-probe.R "$id" "$maxd" dev/dcert-1b/probe \
      > "dev/dcert-1b/probe-log/$id.log" 2>&1
    rc=$?
    echo "$name $id rc=$rc $(( $(date +%s) - t0 ))s"
  done < "$list"
  echo "LANE $name DONE"
}
lane dev/dcert-1b/defect-ids.txt 20 A &
pa=$!
lane dev/dcert-1b/control-ids.txt 5 B &
pb=$!
wait $pa $pb
echo "DRIVER DONE $(ls dev/dcert-1b/probe/*.tsv | wc -l) case files"
