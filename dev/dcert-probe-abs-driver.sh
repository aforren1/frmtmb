#!/usr/bin/env bash
# Lane dcert (d089) phase 1b punch round 1: runs dev/dcert-probe-abs.R one R
# process per case, two lanes (lane A: every draw of the 34 DEFECT cases of
# dev/dcert-1b/defect-ids.txt; lane B: draws 0 to 4 of every case of
# dev/dcert-1b/control-ids.txt). Writes dev/dcert-1b/probe-abs/<id>.tsv and
# a final line "DRIVER DONE".
#   nohup bash dev/dcert-probe-abs-driver.sh > dev/dcert-1b/driver-abs.log 2>&1 &
cd /c/Users/adf44/source/r/frmtmb-wt-dcert || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
mkdir -p dev/dcert-1b/probe-abs dev/dcert-1b/probe-abs-log
lane() {
  while read -r id; do
    [ -z "$id" ] && continue
    t0=$(date +%s)
    timeout 3600 "$R" dev/dcert-probe-abs.R "$id" "$2" dev/dcert-1b/probe-abs \
      > "dev/dcert-1b/probe-abs-log/$id.log" 2>&1
    echo "$3 $id rc=$? $(( $(date +%s) - t0 ))s"
  done < "$1"
  echo "LANE $3 DONE"
}
lane dev/dcert-1b/defect-ids.txt 20 A &
pa=$!
lane dev/dcert-1b/control-ids.txt 5 B &
pb=$!
wait $pa $pb
echo "DRIVER DONE $(ls dev/dcert-1b/probe-abs/*.tsv | wc -l) case files"
