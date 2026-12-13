#!/usr/bin/env bash
# Lane flat (round R1), punch list: the rerun of dev/flat-accept-driver.sh on the new build, into accept2. Runs dev/flat-accept.R one R process per case, two
# at a time, on lane dcert's draws: lane A every draw of the 34 DEFECT
# cases (dev/flat-ids-defect.txt), lane B draws 0 to 4 of the 158 CONTROL
# and NOREPRO cases (dev/flat-ids-control.txt). 1-hour limit per case.
# Writes dev/flat-out/accept2/<id>.tsv, logs in dev/flat-out/accept2-log/,
# final line "DRIVER DONE".
#   nohup bash dev/flat-accept-driver.sh > dev/flat-out/accept2-driver.log 2>&1 &
cd /c/Users/adf44/source/r/frmtmb-wt-flat || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
mkdir -p dev/flat-out/accept2 dev/flat-out/accept2-log
lane() {
  list=$1; maxd=$2; name=$3
  while read -r id; do
    [ -z "$id" ] && continue
    t0=$(date +%s)
    timeout 3600 "$R" dev/flat-accept.R "$id" "$maxd" dev/flat-out/accept2 \
      > "dev/flat-out/accept2-log/$id.log" 2>&1
    rc=$?
    echo "$name $id rc=$rc $(( $(date +%s) - t0 ))s"
  done < "$list"
  echo "LANE $name DONE"
}
lane dev/flat-ids-defect.txt 20 A &
pa=$!
lane dev/flat-ids-control.txt 5 B &
pb=$!
wait $pa $pb
echo "DRIVER DONE $(ls dev/flat-out/accept2/*.tsv | wc -l) case files"
