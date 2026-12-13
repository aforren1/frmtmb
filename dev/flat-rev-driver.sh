#!/usr/bin/env bash
# Reviewer of lane flat: dev/flat-rev-accept.R one R process per case, ONE
# at a time (the second R slot stays free for probes). DEFECT cases at 20
# draws, CONTROL and NOREPRO cases at 5. Writes dev/flat-rev-out/accept/,
# logs in dev/flat-rev-out/accept-log/, final line "REV DRIVER DONE".
#   bash dev/flat-rev-driver.sh <defect-ids> <control-ids>
cd /c/Users/adf44/source/r/frmtmb-wt-flat || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export GIT_OPTIONAL_LOCKS=0
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
mkdir -p dev/flat-rev-out/accept dev/flat-rev-out/accept-log
run() {
  list=$1; maxd=$2
  while read -r id; do
    id=$(echo "$id" | tr -d '\r')
    [ -z "$id" ] && continue
    t0=$(date +%s)
    timeout 3600 "$R" dev/flat-rev-accept.R "$id" "$maxd" dev/flat-rev-out/accept \
      > "dev/flat-rev-out/accept-log/$id.log" 2>&1
    rc=$?
    echo "$id rc=$rc $(( $(date +%s) - t0 ))s"
  done < "$list"
}
run "$1" 20
run "$2" 5
echo "REV DRIVER DONE $(ls dev/flat-rev-out/accept/*.tsv | wc -l) case files"
