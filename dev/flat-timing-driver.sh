#!/usr/bin/env bash
# Lane flat (round R1): dev/flat-timing.R on every CONTROL case of the
# corpus copy (the [JOIN] sample's 151 controls, draw 0), one R process per
# case, two at a time (odd and even lines of the list). Writes
# dev/flat-out/timing/<id>.tsv; final line "DRIVER DONE".
cd /c/Users/adf44/source/r/frmtmb-wt-flat || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
mkdir -p dev/flat-out/timing dev/flat-out/timing-log
ls dev/flat-corpus/cases | grep '^c-' | sed 's/[.]R$//' > dev/flat-out/timing-ids.txt
lane() {
  par=$1
  awk -v p="$par" 'NR % 2 == p' dev/flat-out/timing-ids.txt | while read -r id; do
    t0=$(date +%s)
    timeout 3600 "$R" dev/flat-timing.R "$id" dev/flat-out/timing \
      > "dev/flat-out/timing-log/$id.log" 2>&1
    echo "lane$par $id rc=$? $(( $(date +%s) - t0 ))s"
  done
  echo "LANE $par DONE"
}
lane 0 &
pa=$!
lane 1 &
pb=$!
wait $pa $pb
echo "DRIVER DONE $(ls dev/flat-out/timing/*.tsv | wc -l) case files of $(wc -l < dev/flat-out/timing-ids.txt)"
