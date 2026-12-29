#!/usr/bin/env bash
# Test files with some fit paths off, one process per file.
#   bash dev/prune-tests.sh <out-dir> <procs> <off> <mask|starts> [files...]
# Default files: core's suite and every extension's.
set -u
LIB="C:/Users/adf44/source/r/rellib-r32"
out="$1"; procs="$2"; off="$3"; mode="$4"; shift 4
mkdir -p "$out/logs"
[ $# -eq 0 ] && set -- tests/testthat/test-*.R extensions/*/tests/testthat/test-*.R
# big files first, so the last process does not run alone
ls -S "$@" | xargs -P "$procs" -I{} bash -c '
  f="$1"; b=$(echo "$f" | sed "s#extensions/##; s#/tests/testthat/#-#; s#tests/testthat/##")
  bash dev/fitcorpus/rscript.sh dev/prune-tests.R "$0" "$f" "$2" "$3" "$4" > "$4/logs/$b.log" 2>&1' "$LIB" {} "$off" "$mode" "$out"
echo "PRUNE-TESTS DONE files $# results $(ls "$out/res" | wc -l) bad $(awk -F'\t' 'FNR>1 && ($4>0||$5>0)' "$out"/res/*.tsv | wc -l)"
