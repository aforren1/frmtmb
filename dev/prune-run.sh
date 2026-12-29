#!/usr/bin/env bash
# Corpus arms of the pruning round, one process per case and arm.
#   bash dev/prune-run.sh <out-root> <procs> <arm>=<off> [<arm>=<off> ...]
# <off>: none, all, or paths separated by commas. IDS: the cases (default
# every one). Draws are the [JOIN] sample (DEFECT 0 to 4, others 0), or
# every draw with FULL=1. The arms of one case run next to each other, so
# their times share the machine's load.
set -u
LIB="${LIB:-C:/Users/adf44/source/r/rellib-r32}"
root="$1"; procs="$2"; shift 2
IDS=${IDS:-$(ls dev/fitcorpus/cases | sed 's/[.]R$//')}
for x in "$@"; do mkdir -p "$root/${x%%=*}/logs"; done
for id in $IDS; do for x in "$@"; do echo "$id ${x%%=*} ${x#*=}"; done; done |
  FULL="${FULL:-0}" xargs -P "$procs" -L1 bash -c '
    out="$1/$3"
    [ -s "$out/calls/$2.tsv" ] && exit 0
    if [ "$FULL" != 1 ]; then case "$2" in d-*) export FC_MAX_DRAWS=5;; *) export FC_MAX_DRAWS=1;; esac; fi
    bash dev/fitcorpus/rscript.sh dev/prune-run.R "$0" "$out" "$2" "$4" > "$out/logs/$2.log" 2>&1' "$LIB" "$root"
echo "PRUNE-RUN DONE $(for x in "$@"; do a=${x%%=*}; echo -n "$a=$(ls "$root/$a/calls" | wc -l) "; done)"
