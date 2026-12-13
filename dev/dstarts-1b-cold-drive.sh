#!/usr/bin/env bash
# Lane dstarts, phase 1b punch round 1: the cold-start policy rerun on
# every policy-sample case that passes a user start, two at a time.
#   nohup bash dev/dstarts-1b-cold-drive.sh dev/dstarts-1b-out > dev/dstarts-1b-cold-drive.log 2>&1 &
set -u
out="$1"; mkdir -p "$out/logs"
printf '%s\n' "d-nb-cens-start30 0,1,2,3,4" "d-nb-cens-start40 0,1,2,3,4" \
  "d-nb-plateau-start25 0,1,2,3,4" "d-nl-hill-step 0,1,2,3,4" \
  "d-nl-pole-reslope 0,1,2,3,4" "d-nl-ridge-weakprior 0,1,2,3,4" \
  "d-prior-start-zero-density 0,1,2,3,4" "c-ext-ode-lincmt-re 0" \
  "c-ext-ode-theoph 0" | xargs -P 2 -L 1 bash -c \
  "bash dev/dstarts-1b-rs.sh dev/dstarts-1b-policy-cold.R '$out' \$0 \$1 > '$out/logs/policy-cold-'\$0'.log' 2>&1"
echo "COLD DONE $(date +%T) $(ls "$out/policy-cold" | wc -l) case files"
