#!/usr/bin/env bash
# Lane startchk step 0: dev/startchk-s0.R over the gated moved cases,
# two processes at a time. Run from the worktree root.
lib="$1"
mkdir -p dev/startchk-out/s0-logs
ids="d-slope-grbyz d-slope-yz30 d-gp-by-step d-gp-byiso-step d-gp-hbypois d-gp-hsgp-sigz d-ald-qz-sigz d-nl-hill3-probe-hole19 d-nl-pole-reslope d-nl-ridge-weakprior d-slope-corclamp-short"
echo $ids | tr ' ' '\n' | xargs -P 2 -I{} bash -c \
  'bash dev/fitcorpus/rscript.sh dev/startchk-s0.R "$0" {} 0,1,2,3,4 > dev/startchk-out/s0-logs/{}.log 2>&1' "$lib"
echo "STARTCHK S0 DRIVE DONE $(date +%T)"
