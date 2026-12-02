#!/usr/bin/env bash
# Lane drawlaw, 5478: the new level's 90% and 98% widths of each arm of a
# prototype or lane log against brms 2.23.0's (dev/drawlaw-out/brms-1.txt),
# and the in-sample MAE beside brms's. No R process.
#   bash dev/drawlaw-csum.sh <log> [<arm> ...]   (arms default: norm dirc)
set -u
cd C:/Users/adf44/source/r/frmtmb-wt-rel086 || exit 1
log="$1"; shift
arms="${*:-norm dirc}"
awk -v arms="$arms" '
  FNR == 1 { f++ }
  f == 1 && /^== / && / brms / {
    id = $2
    for (i = 1; i <= NF; i++) {
      if ($i == "mae") bm[id] = $(i + 1)
      if ($i == "w90") b90[id] = $(i + 1)
      if ($i == "w98") b98[id] = $(i + 1)
    }
    next
  }
  f == 2 && /^== / { id = $2; next }
  f == 2 && /^  [a-z]+ +mae / {
    arm = $1
    if (index(" " arms " ", " " arm " ") == 0) next
    m = $3; w90 = ""; w98 = ""
    for (i = 1; i <= NF; i++) {
      if ($i == "w90") w90 = $(i + 1)
      if ($i == "w98") w98 = $(i + 1)
    }
    line = sprintf("%-9s %-5s mae %8.4f (brms %8.4f, ratio %.3f)", id, arm,
                   m, bm[id], (bm[id] > 0 ? m / bm[id] : 0))
    if (w90 != "" && b90[id] > 0) {
      line = line sprintf(" | w90 %8.3f / %8.3f = %.3f | w98 %8.3f / %8.3f = %.3f",
                          w90, b90[id], w90 / b90[id], w98, b98[id],
                          w98 / b98[id])
      n[arm]++
      l90[arm] += (w90 / b90[id] > 1 ? log(w90 / b90[id]) : -log(w90 / b90[id]))
      l98[arm] += (w98 / b98[id] > 1 ? log(w98 / b98[id]) : -log(w98 / b98[id]))
    }
    print line
  }
  END {
    for (a in n) {
      printf "arm %-5s fits %d | mean |log ratio to brms| w90 %.3f w98 %.3f\n",
             a, n[a], l90[a] / n[a], l98[a] / n[a]
    }
  }' C:/Users/adf44/source/r/frmtmb-wt-drawlaw/dev/drawlaw-out/brms-1.txt "$log"
