#!/bin/bash
# Lane nlpole2: summarize the ROW lines of dev/nlpole2-repro.R logs per
# design and hole: rows, rows short of GLOB by more than 0.01, the range
# of the shortfall, rows with a warning, rows with the pole-start message.
# Usage: bash dev/nlpole2-sum.sh <log>...
for f in "$@"; do
  arm=$(grep -m1 "^lib:" "$f" | awk '{print $NF=="" ? "" : $0}' | sed 's/.*arm: \([a-z]*\).*/\1/')
  grep "^ROW" "$f" | awk -v arm="$arm" -F'|' '
    { split($1, h, " "); key = h[2] " hole " h[4]
      split($4, s, " "); sh = s[2] + 0
      n[key]++
      if (sh > 0.01) { bad[key]++ }
      if (!(key in lo) || sh < lo[key]) lo[key] = sh
      if (!(key in hi) || sh > hi[key]) hi[key] = sh
      if ($2 !~ /warn - /) w[key]++
      if ($2 ~ /nl_pole_start/) p[key]++ }
    END { for (k in n) printf "SUM %s %s | rows %d | short > 0.01: %d | short %.3f to %.3f | warned %d | pole message %d\n", arm, k, n[k], bad[k] + 0, lo[k], hi[k], w[k] + 0, p[k] + 0 }' | sort
done
