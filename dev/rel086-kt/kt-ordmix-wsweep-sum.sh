#!/usr/bin/env bash
# frmtmb 0.86.0 consolidation, lane ordmix 5653: the counts the record took
# "by awk" from dev/ordmix-r86-wsweep.R's TSVs. Not a lane script: the lane
# ran this count by hand. No R process.
# Per arm, run (A0 = starts = 0, D = default) and weight: seeds, pairs
# DIFFERENT from weights 1 (the script's own p9 rule), the largest
# |per-unit logLik - weights 1's|, and fits with a convergence code other
# than 0.
#   bash dev/rel086-kt/kt-ordmix-wsweep-sum.sh <wsweep.tsv> [...]
set -u
for f in "$@"; do
  awk -F'\t' '
    FNR == 1 { next }
    {
      k = $1 " " $2 " " $4 " w " $5
      n[k]++
      if ($9 == "TRUE") d[k]++
      a = ($7 < 0) ? -$7 : $7
      if (a > m[k]) m[k] = a
      if ($10 != 0) c[k]++
    }
    END {
      for (k in n) {
        printf "WSWEEP %s seeds %d different %d max|dll| %.3g code!=0 %d\n",
               k, n[k], d[k] + 0, m[k], c[k] + 0
      }
    }' "$f" | sort
done
echo "WSWEEP-SUM done"
