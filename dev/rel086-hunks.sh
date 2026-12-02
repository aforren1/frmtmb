#!/usr/bin/env bash
# For each file two or more lanes edit, the functions that hold each
# lane's hunks against cdef52b7 (lane line numbers; diff on LF copies).
#   bash dev/rel086-hunks.sh
set -uo pipefail
export GIT_OPTIONAL_LOCKS=0
R=/c/Users/adf44/source/r
REL=$R/frmtmb-wt-rel086
T=$REL/dev/rel086-log/hunks
for f in R/fit.R R/se-check.R R/families.R R/frame.R R/predict-brms.R; do
  git -C "$REL" show "cdef52b7:$f" | tr -d '\r' > "$T/base"
  for l in ordmix drawlaw smallsilent gp; do
    tr -d '\r' < "$R/frmtmb-wt-$l/$f" > "$T/lane"
    cmp -s "$T/base" "$T/lane" && continue
    diff "$T/base" "$T/lane" | grep -E '^[0-9]' | while read -r h; do
      s=$(printf '%s' "$h" | sed -E 's/^[0-9,]+[acd]([0-9]+).*/\1/')
      fn=$(head -n "$s" "$T/lane" | grep -nE '^[A-Za-z_.][A-Za-z0-9_.]* <- function' | tail -1)
      echo "$f $l $h  in ${fn:-<top>}"
    done
  done
done
