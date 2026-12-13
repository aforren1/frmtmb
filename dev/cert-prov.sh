#!/usr/bin/env bash
# Lane cert: provenance and spelling scan of the shipped files this lane
# changed or added (git status minus dev/), against bb39de74: a pattern
# whose count rose is printed. Read-only git (show, status).
cd C:/Users/adf44/source/r/frmtmb-wt-cert || exit 1
export GIT_OPTIONAL_LOCKS=0
pats='dev/|design section|design-cert|dcert|dsynth|d089|round R1|lane |lane-|backlog|analys|behaviour|colour|recognis|optimis|minimis|maximis|favour|centre|organis|normalis|parametris|summaris|catalogue|modelling|labelled|travell|licence'
tmp=$(mktemp)
for f in $(git status --porcelain | awk '{print $2}' | grep -vE '^dev/'); do
  [ -f "$f" ] || continue
  git show bb39de74:"$f" > "$tmp" 2>/dev/null || : > "$tmp"
  for p in $(echo "$pats" | tr '|' '\n' | tr ' ' '~'); do
    q=$(echo "$p" | tr '~' ' ')
    n=$(grep -ci -- "$q" "$f"); o=$(grep -ci -- "$q" "$tmp")
    [ "$n" -gt "$o" ] && echo "$f '$q' $o -> $n"
  done
done
rm -f "$tmp"
echo "PROV SCAN DONE"
