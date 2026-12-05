#!/usr/bin/env bash
# Remove the brms 2.23.0 pin of 51f65ffe ("brms pinned 2026-12-02") from
# the 12 workflows it touched: each workflow takes its 0.86.0 bytes
# (fa9d0a46), with the line endings of the release checkout. Then prints,
# file by file, whether the result equals fa9d0a46's blob.
#   bash dev/rel087-ci.sh
set -euo pipefail
export GIT_OPTIONAL_LOCKS=0
cd /c/Users/adf44/source/r/frmtmb-wt-rel087
for wf in $(git diff --name-only fa9d0a46 51f65ffe -- .github/workflows/); do
  if [ "$(tr -dc '\r' < "$wf" | head -c 1 | wc -c)" -gt 0 ]; then
    git show "fa9d0a46:$wf" | tr -d '\r' | sed 's/$/\r/' > "$wf"
  else
    git show "fa9d0a46:$wf" | tr -d '\r' > "$wf"
  fi
  a=$(git rev-parse "fa9d0a46:$wf"); b=$(git hash-object "$wf")
  [ "$a" = "$b" ] && echo "equal  $wf $a" || echo "DIFFER $wf $a $b"
done
echo "pinned lines left: $(grep -rlc 'brms@2.23.0\|brms pinned' .github/workflows/ | wc -l)"
