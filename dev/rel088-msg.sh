#!/usr/bin/env bash
# A lane's commit message, verbatim from the "## Commit message" section of
# its findings (the section runs to the next "## " heading or the end): a
# fenced block's fence lines dropped, a common indentation removed, blank
# lines at both ends dropped, and the trailer added where the lane left it
# out. Read by dev/rel088-commit.sh and by the release record's check.
#   bash dev/rel088-msg.sh <findings file>
set -euo pipefail
trailer="Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
tr -d '\r' < "$1" |
  awk '/^## Commit message[[:space:]]*$/ { on = 1; next }
       on && /^## / { exit }
       on { print }' |
  { grep -vE '^[[:space:]]*```' || true; } |
  awk '{ l[NR] = $0
         if ($0 ~ /[^[:space:]]/) { match($0, /^ */); if (min == "" || RLENGTH < min) min = RLENGTH } }
       END { for (i = 1; i <= NR; i++) print substr(l[i], min + 1) }' |
  sed -e :a -e '/^\n*$/{$d;N;ba' -e '}' | sed '/./,$!d' > "${TMPDIR:-/tmp}/rel088-msg.$$"
m="${TMPDIR:-/tmp}/rel088-msg.$$"
[ -s "$m" ] || { echo "no commit message in $1" >&2; rm -f "$m"; exit 1; }
cat "$m"
if ! grep -qxF "$trailer" "$m"; then printf '\n%s\n' "$trailer"; fi
rm -f "$m"
