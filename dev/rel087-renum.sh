#!/usr/bin/env bash
# Write the renumbered dev/upstream-bugs.md back (CRLF as the release
# checkout has it), and apply each lane's number map (dev/rel087-upstream.pl)
# to the files of the merged tree that cite a renumbered entry. Each file
# keeps its line endings.
#   bash dev/rel087-renum.sh
set -euo pipefail
cd /c/Users/adf44/source/r/frmtmb-wt-rel087
put() {  # src target: write src (LF) to target with target's line endings
  if [ "$(tr -dc '\r' < "$2" | head -c 1 | wc -c)" -gt 0 ]; then sed 's/$/\r/' "$1" > "$2"; else cp "$1" "$2"; fi
}
put dev/rel087-log/ub.new2 dev/upstream-bugs.md
for spec in cox:dev/cox-findings.md cox:dev/reviews/2026-12-03-cox.md \
            ordbeta:dev/ordbeta-findings.md ordbeta:dev/reviews/2026-12-03-ordbeta.md \
            ppout:dev/ppout-findings.md ppout:dev/ppout-dwq.R ppout:R/pp-output.R \
            ppout:dev/reviews/2026-12-03-ppout.md ppout:dev/reviews/2026-12-03-ppout-fix.md; do
  l=${spec%%:*}; f=${spec#*:}
  tr -d '\r' < "$f" > dev/rel087-log/rn.lf
  perl dev/rel087-upstream.pl "$l" dev/rel087-log/rn.lf > dev/rel087-log/rn.new
  echo "$f ($l): $(diff dev/rel087-log/rn.lf dev/rel087-log/rn.new | grep -c '^>') lines"
  put dev/rel087-log/rn.new "$f"
done
echo "left: $(grep -rlE 'brms-ppout-[0-9]' R tests dev extensions --include='*.R' --include='*.md' | grep -v rel087 | tr '\n' ' ')"
