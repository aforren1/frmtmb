#!/usr/bin/env bash
# Lane certlow: rerun listed audit files (pkg file per line in $1) on the
# lane build under the audit tracer, two at a time; per-file logs in
# dev/certlow-a5/. Last line: "A5 DONE".
cd /c/Users/adf44/source/r/frmtmb-wt-certlow
while read -r p f; do
  [ -n "$p" ] || continue
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 2; done
  ( bash dev/certlow-audit-one.sh after "$p" "$f" > "dev/certlow-a5/$p--$(basename "$f" .R).txt" 2>&1 ) &
done < "$1"
wait
for t in dev/certlow-a5/*.txt; do echo "$(basename "$t" .txt): $(grep -a "^RESULT" "$t" | tail -1)"; grep -a "^DETAIL" "$t" | grep -v "DETAIL SKIP" | cut -c1-300; done
echo "A5 DONE"
