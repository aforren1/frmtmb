#!/usr/bin/env bash
# Release review of 0.85.0: every lane's NEWS bullet (its development
# section) against the release's 0.85.0 section, whitespace-normalized.
R=/c/Users/adf44/source/r
sec() { tr -d '\r' < "$1" | awk -v h="$2" 'index($0, h) == 1 {f = 1; next} /^# / {if (f) exit} f'; }
bul() { perl -0ne 'for (split /\n(?=\* )|\n\n+/) { s/\s+/ /g; s/^ //; s/ $//; print "$_\n" if /\S/ && !/^##/ }'; }
O=$R/frmtmb-wt-rel085/dev/reviews/rel085-review-out
sec "$R/frmtmb-wt-rel085/NEWS.md" "# frmtmb 0.85.0" | bul > "$O/news-rel.b"
for l in gratia cumse slopecenter parity3 smoothsd aldglobal nlpole quadanchor; do
  sec "$R/frmtmb-wt-$l/NEWS.md" "# frmtmb (development version)" | bul > "$O/news-$l.b"
  n=0; miss=0
  while IFS= read -r b; do
    n=$((n+1))
    grep -qxF -- "$b" "$O/news-rel.b" || { miss=$((miss+1)); echo "$l MISSING: ${b:0:160}"; }
  done < "$O/news-$l.b"
  echo "$l: $n paragraphs, $miss not verbatim in the release"
done
