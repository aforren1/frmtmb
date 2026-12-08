#!/bin/sh
# Rerun the bin-2 survey and generator and compare every file they write
# with the committed base (259949fc), byte for byte. Output in
# dev/port224-log/repro-<tag>.txt.
#   sh dev/port224-repro.sh <tag>
cd "$(dirname "$0")/.." || exit 1
. dev/port224-env.sh
tag=${1:-base}
mkdir -p dev/port224-log dev/brmsport-bin2-log
"$RS" dev/brmsport-bin2-survey.R > dev/port224-log/survey-$tag.txt 2>&1
echo "survey exit $?"
"$RS" dev/brmsport-bin2-gen.R > dev/port224-log/gen-$tag.txt 2>&1
echo "gen exit $?"
for f in dev/brmsport-bin2-survey.tsv dev/brmsport-bin2-groups.tsv \
  dev/brmsport-bin2/adapted-ids.txt dev/brmsport-bin2/*/test-brms-suite-bin2-*.R; do
  if git cat-file -e 259949fc:"$f" 2>/dev/null; then
    # core.autocrlf is true here: the checkout and R's writeLines() both
    # write CRLF, and git stores LF, so compare without CR bytes
    git show 259949fc:"$f" | tr -d '\r' > dev/port224-log/base.tmp
    tr -d '\r' < "$f" > dev/port224-log/new.tmp
    if cmp -s dev/port224-log/base.tmp dev/port224-log/new.tmp; then
      echo "SAME $f"; else echo "DIFFERS $f"; fi
  else
    echo "NEW $f"
  fi
done
rm -f dev/port224-log/base.tmp dev/port224-log/new.tmp
