#!/bin/sh
# The bin-2 steps after a record, as dev/brmsport-bin2-all.sh runs them:
# survey, verdicts, ledger, generate; then every file they write is
# compared with the base (259949fc) without CR bytes (core.autocrlf is
# true, so git stores LF and R writes CRLF here).
#   sh dev/port224-post.sh <tag> > dev/port224-log/post-<tag>.txt 2>&1
cd "$(dirname "$0")/.." || exit 1
. dev/port224-env.sh
tag=${1:-base}
mkdir -p dev/port224-log
"$RS" dev/brmsport-bin2-survey.R > dev/port224-log/survey-$tag.txt 2>&1
echo "survey exit $?"
"$RS" dev/brmsport-bin2-verdicts-2t.R > dev/port224-log/v2t-$tag.txt 2>&1
echo "verdicts-2t exit $?"
"$RS" dev/brmsport-bin2-verdicts-2p.R > dev/port224-log/v2p-$tag.txt 2>&1
echo "verdicts-2p exit $?"
"$RS" dev/brmsport-bin2-ledger.R > dev/port224-log/ledger-$tag.txt 2>&1
echo "ledger exit $?"
"$RS" dev/brmsport-bin2-gen.R > dev/port224-log/gen-$tag.txt 2>&1
echo "gen exit $?"
for f in dev/brmsport-bin2-*.tsv dev/brmsport-bin2-summary.md \
  dev/brmsport-bin2/*/test-brms-suite-bin2-*.R; do
  if git cat-file -e 259949fc:"$f" 2>/dev/null; then
    git show 259949fc:"$f" | tr -d '\r' > dev/port224-log/base.tmp
    tr -d '\r' < "$f" > dev/port224-log/new.tmp
    if cmp -s dev/port224-log/base.tmp dev/port224-log/new.tmp; then
      echo "SAME $f"; else echo "DIFFERS $f"; fi
  else
    echo "NEW $f"
  fi
done
rm -f dev/port224-log/base.tmp dev/port224-log/new.tmp
tail -8 dev/brmsport-bin2-summary.md
