#!/usr/bin/env bash
# Provenance and form grep of every line the release tree adds to a
# shipped file against 259949fc: dev/ paths, lane names, round or review
# labels, backlog-looking ids, em dashes, `<<-` in package code, and
# lines over 80 columns in R/ and tests/. Shipped: R/, man/, tests/,
# vignettes/, inst/, NEWS.md, README*, _pkgdown.yml, DESCRIPTION, in
# core and every extension.
#   bash dev/rel088-provgrep.sh > dev/rel088-log/provgrep.txt
set -uo pipefail
export GIT_OPTIONAL_LOCKS=0
REL=/c/Users/adf44/source/r/frmtmb-wt-rel088
cd "$REL"
T=$(mktemp -d "$REL/dev/rel088-log/pg.XXXXXX"); trap 'rm -rf "$T"' EXIT
SHIP='^(extensions/[^/]+/)?(R/|man/|tests/|vignettes/|inst/|NEWS\.md$|README|_pkgdown\.yml$|DESCRIPTION$)'
{ git ls-files -m; git ls-files --others --exclude-standard; } | sort -u |
  grep -E "$SHIP" > "$T/paths"
LANES='aldglobal2|compoisk|gpdraw|gpjoint|nlpole2|parity4|port224|seremeas|silent3|slopes2'
n=0
while IFS= read -r p; do
  if git cat-file -e "259949fc:$p" 2>/dev/null; then
    git show "259949fc:$p" | tr -d '\r' > "$T/b"
  else
    : > "$T/b"
  fi
  tr -d '\r' < "$p" > "$T/n"
  diff "$T/b" "$T/n" | grep -E '^> ' | sed 's/^> //' > "$T/add"
  n=$((n + $(wc -l < "$T/add")))
  grep -nE "dev/|\b($LANES)\b|round of 20|review|backlog|\bitem [0-9]{3,}|#[0-9]{4}\b" "$T/add" |
    grep -vE 'brms#[0-9]+|brms #[0-9]+' | sed "s|^|PROV $p: |"
  grep -n $'\xe2\x80\x94' "$T/add" | sed "s|^|EMDASH $p: |"
  case "$p" in
    R/*|extensions/*/R/*) grep -n '<<-' "$T/add" | sed "s|^|SUPERASSIGN $p: |" ;;
  esac
  case "$p" in
    R/*|extensions/*/R/*|tests/*|extensions/*/tests/*)
      awk -v p="$p" 'length > 80 { print "WIDE " p ": " length ": " $0 }' "$T/add" ;;
  esac
done < "$T/paths"
echo "PROVGREP $(wc -l < "$T/paths") shipped paths, $n added lines"
