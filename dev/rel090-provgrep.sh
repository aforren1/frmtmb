#!/usr/bin/env bash
# Provenance and form grep of every line the release tree adds to a
# shipped file against a7d3a6d2: dev/ paths, lane names, round or review
# labels, backlog-looking ids, em dashes, `<<-` in package code, and
# lines over 80 columns in R/ and tests/. Shipped: R/, man/, tests/,
# vignettes/, inst/, NEWS.md, README*, _pkgdown.yml, DESCRIPTION, in
# core and every extension.
#   bash dev/rel090-provgrep.sh > dev/rel090-log/provgrep.txt
set -uo pipefail
export GIT_OPTIONAL_LOCKS=0
REL=/c/Users/adf44/source/r/frmtmb-wt-r90merge
cd "$REL"
T=$(mktemp -d "$REL/dev/rel090-log/pg.XXXXXX"); trap 'rm -rf "$T"' EXIT
SHIP='^(extensions/[^/]+/)?(R/|man/|tests/|vignettes/|inst/|NEWS\.md$|README|_pkgdown\.yml$|DESCRIPTION$)'
{ git diff --name-only a7d3a6d2 2>/dev/null; git ls-files --others --exclude-standard; } | sort -u |
  grep -E "$SHIP" > "$T/paths"
LANES='base3|r2cases|startchk|runoff|certlow|olre'
n=0
while IFS= read -r p; do
  if git cat-file -e "a7d3a6d2:$p" 2>/dev/null; then
    git show "a7d3a6d2:$p" | tr -d '\r' > "$T/b"
  else
    : > "$T/b"
  fi
  tr -d '\r' < "$p" > "$T/n"
  diff "$T/b" "$T/n" | grep -E '^> ' | sed 's/^> //' > "$T/add"
  n=$((n + $(wc -l < "$T/add")))
  grep -nE "dev/|\b($LANES)\b|round of 20|review|backlog|lane (cert|flat)|\bR[1-4]\b|\bd-[a-z0-9]+-[a-z0-9-]+|\[JOIN\]|corpus|\bitem [0-9]{3,}|#[0-9]{4}\b" "$T/add" |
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
