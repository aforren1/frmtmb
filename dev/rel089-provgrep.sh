#!/usr/bin/env bash
# Provenance and form grep of every line the release tree adds to a
# shipped file against bb39de74: dev/ paths, lane names, round or review
# labels, backlog-looking ids, em dashes, `<<-` in package code, and
# lines over 80 columns in R/ and tests/. Shipped: R/, man/, tests/,
# vignettes/, inst/, NEWS.md, README*, _pkgdown.yml, DESCRIPTION, in
# core and every extension.
#   bash dev/rel089-provgrep.sh > dev/rel089-log/provgrep.txt
set -uo pipefail
export GIT_OPTIONAL_LOCKS=0
REL=/c/Users/adf44/source/r/frmtmb-wt-rel089
cd "$REL"
T=$(mktemp -d "$REL/dev/rel089-log/pg.XXXXXX"); trap 'rm -rf "$T"' EXIT
SHIP='^(extensions/[^/]+/)?(R/|man/|tests/|vignettes/|inst/|NEWS\.md$|README|_pkgdown\.yml$|DESCRIPTION$)'
{ git ls-files -m; git ls-files --others --exclude-standard; } | sort -u |
  grep -E "$SHIP" > "$T/paths"
LANES='nestq|hmmst|sedrop|dcorpus|dstarts|dcert|dcond|dsynth|d089'
n=0
while IFS= read -r p; do
  if git cat-file -e "bb39de74:$p" 2>/dev/null; then
    git show "bb39de74:$p" | tr -d '\r' > "$T/b"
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
