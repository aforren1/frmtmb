#!/usr/bin/env bash
# Core NEWS of 0.87.0: the union merge left one development heading with
# the lanes' sections in merge order, three of them "## Families" and
# five with no blank line before the heading. This renames the heading,
# adds the lead bullet, groups the sections by topic (the three Families
# sections become one) and writes the file back with CRLF. It reads the
# section ranges from the merged file's headings and stops unless it
# finds exactly the 12 sections the merge gave.
#   bash dev/rel087-news.sh
set -euo pipefail
cd /c/Users/adf44/source/r/frmtmb-wt-rel087
T=$(mktemp -d dev/rel087-log/news.XXXXXX)
tr -d '\r' < NEWS.md > "$T/lf"
head -1 "$T/lf" | grep -qx '# frmtmb (development version)' || { echo "no development heading"; exit 1; }
end=$(grep -n '^# frmtmb 0.86.0$' "$T/lf" | cut -d: -f1)
sed -n "2,$((end - 1))p" "$T/lf" > "$T/dev"
sed -n "$end,\$p" "$T/lf" > "$T/rest"
# one file per section, body without its heading and trailing blanks
awk -v d="$T" '/^## /{ n++; f = d "/s" n; print > (d "/h" n); next }
               n { print > f }' "$T/dev"
n=$(ls "$T"/h* | wc -l); [ "$n" = 12 ] || { echo "found $n sections, not 12"; exit 1; }
body() { sed -e '/./,$!d' "$T/s$1" | sed -e ':a' -e '/^\n*$/{$d;N;ba' -e '}'; }
want="Censoring and truncation|Nonlinear formulas|Families|Ordinal and categorical families|Families|Families|Smooths|Mixing weights|Fitting|Model comparison|Gaussian processes|Predictions"
got=$(for i in $(seq 1 12); do sed 's/^## //' "$T/h$i"; done | paste -sd'|')
[ "$got" = "$want" ] || { echo "sections differ: $got"; exit 1; }
{
  echo "# frmtmb 0.87.0"
  echo
  echo "* frmtmb now matches brms 2.24.0. Where an item below names brms"
  echo "  2.24.0, frmtmb now does what brms 2.24.0 does, or brms 2.24.0 now"
  echo "  agrees with frmtmb. The tests that compare with brms read brms"
  echo "  2.24.0, and Suggests asks for \`brms (>= 2.24.0)\`."
  sec() { echo; echo "## $1"; echo; shift; local first=1; for i in "$@"; do
            [ $first = 1 ] || echo; first=0; body "$i"; done; }
  sec "Families" 3 5 6
  sec "Ordinal and categorical families" 4
  sec "Censoring and truncation" 1
  sec "Nonlinear formulas" 2
  sec "Smooths" 7
  sec "Mixing weights" 8
  sec "Fitting" 9
  sec "Model comparison" 10
  sec "Gaussian processes" 11
  sec "Predictions" 12
  echo
  cat "$T/rest"
} > "$T/new"
# style: lowercase after BREAKING:, brms issue numbers as brms#N
sed -i -e 's/^\* BREAKING: A fit with two/* BREAKING: a fit with two/' -e 's/brms #\([0-9]\)/brms#\1/g' "$T/new"
# every bullet line of the merged section is in the new one
a=$(sed -n '/^[*] /p;/^  /p' "$T/dev" | sed 's/brms #/brms#/g; s/^\* BREAKING: A fit/* BREAKING: a fit/' | sort | md5sum)
nend=$(grep -n '^# frmtmb 0.86.0$' "$T/new" | cut -d: -f1)
b=$(sed -n "2,$((nend - 1))p" "$T/new" | sed -n '/^[*] /p;/^  /p' | grep -vF -e '* frmtmb now matches brms 2.24.0.' -e '  2.24.0, frmtmb now does what' -e '  agrees with frmtmb. The tests' -e '  2.24.0, and Suggests asks' | sort | md5sum)
[ "$a" = "$b" ] || { echo "bullet lines differ"; exit 1; }
cmp -s "$T/rest" <(sed -n "$nend,\$p" "$T/new") || { echo "0.86.0 and older moved"; exit 1; }
sed 's/$/\r/' "$T/new" > NEWS.md
rm -rf "$T"
echo "NEWS DONE: $(grep -c '^## ' <(sed -n "1,$((nend - 1))p" NEWS.md)) sections; over 80 columns: $(sed -n "1,$((nend - 1))p" NEWS.md | tr -d '\r' | awk 'length > 80' | wc -l)"
