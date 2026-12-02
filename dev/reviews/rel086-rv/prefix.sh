#!/usr/bin/env bash
# names read with $ on sdr-like and joint_center objects; report names that
# are a strict prefix of another name in the same set
cd /c/Users/adf44/source/r/frmtmb-wt-rel086
out=dev/reviews/rel086-rv
tail='[$][A-Za-z_.][A-Za-z0-9_.]*'
for pat in 'sdr[A-Za-z0-9_]*' '(jc|cen|cj)' ; do
  grep -ohE "\\b${pat}${tail}" R/*.R | sed 's/.*[$]//' | sort -u > "$out/n.txt"
  echo "== $pat: $(wc -l < "$out/n.txt") names"
  while read -r a; do
    awk -v a="$a" 'index($0, a) == 1 && $0 != a { print a " -> " $0 }' "$out/n.txt"
  done < "$out/n.txt"
done
