#!/usr/bin/env bash
# rel089 flat fix: fill the generated blocks of the "Flat fix" section of
# dev/rel089-log.md from join.log and gap.log.
cd /c/Users/adf44/source/r/frmtmb-wt-rel089 || exit 1
f=dev/rel089-log.md
fill() {
  awk -v n="$1" -v s="$2" '
    $0 == "<!-- BEGIN " n " -->" { print; print "```"; while ((getline l < s) > 0) print l; print "```"; skip = 1; next }
    $0 == "<!-- END " n " -->" { skip = 0 }
    !skip { print }' "$f" > "$f.tmp" && mv "$f.tmp" "$f"
}
fill join dev/rel089-flatfix/join.log
fill gap dev/rel089-flatfix/gap.log
echo PASTE DONE
