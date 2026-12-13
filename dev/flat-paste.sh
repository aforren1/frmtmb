#!/usr/bin/env bash
# Lane flat: fills each generated block of dev/flat-findings.md
# (<!-- BEGIN name --> ... <!-- END name -->) with the log it names, so no
# number in a block is typed. Blocks: join (dev/flat-join.log), timing
# (dev/flat-timing-sum.log), state (dev/flat-state.log), sediff
# (dev/flat-sediff.log), test (dev/flat-out/test-ref.log), ob
# (dev/flat-ob-join.log).
cd /c/Users/adf44/source/r/frmtmb-wt-flat || exit 1
f=dev/flat-findings.md
fill() {
  name=$1; src=$2
  [ -f "$src" ] || { echo "no $src"; return; }
  awk -v n="$name" -v s="$src" '
    $0 == "<!-- BEGIN " n " -->" { print; print "```"; while ((getline l < s) > 0) print l; print "```"; skip = 1; next }
    $0 == "<!-- END " n " -->" { skip = 0 }
    !skip { print }' "$f" > "$f.tmp" && mv "$f.tmp" "$f"
}
fill join dev/flat-join.log
fill timing dev/flat-timing-sum.log
fill state dev/flat-state.log
fill sediff dev/flat-sediff.log
fill test dev/flat-out/test-ref.log
fill ob dev/flat-ob-join.log
fill join2 dev/flat-join2.log
fill session dev/flat-out/session-driver.log
fill base dev/flat-out/session-base-driver.log
fill punch dev/flat-out/punch-driver.log
echo PASTE DONE
