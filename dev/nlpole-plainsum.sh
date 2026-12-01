#!/usr/bin/env bash
# Lane nlpole: sum the RESULT lines of a plain-tier log per package, and
# count the per-file logs whose lib: line does not name wt-nlpole-lib.
#   bash dev/nlpole-plainsum.sh <tag>   (e.g. nlpole-plain20)
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole/dev/release || exit 1
awk '/^== .* files ==$/ { p = $2 }
  /^RESULT/ { n[p]++; for (i = 3; i <= NF; i++) { split($i, kv, "=");
    s[p, kv[1]] += kv[2] } }
  END { for (q in n) printf "%s files=%d pass=%d fail=%d err=%d skip=%d warn=%d\n",
    q, n[q], s[q, "pass"], s[q, "fail"], s[q, "err"], s[q, "skip"],
    s[q, "warn"] }' "$1.log" | sort
echo "files without the lane's lib: $(grep -L "wt-nlpole-lib" "$1-files"/* | wc -l)"
tail -n 1 "$1.log"
