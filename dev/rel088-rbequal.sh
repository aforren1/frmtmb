#!/usr/bin/env bash
# Whether the release tree's shipped code is lane routeb's tested tree
# (frmtmb-wt-routeb, its build f2), byte for byte, apart from the
# consolidation's cost edits: every file under R/, tests/, man/,
# extensions/ (machine output aside), and DESCRIPTION, NAMESPACE.
#   bash dev/rel088-rbequal.sh
set -u
R=/c/Users/adf44/source/r
A=$R/frmtmb-wt-rel088
B=$R/frmtmb-wt-routeb
L=$A/dev/rel088-log/rbq.list
lst() {
  (cd "$1" && { find R tests man extensions -type f; ls DESCRIPTION NAMESPACE; } |
     grep -vE '/_snaps/|testthat-problems\.rds|\.Rcheck/' | sort)
}
lst "$A" > "$L"
lst "$B" > "$L.b"
echo "files: release $(wc -l < "$L"), routeb $(wc -l < "$L.b"); only in one: $(comm -3 "$L" "$L.b" | wc -l)"
comm -3 "$L" "$L.b" | sed 's/^/  ONLY /'
n=0
while read -r p; do
  [ -f "$B/$p" ] || continue
  cmp -s "$A/$p" "$B/$p" || { echo "  DIFFERS $p"; n=$((n + 1)); }
done < "$L"
echo "RBEQUAL differing files: $n"
