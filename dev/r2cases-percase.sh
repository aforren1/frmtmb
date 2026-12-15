#!/usr/bin/env bash
# Lane r2cases, part 2: the switch-off result of each path on each of its
# cases, from dev/r2cases-out/pathoff/<path>/onoff.tsv: draws, draws the
# trigger fired and acted on, the outcome counts with the path on and off,
# and the draws on which each arm is worse. Writes
# dev/r2cases-out/pathoff/percase.tsv and percase.md.
#   bash dev/r2cases-percase.sh
# Run from the worktree root. Last line: "PERCASE MD DONE ...".
#
# Worse: by the rank below (lower is better; a warned shortfall beats a
# silent one, a correct fit beats both). REF-BEATEN and UNSCORED are not
# ranked: a draw that changes to or from them counts as "unranked".
# Reading per path, from the sums over its cases:
#   unreached        the trigger fired on no draw
#   needed           some draw is worse off, none worse on
#   harmful          some draw is worse on, none worse off
#   needed; harmful  both
#   not comparable   no ranked change, some unranked change
#   not judged       no outcome changes, but the warning class does (the
#                    corpus counts any warning, so it cannot score which)
#   harmless-off     no outcome or warning class changes
set -u
PO=dev/r2cases-out/pathoff
OUT=$PO/percase.tsv
printf 'path\tid\tdraws\tfired\tacted\toutcomes_on\toutcomes_off\tchanged\tworse_off\tworse_on\tunranked\twcls_changed\n' > "$OUT"
n=0
for f in "$PO"/*/onoff.tsv; do
  p=$(basename "$(dirname "$f")")
  awk -F'\t' -v p="$p" '
    BEGIN {
      rk["CORRECT-QUIET"] = 0; rk["CORRECT-WARNED"] = 1
      rk["CORRECT-REFUSED"] = 1; rk["WRONG-REFUSED-RIGHTLY"] = 0
      rk["SE-WRONG-WARNED"] = 2; rk["SHORT-WARNED"] = 2
      rk["SE-WRONG-SILENT"] = 3; rk["SHORT-SILENT"] = 3
    }
    NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
    {
      k = $c["id"]; a = $c["outcome_on"]; z = $c["outcome_off"]
      if (!(k in d)) ord[++m] = k
      d[k]++
      if ($c["fired"] == "TRUE") fi[k]++
      if ($c["acted"] == "TRUE") ac[k]++
      on[k, a]++
      of[k, z]++
      if (a != z) {
        ch[k]++
        if ((a in rk) && (z in rk)) {
          if (rk[z] > rk[a]) wf[k]++
          if (rk[a] > rk[z]) wn[k]++
        } else un[k]++
      } else if ($c["wcls_on"] != $c["wcls_off"]) wc[k]++
    }
    END {
      for (j = 1; j <= m; j++) {
        k = ord[j]; so = ""; sf = ""
        for (x in on) { split(x, q, SUBSEP); if (q[1] == k) so = so q[2] "=" on[x] " " }
        for (x in of) { split(x, q, SUBSEP); if (q[1] == k) sf = sf q[2] "=" of[x] " " }
        sub(/ $/, "", so); sub(/ $/, "", sf)
        printf "%s\t%s\t%d\t%d\t%d\t%s\t%s\t%d\t%d\t%d\t%d\t%d\n", p, k, d[k],
               fi[k], ac[k], so, sf, ch[k], wf[k], wn[k], un[k], wc[k]
      }
    }' "$f" >> "$OUT"
  n=$((n + 1))
done
echo "PERCASE DONE $n paths, $(($(wc -l < "$OUT") - 1)) path-case rows"
MD=$PO/percase.md
awk -F'\t' '
  NR == 1 { next }
  {
    p = $1
    if (!(p in nc)) ord[++m] = p
    nc[p]++; dr[p] += $3; fi[p] += $4; ac[p] += $5; ch[p] += $8
    wf[p] += $9; wn[p] += $10; un[p] += $11; wc[p] += $12
    rows[p] = rows[p] sprintf("| %s | %s | %d | %d | %d | %s | %s | %d | %d | %d | %d | %d |\n",
                              p, $2, $3, $4, $5, $6, $7, $8, $9, $10, $11, $12)
  }
  END {
    print "| path | cases | draws | fired | acted | changed | worse off | worse on | unranked | warning class changed | reading |"
    print "|---|---|---|---|---|---|---|---|---|---|---|"
    for (j = 1; j <= m; j++) {
      p = ord[j]
      if (fi[p] == 0) r = "unreached"
      else if (wf[p] > 0 && wn[p] > 0) r = "needed; harmful"
      else if (wf[p] > 0) r = "needed"
      else if (wn[p] > 0) r = "harmful"
      else if (un[p] > 0) r = "not comparable"
      else if (wc[p] > 0) r = "not judged"
      else r = "harmless-off"
      printf "| %s | %d | %d | %d | %d | %d | %d | %d | %d | %d | %s |\n", p,
             nc[p], dr[p], fi[p], ac[p], ch[p], wf[p], wn[p], un[p], wc[p], r
    }
    print ""
    print "| path | case | draws | fired | acted | outcomes on | outcomes off | changed | worse off | worse on | unranked | warning class changed |"
    print "|---|---|---|---|---|---|---|---|---|---|---|---|"
    for (j = 1; j <= m; j++) printf "%s", rows[ord[j]]
  }' "$OUT" > "$MD"
echo "PERCASE MD DONE $(grep -c '^| ' "$MD") table lines"
