#!/usr/bin/env bash
# Lane r2cases, part 2, review punch list: open_end_rescue and
# nl_fit_off_saddle on and off again with their corrected off bodies
# (open_end_rescue keeps open_end_probe(); nl_fit_off_saddle keeps its
# verdicts and drops only the restart), then the switch-off table and the
# per-case tables with the generated reading.
#   bash dev/r2cases-po-drive4.sh
# Run from the worktree root. Last line: "R2CASES PO DRIVE4 DONE ...".
set -u
LIB="C:/Users/adf44/source/r/rellib-r31"
PO=dev/r2cases-out/pathoff
bash dev/fitcorpus/rscript.sh dev/r2cases-pathoff.R "$LIB" open_end_rescue,nl_fit_off_saddle "$PO" > "$PO/d4.log" 2>&1
bash dev/fitcorpus/rscript.sh dev/r2cases-pathoff.R "$LIB" table "$PO" > "$PO/table4.log" 2>&1
bash dev/r2cases-percase.sh > dev/r2cases-percase.log 2>&1
echo "R2CASES PO DRIVE4 DONE $(tail -n 1 "$PO/d4.log"); $(tail -n 1 "$PO/table4.log"); $(tail -n 1 dev/r2cases-percase.log)"
