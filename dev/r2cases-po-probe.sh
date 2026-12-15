#!/usr/bin/env bash
# Lane r2cases, part 2: the trigger probe. Draw 0 of every path's cases,
# path on (traced) and off, no references yet; two processes, the paths
# split in two lists. Then the switch-off table of the probe.
#   bash dev/r2cases-po-probe.sh
# Run from the worktree root. Last line: "R2CASES PO PROBE DONE ...".
set -u
LIB="C:/Users/adf44/source/r/rellib-r31"
OUT=dev/r2cases-out/po-probe
mkdir -p "$OUT"
A=nl_basis_descent,fit_recovery_starts,mixture_starts,elf_quad_attempt,escape_stationary,frechet_ridge_gain,gev_xi_slope,mo_search,nonfinite_not_converged
B=optimizer_from_best,quad_sd_up_escape,elf_sawtooth_mark,elf_scan_late,open_end_rescue,prior_conflict_escape,nl_fit_off_saddle,sd_up_escape,natural_finish
export FC_MAX_DRAWS=1
bash dev/fitcorpus/rscript.sh dev/r2cases-pathoff.R "$LIB" "$A" "$OUT" > "$OUT/a.log" 2>&1 &
p1=$!
bash dev/fitcorpus/rscript.sh dev/r2cases-pathoff.R "$LIB" "$B" "$OUT" > "$OUT/b.log" 2>&1
wait $p1
unset FC_MAX_DRAWS
bash dev/fitcorpus/rscript.sh dev/r2cases-pathoff.R "$LIB" table "$OUT" > "$OUT/table.log" 2>&1
echo "R2CASES PO PROBE DONE $(tail -n 1 "$OUT/a.log"); $(tail -n 1 "$OUT/b.log"); $(tail -n 1 "$OUT/table.log")"
