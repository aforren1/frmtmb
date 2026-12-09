#!/usr/bin/env bash
# Lane dstarts, phase 1b punch round 1: which model classes the corpus
# holds, for the retirement candidates. Counts case files of the corpus
# copy whose text matches each pattern, by kind (d- DEFECT, c- CONTROL,
# n- NOREPRO), and lists the ids. A pattern is a reading of how a case
# writes the model; the list is what a reviewer checks.
#   bash dev/dstarts-1b-classes.sh   (log dev/dstarts-1b-classes.log)
cd dev/dstarts-corpus-out/fitcorpus/cases
row() {
  name="$1"; pat="$2"
  ids=$(grep -l -E "$pat" *.R 2>/dev/null | sed 's/[.]R$//')
  d=$(echo "$ids" | grep -c '^d-'); c=$(echo "$ids" | grep -c '^c-')
  n=$(echo "$ids" | grep -c '^n-')
  echo "$name | DEFECT $d CONTROL $c NOREPRO $n | $(echo $ids)"
}
row "mo() term (mo_search)" 'mo\('
row "skew_normal (escape_stationary's declared point)" 'skew_normal'
row "mixture() or hmm() (stationary points passed on; mixture_starts)" 'mixture\(|hmm\(|mixture_mvn'
row "quantile_elf (elf_sawtooth_mark, elf_scan_late, elf_quad_attempt)" 'quantile_elf'
row "a prior (prior_conflict_escape)" 'prior *='
row "a prior bound lb/ub (open_end_rescue, nonfinite_not_converged)" 'lb *=|ub *='
row "s() or t2() smooth (smooth_sd_refit)" '[^a-z_]s\(|t2\('
row "gp() (gp_start_scan, gp_second_descent)" 'gp\('
row "quadrature = TRUE or importance (G8)" 'quadrature *= *TRUE|importance *='
row "frechet or gev (G10 family checks)" 'frechet|gev\('
row "nonlinear body (nl_fit_off_saddle, nl_basis_descent, nl_sign_probe, nl_pole_escape)" 'nl *= *TRUE|nlf\(|lf\('
