# Consolidation edits of dev/test-backlog.md for 0.87.0, on an LF copy
# (argv[0]); the caller writes it back with CRLF. The lanes' section
# "Filed in the round of 2026-12-03" (one, with eight "From lane"
# subsections, from the union merge) becomes the release's section; the
# consolidation's items follow it; the CI pin HIGH and ppout's CDF-slot
# LOW get CLOSED lines.
local $/; my $t = <>;
my $n = 0;
$n += ($t =~ s/^## Filed in the round of 2026-12-03\n/## Filed at the 0.87.0 release (2026-12-04)\n/m);
my $cons = <<'X';
### From the consolidation

Record: `dev/round-20261203.md`.

- LOW. **`restart_rel_tol()` read `reltol` for `optimizer = "optim"`**
  (`R/fit.R`), which L-BFGS-B does not read and `optim_lbfgsb_ctrl()`
  now refuses, so the branch could not be reached (lane misc's review,
  item 2).
  CLOSED in the round of 2026-12-03 (consolidation): the branch is
  gone; test-optim-ctrl.R "the restart tolerance under optim reads
  factr, not reltol".
- LOW. **`allFit()` repeated `optim_lbfgsb_ctrl()`'s list of names**
  (`R/allfit.R`), so the two could drift apart (lane misc's review,
  item 2).
  CLOSED in the round of 2026-12-03 (consolidation): both read
  `optim_lbfgsb_names()` (`R/fit.R`); test-optim-ctrl.R "allFit()'s
  optim names are the ones the refusal accepts".
- LOW. **`softmax_dpar_se()` adds each theta predictor's new-level
  variance as if the predictors were independent** (`R/predict.R`).
  That is exact for one predictor and documented in its roxygen. With
  correlated `|p|` group terms on two or more thetas, the standard error
  of a mixing weight at a new level is approximate (lane misc's review,
  item 3). Measure it against draws before a fix.
- LOW. **brms 2.24.0 fixed brms#1828** (a factor multiplier of `mo()`):
  `stancode(y ~ mo(x) * f)` with a three-level `f` now writes one term
  per column (`Csp_1`, `Csp_2`), where 2.23.0 stopped with "replacement
  has 2 rows, data has 3" (`dev/rel087-log/probe/mo-factor.R`, not
  tracked). `test-mo-factor-re.R` still checks the log density against
  brms's program for numeric indicator columns, and `R/frame.R`'s
  `mo_term_entries()` doc describes 2.23.0. Compare with brms 2.24.0's
  own program for the factor.

X
$n += ($t =~ s/^(## Filed at the 0\.86\.0 release \(2026-12-01\)\n)/$cons$1/m);
$n += ($t =~ s/(  2\.24\.0\)\. Fix: the next round matches brms 2\.24\.0, then removes the\n  pin\.\n)/$1  CLOSED in the round of 2026-12-03 (consolidation): frmtmb matches\n  brms 2.24.0 (frmtmb 0.87.0), Suggests asks for `brms (>= 2.24.0)`, and\n  the 12 workflows are again as at 0.86.0 (fa9d0a46), with no pin.\n/);
$n += ($t =~ s/(  `cdf_log` pair with `log\(-expm1\(-z\)\)` would fix both\.\n)/$1  CLOSED in the round of 2026-12-03 (consolidation): lane trunc gave\n  both families a log-scale `cdf_log` pair, and the outputs take R's\n  `pexp()`, `qexp()`, `pweibull()` and `qweibull()`; see the record for\n  the merged build's numbers.\n/);
die "edits $n of 4\n" unless $n == 4;
print $t;
