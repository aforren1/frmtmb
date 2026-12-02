# Consolidation edits of dev/test-backlog.md for 0.86.0, on an LF copy
# (argv[0]); the caller writes it back with CRLF.
local $/; my $t = <>;
my $n = 0;
$n += ($t =~ s/^## Filed in the round of 2026-11-30\n/## Filed at the 0.86.0 release (2026-12-01)\n/m);
my $cons = <<'X';
### From the consolidation

Record: `dev/round-20261130.md`.

- **LOW. A fit reported at autoscale's pre-fit optimum skips
  `se_edge_sd()`**: `cov_from_hessian0()` returns `prefit_cov()` before
  `se_edge_sd()` runs (`R/se-check.R`), so `gp_exact_white()`'s `NaN`
  for a certified white length scale is not applied there, while the
  gp() boundary message can still be said. Lane gp found no exact gp()
  fit that autoscale pre-fits and measured none
  (`dev/gp-findings.md`, the 0.85.0 recheck, cumse bullet). Build one
  (a gp() beside a random slope far from zero) before a fix.

X
$n += ($t =~ s/^(## Filed at the 0\.85\.0 release \(2026-11-30\)\n)/$cons$1/m);
my $closed = "  CLOSED in the round of 2026-11-30 (consolidation): re_centered_exact()\n" .
  "  is TRUE only where `K` has the joint precision's dimensions and `Qc`\n" .
  "  factors, so such a fit takes a not-centered fit's routes and\n" .
  "  joint_lossy_warn() reads the same answer; test-ranef-centered.R.\n";
$n += ($t =~ s/(`joint_lossy_warn\(\)`'s message and the route cannot disagree\.\n)/$1$closed/);
die "edits $n of 3\n" unless $n == 3;
print $t;
