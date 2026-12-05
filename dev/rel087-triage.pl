# Status lines of dev/upstream-bugs.md from the triage of 2026-12-04 (main's
# untracked dev/upstream-triage.md, not copied here), each brms one
# confirmed at the 0.87.0 consolidation by a source read of brms 2.23.0
# against 2.24.0 and stancode() (no compile; dev/rel087-log/triage/). On
# an LF copy (argv[0]); prints the result. "rep" replaces the entry's
# one-line "- Status: ..." line; "add" appends lines to its Status item.
use strict; use warnings;
my $c = "Confirmed at the 0.87.0 release";
my %ed = (
 "brms-1"  => [add => "  $c
  by a source read: `stan_log_lik_hurdle_cumulative()`\n  tests `nthres + 1` (`R/stan-likelihood.R`)."],
 "brms-2"  => [add => "  $c
  by a source read: the vector overloads of\n  `fun_softit.stan` divide elementwise (`./`)."],
 "brms-3"  => [rep => "- Status: not reported. Fixed in brms 2.24.0, with no NEWS line: it\n  draws by `qhurdle_negbinomial(runif())` (`R/distributions.R`), so\n  P(Y = 1 given Y > 0) is 0.3915 against the exact 0.3930 (0.5680 on\n  2.23.0). $c by a source read."],
 "brms-10" => [rep => "- Status: not reported. Does not reproduce on brms 2.24.0: its\n  `stancode()` reads `Csp_1`, `Csp_2` and `Csp_3`, one per column, where\n  2.23.0 reads `Csp_1` for all three. Fixed by brms PR #1913\n  (`R/formula-sp.R`), with no NEWS line. $c."],
 "brms-15" => [add => "  $c
  by a source read: `fun_cloglog.stan` forms the\n  cloglog's logs as `log_inv_cloglog()` and `log1m_inv_cloglog()`."],
 "brms-20" => [add => "  $c
  by a source read: `acat_probit` sums `log_Phi()`\n  terms with `log_sum_exp()`."],
 "brms-24" => [add => "  $c
  by a source read: `fun_com_poisson.stan` writes\n  `nu * (y * log_mu - lgamma(y + 1))`."],
 "brms-32" => [rep => "- Status: filed by others as brms#1923, fixed in brms 2.24.0:\n  `posterior_epred()` starts the sum at `lb` and reads `cdf(lb - 1)`; the\n  repro gives 3.3868613139 (3.9587628866 on 2.23.0).
  $c."],
 "brms-33" => [add => "  $c
  by a source read; at y = 2, mu = 2, shape = 4 it\n  gives -0.9880, as statmod does."],
 "brms-36" => [rep => "- Status: filed by others as brms#1948 (open), which also covers\n  `trunc()` on `cox()`."],
 "RTMB-8"  => [rep => "- Status: filed by others as RTMB#93 (closed); the fix is not in CRAN\n  RTMB 2.0."],
 "RTMB-9"  => [rep => "- Status: not reported. Partly covered by RTMB#95 (closed) and #100\n  (open); check RTMB's master before filing."],
 "RTMBdist-3" => [rep => "- Status: not reported. Fixed in RTMBdist 1.2.1: `pskewnorm()` and\n  `pvm()` tape."],
 "tmbstan-1" => [rep => "- Status: reported by the user, kaskr/tmbstan#33, closed. Fixed in\n  tmbstan 1.2.1. Nothing to file."],
 "Stan-2"  => [rep => "- Status: filed by others as stan-dev/math#2508, #3153 and #3434\n  (open)."],
 "reformulas-1" => [rep => "- Status: not reported. The same cause as reformulas#18 (open)."],
 "knitr-1" => [rep => "- Status: filed by others as knitr#1753, fixed by #2466; the regex is\n  still in CRAN knitr 1.52."],
 "gratia-1" => [rep => "- Status: not reported. Fixed in gratia 0.12.1: `derivative_step()`\n  picks `eps` by order and range."],
 "pkgcheck-1" => [rep => "- Status: reported upstream by others, pkgcheck issues #444 and #465\n  (open)."],
);
local $/; my $t = <>; my $n = 0;
my @p = split /(?=^### )/m, $t;
for my $e (@p) {
  my ($id) = $e =~ /^### (\S+)\. / or next;
  my $s = $ed{$id} or next;
  my ($how, $txt) = @$s;
  if ($how eq "rep") {
    $e =~ s/^- Status: [^\n]*\n(?!  )/$txt\n/m or die "no one-line status in $id\n";
  } else {
    $e =~ s/^(- Status: [^\n]*\n(?:  [^\n]*\n)*)/$1$txt\n/m or die "no status in $id\n";
  }
  $n++;
}
die "edited $n of " . scalar(keys %ed) . "\n" unless $n == keys %ed;
print join "", @p;
