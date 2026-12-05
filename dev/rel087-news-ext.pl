# Extension NEWS of 0.87.0, on an LF copy (argv[0] is the package name,
# argv[1] the file); the caller writes it back with CRLF. The development
# heading takes the version, and a "Needs frmtmb 0.87.0" line follows it,
# as frmtmb.latent 0.7.5 has. frmtmb.sample: the union merge interleaved
# four lanes' preamble lines with the bullets; one preamble now names
# every reason, and the bullets are grouped (draws and predictions,
# default priors, log_lik()).
my $pkg = shift; local $/; my $t = <>; my $n = 0;
my %ver = ("frmtmb.sample" => "0.31.0", "frmtmb.survival" => "0.5.0",
           "frmtmb.eam" => "0.15.0", "frmtmb.latent" => "0.8.0");
my %needs = (
 "frmtmb.survival" => "Needs frmtmb 0.87.0: `refit()` of a `cox()` fit reads that core's\n`refit()`, which builds a family's rows again from the new response.\n",
 "frmtmb.eam" => "Needs frmtmb 0.87.0: the new test of `refit()` of a `gddm()` fit\nreads that core's `refit()`.\n",
 "frmtmb.latent" => "Needs frmtmb 0.87.0: only that core reads the rule by which\n`mixture_mvn()` gives the standard error of a mixing weight, and a\ntest checks it.\n",
 "frmtmb.sample" => "Needs frmtmb 0.87.0: brms's `com_poisson` is a family of its own\nthere, the tests fit `ordbeta()`, and `posterior_predict()` calls\n`pp_output_draw()` and the other `pp_output_*()` functions of the\nsampling API.\n");
my $v = $ver{$pkg} or die "no version for $pkg\n";
$n += ($t =~ s/\A# \Q$pkg\E \(development version\)\n\n/# $pkg $v\n\n$needs{$pkg}\n/);
if ($pkg eq "frmtmb.sample") {
  my ($head, $dev, $rest) = $t =~ /\A(.*?\n\n.*?\n\n)(.*?)(\n# frmtmb\.sample 0\.30\.1\n.*)\z/s or die "no split\n";
  my @pre = ($dev =~ /^(Needs [^\n]*\n(?:[^*\n][^\n]*\n)*)/mg);
  die "preambles " . scalar(@pre) . " of 3\n" unless @pre == 3;
  $dev =~ s/^Needs [^\n]*\n(?:[^*\n][^\n]*\n)*\n?//mg;
  my @b = split /(?=^\* )/m, $dev;
  s/\n+\z/\n/ for @b;
  die "bullets " . scalar(@b) . " of 10\n" unless @b == 10;
  # merge order: trunc 1, compois 2, ordbeta 1, ppout 6
  my @order = (@b[4 .. 9], @b[1 .. 3], $b[0]);
  $t = $head . join("", @order) . $rest;
  $n++;
}
if ($pkg eq "frmtmb.survival") {
  $n += ($t =~ s/\* BREAKING: The quantiles/* BREAKING: the quantiles/);
  $n += ($t =~ s/  again from the new response, on the fit's knots\. Before, it kept the old times'\n  rows, so the refit was silently another model\./  again from the new response, on the fit's knots. Before, it kept the\n  old times' rows, so the refit was silently another model./);
}
my %want = ("frmtmb.sample" => 2, "frmtmb.survival" => 3, "frmtmb.eam" => 1, "frmtmb.latent" => 1);
die "edits $n of $want{$pkg}\n" unless $n == $want{$pkg};
print $t;
