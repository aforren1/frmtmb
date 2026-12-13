#!/usr/bin/perl
# Consolidation edits of dev/test-backlog.md for 0.89.0. Starts from the
# file after the d089 merge, rebuilt by dev/rel089-d089-backlog.pl into
# dev/rel089-log/, so it can be rerun.
#   1. Each R1 lane's CLOSED lines ("## Backlog lines" of its findings)
#      go directly under the item they close, wrapped to 72 columns and
#      indented two spaces; lane cert's line that waited on the merged
#      build is closed with the merged build's numbers.
#   2. A new section "## Filed at the 0.89.0 release (<date>)" goes just
#      above "## Filed at the 0.88.0 release (2026-12-07)", one "### From
#      lane <lane>" subsection per R1 lane with its new items verbatim
#      from its findings, and "### From the consolidation"
#      (dev/rel089-backlog-cons.md).
# Writes CRLF, as the release checkout has the file.
#   perl dev/rel089-backlog.pl <date>
use strict; use warnings;
use Text::Wrap qw(wrap $columns);
$columns = 73;
my $date = shift or die "date";
my $R = 'C:/Users/adf44/source/r';
my $rel = "$R/frmtmb-wt-rel089";
sub slurp { my ($p) = @_; open my $f, '<:raw', $p or die "$p: $!";
  local $/; my $t = <$f>; close $f; $t =~ s/\r//g; return $t; }
sub lines { my ($p, $a, $b) = @_; my @l = split /\n/, slurp($p), -1;
  my @s = @l[$a - 1 .. $b - 1]; pop @s while @s && $s[-1] eq ''; return @s; }
my $tmp = "$rel/dev/rel089-log/backlog-after-d089.md";
system("perl", "$rel/dev/rel089-d089-backlog.pl", $tmp) == 0 or die "d089 rebuild";
my $t = slurp($tmp);
my @L = split /\n/, $t, -1;
pop @L if @L && $L[-1] eq '';
# the first line of the item whose header line matches, and the item's
# last line (before the blank line that ends it)
sub item_end {
  my ($re) = @_;
  my @hit = grep { $L[$_] =~ /^- / && $L[$_] =~ $re } 0..$#L;
  die "item not found or not unique: $re (" . scalar(@hit) . ")" unless @hit == 1;
  my $i = $hit[0];
  $i++ while $i + 1 <= $#L && $L[$i + 1] ne '';
  return $i;
}
sub closed {
  my ($lane, $text) = @_;
  my $s = wrap('  ', '  ', "CLOSED in round R1 (lane $lane): $text");
  return split /\n/, $s;
}
my @closes = (
  [qr/A non-zero optimizer code next to separation silences the/, 'cert',
   'separation is an edge and no longer sets se_explained; the code-9 report gives separation and the group boundary on 20 of 20 draws (0.88.0: separation only), test-cert.R'],
  [qr/A "Boundary fit" message certifies gp\(\) fits that are short/, 'cert',
   'an edge on a fit that is not certified is not said on its own; with lane flat\'s flat test on the merged 0.89.0 build, d-gp-hbypois is "undetermined" on 20 of 20 draws, with one frmtmb_cert_undetermined warning (reasons flat, gp_basis, gp_white), no edge message, and the SEs of sdgp(gpx2) and lscale(gpx2) NaN (dev/rel089-ms3-flat.R)'],
  [qr/The main fit-correctness warnings carry no class of their/, 'cert',
   'the lost-SE, not-PD and failed-Hessian warnings are frmtmb_cert_se, the nonlinear alias warning frmtmb_cert_undetermined, the importance-rounds warning frmtmb_cert_short; the family fit checks, warn_nonfinite_cov() and solve_joint_precision() keep no class (out of R1\'s list)'],
  [qr/`diagnose\(\)`'s "No convergence problems detected" and/, 'cert',
   'diagnose() prints the certificate, the same verdict frm() raised, in place of the line'],
  [qr/`\?frm` says the SE check always runs at the fit/, 'cert',
   '`se` says when the check waits and that a short stop keeps sdreport()\'s SEs'],
  [qr/The diagnostics vignette reads `frm_allfit\(\)` agreement as/, 'cert',
   'step 4 says agreement shows a local maximum, not the highest; step 7 says the gain is local'],
  [qr/frmtmb\.latent's `hmm_starts\(\)` muffles its refits'/, 'hmmst',
   'the refits\' warnings and messages reach the caller once per class with their classes and refit indexes; a refit frm() warned on is "warned", and $best is chosen after the loop from the whole table: the original if within mode_tol of the top, else the highest unwarned candidate, else the highest warned one (probe D4, grad_tol 1e-9, seed 4101: frmtmb_conv_gradient of refits 5 and 6 now raised). At the release (consolidation): the class is frmtmb_cert_short; "warned" is a certificate that is not "certified" or "certified, edge", the original\'s included, so a doubted original is displaced by a candidate refit that is not warned; a certificate condition is raised once per class and reasons.'],
  [qr/A nested-quadrature fit that escape_stationary\(\) moves reports/, 'nestq',
   'quad_nest_fit() escapes on the Laplace objective before anchoring and a later restart is kept only where the rule anchored at its end gains (then re-settled); dstarts-nest.R: 0 of 30 runs above the reference (0.88.0: 24 of 30), new core test pins it on 20 ulp draws.'],
  [qr/A family fit check or the nonlinear flat message removes/, 'sedrop',
   'each verdict records the parameters it names (se_explain()) and se_report() drops only those; run R2 boundary message 20 of 20 beside the alias (0.88.0: 0 of 20).'],
  [qr/MEDIUM\. The linear separation certificate ignores a prior\./, 'sedrop',
   'the certificate is sought only among directions no proper prior moves (sep_prior_free()); d-sep-linear-prior CORRECT-QUIET on 20 of 20 (0.88.0: SE-WRONG-WARNED 20 of 20); no-prior twin still warns 20 of 20.'],
);
my %ins;
for my $c (@closes) {
  my $e = item_end($c->[0]);
  push @{$ins{$e}}, closed($c->[1], $c->[2]);
  # the flat fix reopened the gp() item; its line, as written then
  if ($c->[2] =~ /^an edge on a fit that is not certified/) {
    push @{$ins{$e}}, (
    q{  REOPENED by the 0.89.0 flat fix (dev/rel089-log.md, "Flat fix"): main},
    q{  decided "one direction, one verdict" on 2026-12-10, so the flat test},
    q{  does not read sdgp(gpx2) and lscale(gpx2), which the gp_basis edge and},
    q{  the boundary (gpwhite) name; d-gp-hbypois and d-gp-hsgp-sigz are again},
    q{  "edge" with the "Boundary fit" message on 20 of 20 draws each},
    q{  (dev/rel089-flatfix/join.log). test-gp-white-limit.R pins the same},
    q{  reading at its point as a correct edge; only a search from other},
    q{  starts tells them apart (R2).},
    );
  }
}
my @out;
for my $i (0..$#L) {
  push @out, $L[$i];
  push @out, @{$ins{$i}} if $ins{$i};
}
# the new section
my %new = (
  cert   => ["$R/frmtmb-wt-cert/dev/cert-findings.md", 542, 552],
  flat   => ["$R/frmtmb-wt-flat/dev/flat-findings.md", 934, 954],
  nestq  => ["$R/frmtmb-wt-nestq/dev/nestq-findings.md", 621, 661],
  sedrop => ["$R/frmtmb-wt-sedrop/dev/sedrop-findings.md", 1010, 1031],
);
my @sec = ("## Filed at the 0.89.0 release ($date)", '',
           'Record: `dev/round-20261209.md`. Lane hmmst filed no new item.', '');
for my $l (qw(cert flat nestq sedrop)) {
  my @b = lines(@{$new{$l}});
  die "$l: block does not start with an item" unless $b[0] =~ /^- (LOW|MEDIUM|HIGH)/;
  push @sec, "### From lane $l", '', @b, '';
}
my $cons = slurp("$rel/dev/rel089-backlog-cons.md");
$cons =~ s/\n+\z//;
push @sec, split(/\n/, $cons), '';
my $next = '## Filed at the 0.88.0 release (2026-12-07)';
my ($at) = grep { $out[$_] eq $next } 0..$#out;
die "no 0.88.0 section" unless defined $at;
splice @out, $at, 0, @sec;
open my $o, '>:raw', "$rel/dev/test-backlog.md" or die;
print $o join("\r\n", @out), "\r\n";
close $o;
printf "closed lines under %d items; new section %d lines; file %d lines\n",
  scalar(@closes), scalar(@sec), scalar(@out);
