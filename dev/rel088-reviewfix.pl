#!/usr/bin/perl
# The release review's text items (dev/reviews/2026-12-08-rel088.md): F3
# (quantile-regression costs measured on the merged build, one fit at a
# time: the work cap 34.4 s at 200 rows and 53.6 s at 20000 rows, the
# skewed sets 0.96 to 5.69 s, the refused attempt 0.00 to 0.20 s;
# dev/rel088-kt/out/aldglobal2-*.txt), L8 (no thousands separator) and L9
# (gp() start multipliers 1.28 and 1.48, dev/rel088-kt/out/gpjoint-sum.txt).
# Each edit is an exact paragraph replacement; a file's line endings are
# kept. Scope "common" applies to every NEWS copy (the release tree's, the
# release commit's and the routeb commit's base); "final" to the release
# tree's alone (a line in routeb's bullets, carried by the routeb commit as
# a recorded hunk).
#   perl dev/rel088-reviewfix.pl <set> <file> [final]
use strict; use warnings;
my ($set, $f, $final) = @ARGV;
open my $h, '<:raw', $f or die "$f: $!"; local $/; my $s = <$h>; close $h;
my $crlf = $s =~ /\r\n/;
$s =~ s/\r\n/\n/g;
my @news = (
  [common => "  ran on, and 11 of the 43", "  ran on, and 11 of the 43"],
  [common => "  with one `z` far out) the search took 1.3 to 7.7 s on 42 of the 43 it\n",
             "  with one `z` far out) the search took 0.96 to 5.69 s on 42 of the 43 it\n"],
  [common => "  that reaches the work cap (`options(frmtmb.ald_scale_work = )`) stops\n  after 1.5 to 3 minutes (87 to 90 s at 12 and 200 rows, 84 to 161 s\n  at 20000 on a loaded machine), keeps the highest point it found and\n  warns that the fit is local;",
             "  that reaches the work cap (`options(frmtmb.ald_scale_work = )`) stops\n  after 34.4 s at 200 rows and 53.6 s at 20000 rows, one fit at a time.\n  It keeps the highest point it found and warns that the fit is local;"],
  [common => "  as before, after an attempt that took 0.1 s (an `mm()` term on 120\n  rows) to 0.9 s (a nested model on 2000 rows that needed too much\n  memory);",
             "  as before, after an attempt that took 0.00 s (an `mm()` term on 120\n  rows) to 0.20 s (a nested model on 2000 rows that needed too much\n  memory);"],
  [common => "  starts multiply the time of such a fit by about 1.3, and of\n  `gp(x, x2, by = g, iso = FALSE)` by about 1.4.",
             "  starts multiply the time of such a fit by 1.28, and of\n  `gp(x, x2, by = g, iso = FALSE)` by 1.48."],
  [final => "On 2,280 fits of the calibration grids", "On 2280 fits of the calibration grids"],
);
my @fam = (
  [x => "#' 43 s at 5000), and 1.3 to 7.7 s on skewed and heavy-tailed errors\n",
        "#' 43 s at 5000), and 0.96 to 5.69 s on skewed and heavy-tailed errors\n"],
  [x => "#' so and keeps the highest point the search found. The same work cap\n#' stops the search after 1.5 to 3 minutes; the fit keeps the highest\n#' point found and warns that it is local.",
        "#' so and keeps the highest point the search found. The same work cap\n#' stops the search after 34.4 s at 200 rows and 53.6 s at 20000 rows,\n#' one fit at a time; the fit keeps the highest point found and warns\n#' that it is local."],
);
my @fq = (
  [x => "#' 0.1 s for an `mm()` term on 120 rows, and 0.9 s for a nested model on\n",
        "#' 0.00 s for an `mm()` term on 120 rows, and 0.20 s for a nested model on\n"],
);
my @gp = (
  [x => "#' short, by up to 7.3. The starts multiply the time of a fit by about\n#' 1.3, and by about 1.4 for `gp(by = g)` with `iso = FALSE`.\n",
        "#' short, by up to 7.3. The starts multiply the time of a fit by 1.28,\n#' and by 1.48 for `gp(by = g)` with `iso = FALSE`.\n"],
);
my %sets = (news => \@news, fam => \@fam, fq => \@fq, gp => \@gp);
my $n = 0;
for my $e (@{$sets{$set} or die "set $set"}) {
  my ($scope, $old, $new) = @$e;
  next if $old eq $new;
  next if $scope eq 'final' && !$final;
  next if $scope eq 'common' && 0;
  my $c = () = $s =~ /\Q$old\E/g;
  die "$f: expected one match, found $c, for: " . substr($old, 0, 60) . "\n" unless $c == 1;
  $s =~ s/\Q$old\E/$new/;
  $n++;
}
$s =~ s/\n/\r\n/g if $crlf;
open $h, '>:raw', $f or die; print $h $s; close $h;
print "$f: $n edits\n";
