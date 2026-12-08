#!/usr/bin/perl
# The consolidation's random-slope cost edit (main's decision of
# 2026-12-08: NEWS and the help state costs measured on the merged build,
# one fit at a time; dev/rel088-kt/out/slopes2-mscostsum.txt after lane
# routeb's merge: median 3.0, worst 5.7 over fits of 0.05 s or more, two
# 200-row fits of 0.01 s at the timer's resolution read 8 and 9). Applied
# to the release tree's file and to the release commit's copy alike;
# keeps each file's line endings.
#   perl dev/rel088-costedit.pl <NEWS.md|R/fit.R|R/autoscale.R> <file>
use strict; use warnings;
my ($kind, $f) = @ARGV;
open my $h, '<:raw', $f or die "$f: $!"; local $/; my $s = <$h>; close $h;
my $nl = $s =~ /\r\n/ ? "\r\n" : "\n";
my $E = qr/\r?\n/;
my $ok;
if ($kind eq 'NEWS.md') {
  $ok = $s =~ s/  such fits\)\. The cost is a median of 3\.2 times 0\.87\.1's fit time and at${E}  worst 6\.3 times \(REML, two slopes, a year column, 200 rows\), at the${E}  same memory \(median 1 times, at worst 1\.29 times\)\./  such fits). Measured one fit at a time, the cost is a median of 3.0${nl}  times 0.87.1's fit time. Over fits of 0.05 seconds or more it is at${nl}  worst 5.7 times (two slopes, a year column, 1000 rows). The memory is${nl}  the same (median 1.01 times, at worst 1.29 times)./;
} elsif ($kind eq 'R/fit.R') {
  $ok = $s =~ s/#'   This costs a median of 3\.2 times the single fit's time, at worst 6\.3${E}#'   times \(measured on gaussian, poisson and REML fits with one and two${E}#'   slopes at 200 to 5000 rows\), at the same memory; `autoscale = FALSE`/#'   This costs a median of 3.0 times the single fit's time, at the same${nl}#'   memory. Over fits of 0.05 seconds or more it costs at worst 5.7 times${nl}#'   (gaussian, poisson and REML fits, one or two slopes, 200 to 5000 rows,${nl}#'   one fit at a time). `autoscale = FALSE`/;
} elsif ($kind eq 'R/autoscale.R') {
  $ok = $s =~ s/#' the single fit's bit for bit\. The cost is a median of 3\.2 times the${E}#' single fit's time, at worst 6\.3, at the same memory\./#' the single fit's bit for bit. The cost is a median of 3.0 times the${nl}#' single fit's time, at worst 5.7 over fits of 0.05 seconds or more, at${nl}#' the same memory./;
}
die "no match in $f for $kind\n" unless $ok;
open $h, '>:raw', $f or die; print $h $s; close $h;
print "edited $f\n";
