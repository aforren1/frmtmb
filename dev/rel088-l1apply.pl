#!/usr/bin/perl
# Release review L1: apply the sentence splits of dev/rel088-log/l1/pairs.txt
# (blocks "=== FILE <path>", "=== OLD", "=== NEW", "=== END") to one file,
# keeping its line endings. With --report, apply nothing and print, per
# block, whether its OLD text occurs in the file (1) or not (0).
#   perl dev/rel088-l1apply.pl <pairs> <tree path> <file> [--report]
use strict; use warnings;
my ($pairs, $want, $f, $rep) = @ARGV;
open my $p, '<', $pairs or die; my @l = <$p>; close $p;
s/\r?\n$// for @l;
my (@blocks, $file, $mode, @o, @n);
for my $x (@l) {
  if ($x =~ /^=== FILE (.+)$/) { $file = $1; next; }
  if ($x eq '=== OLD') { $mode = 'o'; @o = (); @n = (); next; }
  if ($x eq '=== NEW') { $mode = 'n'; next; }
  if ($x eq '=== END') { push @blocks, [$file, join("\n", @o) . "\n", join("\n", @n) . "\n"] if $file eq $want; $mode = ''; next; }
  push @o, $x if ($mode // '') eq 'o';
  push @n, $x if ($mode // '') eq 'n';
}
open my $h, '<:raw', $f or die "$f: $!"; local $/; my $s = <$h>; close $h;
my $crlf = $s =~ /\r\n/;
$s =~ s/\r\n/\n/g;
my ($k, $done, $miss) = (0, 0, 0);
for my $b (@blocks) {
  $k++;
  my $c = () = $s =~ /\Q$b->[1]\E/g;
  if ($rep) { print "block $k: $c\n"; next; }
  if ($c == 1) { $s =~ s/\Q$b->[1]\E/$b->[2]/; $done++; }
  elsif ($c == 0) { $miss++; print "MISSING block $k: ", substr($b->[1], 0, 70), "\n"; }
  else { die "block $k occurs $c times\n"; }
}
exit 0 if $rep;
$s =~ s/\n/\r\n/g if $crlf;
open $h, '>:raw', $f or die; print $h $s; close $h;
print "$f: $done of ", scalar(@blocks), " applied, $miss missing\n";
