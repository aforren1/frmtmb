#!/usr/bin/perl
# Merge step 3 of the 0.88.0 consolidation: every stop(), frm_stop() and
# frmtmb_abort() call in the given R files, with its enclosing function,
# its line, whether it mentions quadrature and whether it carries the
# class frmtmb_quad_refused. Balanced parentheses, strings skipped.
#   perl dev/rel088-ms3-refusals.pl R/quadrature-nested.R R/fit.R ...
use strict; use warnings;
for my $file (@ARGV) {
  open my $fh, '<', $file or die "$file: $!";
  local $/; my $src = <$fh>; close $fh;
  $src =~ s/\r//g;
  my @lines = split /\n/, $src, -1;
  # function starts by line
  my @fstart;
  for my $i (0..$#lines) {
    push @fstart, [$i + 1, $1] if $lines[$i] =~ /^([A-Za-z_.][A-Za-z0-9_.]*) <- function/;
  }
  while ($src =~ /(?<![A-Za-z0-9_.])(stop|frm_stop|frmtmb_abort)\(/g) {
    my $start = $-[0];
    my $kind = $1;
    my $pos = $+[0];
    # skip matches inside comments
    my $ls = rindex($src, "\n", $start) + 1;
    my $pre = substr($src, $ls, $start - $ls);
    next if $pre =~ /#/;
    my $depth = 1; my $i = $pos; my $q = '';
    while ($i < length($src) && $depth > 0) {
      my $c = substr($src, $i, 1);
      if ($q) {
        if ($c eq '\\') { $i += 2; next; }
        $q = '' if $c eq $q;
      } elsif ($c eq '"' || $c eq "'") { $q = $c; }
      elsif ($c eq '(') { $depth++; }
      elsif ($c eq ')') { $depth--; }
      $i++;
    }
    my $call = substr($src, $start, $i - $start);
    my $line = () = substr($src, 0, $start) =~ /\n/g; $line++;
    my $fn = '<top>';
    for my $f (@fstart) { $fn = $f->[1] if $f->[0] <= $line; }
    my $quad = $call =~ /quadrature|quad|Gauss|nodes|AGQ|integrat/i ? 'Q' : '-';
    my $cls = $call =~ /frmtmb_quad_refused/ ? 'CLASS' : 'none';
    (my $one = $call) =~ s/\s+/ /g;
    printf "%s:%d %s %s %s %s :: %s\n", $file, $line, $fn, $kind, $quad, $cls, substr($one, 0, 150);
  }
}
