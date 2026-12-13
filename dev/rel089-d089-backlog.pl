#!/usr/bin/perl
# Build dev/test-backlog.md's section "## Filed in design round d089
# (2026-12-08)" from the four d089 commits that add to it. Each commit
# inserts the same heading and one "### From lane <lane>" subsection just
# above "## Filed at the 0.88.0 release (2026-12-07)"; the subsections are
# concatenated in commit order. Reads LF text (git show), writes the
# release file with CRLF, as the release checkout has it.
#
#   perl dev/rel089-d089-backlog.pl [out]   (out: dev/test-backlog.md)
use strict; use warnings;
my $rel = 'C:/Users/adf44/source/r/frmtmb-wt-rel089';
chdir $rel or die;
$ENV{GIT_OPTIONAL_LOCKS} = 0;
my $head = '## Filed in design round d089 (2026-12-08)';
my $next = '## Filed at the 0.88.0 release (2026-12-07)';
my @base = split /\n/, `git show bb39de74:dev/test-backlog.md`, -1;
pop @base if @base && $base[-1] eq '';
my $body = '';
for my $s (qw(cecd0b06 2c972b8d b7185a07 9ca0e136)) {
  my @f = split /\n/, `git show $s:dev/test-backlog.md`, -1;
  pop @f if @f && $f[-1] eq '';
  my ($a) = grep { $f[$_] eq $head } 0..$#f;
  my ($b) = grep { $f[$_] eq $next } 0..$#f;
  die "$s: section not found" unless defined $a && defined $b && $b > $a;
  # the commit's file is base plus these lines only
  my @chk = (@f[0..$a-1], @f[$b..$#f]);
  die "$s: other lines differ" unless join("\n", @chk) eq join("\n", @base);
  my @sub = @f[$a+1..$b-1];
  shift @sub while @sub && $sub[0] eq '';
  pop @sub while @sub && $sub[-1] eq '';
  die "$s: no subsection" unless $sub[0] =~ /^### From lane /;
  $body .= join("\n", @sub) . "\n\n";
  printf "%s: %d lines (%s)\n", $s, scalar @sub, $sub[0];
}
my ($at) = grep { $base[$_] eq $next } 0..$#base;
my @out = (@base[0..$at-1], $head, '', split(/\n/, $body), '', @base[$at..$#base]);
my $outp = shift // 'dev/test-backlog.md';
open my $o, '>:raw', $outp or die;
print $o join("\r\n", @out), "\r\n";
close $o;
print "written ", scalar @out, " lines\n";
