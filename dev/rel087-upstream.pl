# Renumber the upstream entries that lanes of the round of 2026-12-03
# filed under one number (brief, "Text merges"). Each lane numbered from
# brms-54 in its own tree; trunc (merged first) keeps brms-54 and -55,
# ordbeta's 54 to 56 become 56 to 58, cox's 54 becomes 59, ppout's
# brms-ppout-1 to -6 become brms-60 to -65, and brms-ppout-7, a duplicate
# of ordbeta's report, is merged into brms-56. A map is applied to the
# entries a lane filed in dev/upstream-bugs.md and to the files that lane
# wrote (its findings, reviews, scripts and comments), so that a number
# keeps meaning the entry its author meant.
#   perl dev/rel087-upstream.pl <lane|bugs> <LF file>   (prints the result)
use strict; use warnings;
my %map = (
  trunc   => {},
  ordbeta => { "brms-54" => "brms-56", "brms-55" => "brms-57", "brms-56" => "brms-58" },
  cox     => { "brms-54" => "brms-59" },
  ppout   => { "brms-54" => "brms-56", map({ ("brms-ppout-$_" => "brms-" . (59 + $_)) } 1 .. 6),
               "brms-ppout-7" => "brms-56" },
);
sub remap { my ($l, $s) = @_; my $m = $map{$l};
  $s =~ s/(?<![\w-])(brms-(?:ppout-\d+|\d+))(?![\w-]*\d)/exists $m->{$1} ? $m->{$1} : $1/ge; $s }
my $who = shift; local $/; my $t = <>;
if ($who ne "bugs") { print remap($who, $t); exit 0; }
# split into entries at "### " headings; the owner of each new entry is
# read from its heading's place among the round's new headings
my @p = split /(?=^### )/m, $t;
my %seen; my $n = 0; my $dup = "";
for my $e (@p) {
  next unless $e =~ /^### (brms-(?:ppout-\d+|5[4-6]))\. /;
  my $id = $1; $seen{$id}++;
  my $owner = $id =~ /ppout/ ? "ppout" :
    $id eq "brms-56" ? "ordbeta" :
    $id eq "brms-55" ? ($seen{$id} == 1 ? "trunc" : "ordbeta") :
    ($seen{$id} == 1 ? "trunc" : $seen{$id} == 2 ? "ordbeta" : "cox");
  if ($id eq "brms-ppout-7") { $dup = $e; $e = ""; $n++; next; }
  $e = remap($owner, $e); $n++;
}
die "renumbered $n entries, not 13\n" unless $n == 13;
$t = join "", @p;
# brms-56 (ordbeta's report) takes lane ppout's sighting
my $add = "- Also seen by lane ppout (`dev/ppout-out/brms-probe.txt`, \"output =\n" .
  "  'pit' on ordbeta\"), filed there as brms-ppout-7 and merged here at\n" .
  "  the 0.87.0 release.\n";
$t =~ s/(### brms-56\. `posterior_predict\(output = \)` returns random draws for `ordbeta`\n.*?)(- Status: )/$1$add$2/s or die "no brms-56\n";
my $k = 0;
$k += ($t =~ s/brms-56 to brms-58 were the\n  next free numbers in this worktree when filed; another lane of the\n  round may have taken them\./Filed as brms-54 to brms-56 in lane\n  ordbeta's tree; renumbered at the 0.87.0 release./);
$k += ($t =~ s/brms-59 was the next free\n  number in this worktree when filed; another lane of the round may\n  have taken it\./Filed as brms-54 in lane cox's\n  tree; renumbered at the 0.87.0 release./);
die "renumbering notes $k of 2\n" unless $k == 2;
print $t;
