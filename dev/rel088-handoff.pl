# dev/round-handoff.md at 0.87.0, on an LF copy (argv[0]): the header's
# date list and the new section (argv[1]) above the 0.86.0 one. Prints
# the result; the caller writes it back with CRLF.
my ($f, $secf) = @ARGV;
my $t = do { local $/; open my $h, "<", $f or die; <$h> };
my $s = do { local $/; open my $h, "<", $secf or die; <$h> };
my $n = 0;
$n += ($t =~ s/0\.84\.0 release, 2026-12-01 at the 0\.85\.0 release and 2026-12-01 at\nthe 0\.86\.0 release\. Read this/0.84.0 release, 2026-12-01 at the 0.85.0 release, 2026-12-01 at\nthe 0.86.0 release and 2026-12-05 at the 0.87.0 release. Read this/);
$n += ($t =~ s/(## The 0\.86\.0 round, opened)/$s$1/);
die "edits $n of 2\n" unless $n == 2;
print $t;
