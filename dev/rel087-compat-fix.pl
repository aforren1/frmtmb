# Two compat notes that describe brms defects brms 2.24.0 fixed (found by
# the 0.87.0 sweep of "2.23" strings), and brms 2.24.0's words in the
# cs() warning frm() copies (brms R/brmsterms.R, 2.24.0 line 1110).
# In place on the named files; CRLF kept (no pattern crosses a line end).
#   perl -i dev/rel087-compat-fix.pl R/compat.R R/frame.R
my $n = 0;
while (<>) {
  $n += s/With disc, brms's program stops on every top-category row \(it tests y == nthres \+ 2, and the top is nthres \+ 1\), so frm\(\) fits a model brms 2\.23\.0 cannot; with that test patched the log density is identical\./With disc, brms through 2.23.0 stopped on every top-category row (it tested y == nthres + 2, and the top is nthres + 1); with that test patched the log density was identical. brms 2.24.0 tests y == nthres + 1 (#1952)./;
  $n += s/brms 2\.23\.0's Stan code for a factor multiplier is wrong \(brms#1828\)\./Through brms 2.23.0 the Stan code for a factor multiplier was wrong, and a factor of three or more levels stopped (brms#1828); brms 2.24.0 writes one term per column./;
  $n += s/"be considered experimental and may have convergence ",/"be considered experimental and there may be convergence ",/;
  print;
}
END { die "edits $n of 3\n" unless $n == 3; print STDERR "compat fix: $n edits\n" }
