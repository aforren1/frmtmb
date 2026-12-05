# Bin 2P verdicts for brms 2.24.0 (0.87.0 consolidation), on
# dev/brmsport-bin2-verdicts-2p.R (CRLF kept: every inserted line ends
# in "\r\n", as the file's lines do). Reads argv[0], prints the result.
#   perl dev/rel087-bin2-verdicts.pl <in> > <out>
# 1. distributions:136 (re-keyed from :111) is a round trip through
#    qinv_gaussian(), brms 2.24.0's new q function: no-quantile.
# 2. brms 2.24.0 adds q functions for von_mises, exgaussian,
#    inv_gaussian, the zero-inflated and hurdle families, and r functions
#    for the hurdle families; frmtmb has none (SPEC.md:153-154).
# 3. The release's verdict moves (dev/rel087-bin2-moves.R) run after the
#    earlier releases' moves, as each consolidation's did.
my $t = do { local $/; <> };
my $n = 0;
$n += ($t =~ s/"inverse\.gaussian, the one family here with a CDF, is shimmed and its",\r\n  "row holds \(distributions:136; re-keyed from distributions:111 at",\r\n  "0\.87\.0; text changed; verdict to recheck\)"\)\)/"inverse.gaussian, the one family here with a CDF, is shimmed; its",\r\n  "brms 2.24.0 row is a round trip through qinv_gaussian()",\r\n  "(distributions:136, re-keyed from :111 at 0.87.0): no-quantile"))/);
my $new = join("\r\n",
  "# brms 2.24.0's new q functions (and the round trip of",
  "# distributions:136), and its r functions of the hurdle families",
  "for (k in c(58, 59, 62, 96, 100, 101, 136, 192, 199, 206, 213, 221,",
  "            234, 243, 252, 261)) {",
  "  add(paste0(\"distributions:\", k), \"cannot transfer\", \"no-quantile\",",
  "      paste(\"brms 2.24.0's q function (new in that release); no\",",
  "            \"frmtmb family object carries a quantile function, and\",",
  "            \"SPEC.md:153-154 puts numeric d/p/q/r functions outside\",",
  "            \"frmtmb\"))",
  "}",
  "for (k in c(236, 245, 254, 263)) {",
  "  add(paste0(\"distributions:\", k), \"cannot transfer\", \"absent\",",
  "      paste(\"brms 2.24.0's r function of a hurdle family (new in\",",
  "            \"that release); SPEC.md:153-154 puts numeric d/p/q/r\",",
  "            \"functions outside frmtmb\"))",
  "}", "");
$n += ($t =~ s/(for \(k in c\(115, 118, 120, 123, 125, 159, 162, 164, 166\)\) \{\r\n)/$new$1/);
my $mv = join("\r\n",
  "# the verdict moves of the 0.87.0 consolidation (brms 2.24.0)",
  "mv087 <- source(\"dev/rel087-bin2-moves.R\")\$value",
  "W <- mv087(W, \"values\")",
  "V <- mv087(V, \"2p\")", "");
$n += ($t =~ s/(V <- mvsup\(V, "2p"\)\r\n)/$1$mv/);
die "edits $n of 3\n" unless $n == 3;
print $t;
