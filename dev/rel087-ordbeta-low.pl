# Lane ordbeta's short check round 2, LOW 1 (dev/reviews/2026-12-03-
# ordbeta.md): the doc half. The warning names only the standard errors
# that are lost (kappa, and xi with no row at 0); the help and NEWS said
# "the standard errors" of the fit. A flat prior with only a bound
# resolves to no entry, so ordbeta_prior_acts()'s doc no longer says a
# finite bound counts. On LF copies (argv[0]); prints the result.
local $/; my $t = <>; my $n = 0;
$n += ($t =~ s/#' stops at a large `kappa` or a very negative `xi`, and its standard\n#' errors are not usable\./#' stops at a large `kappa` or a very negative `xi`, and the standard\n#' errors of `kappa`, and of `xi` with no row at 0, are not usable./);
$n += ($t =~ s/#' Whether a resolved prior entry stops a coefficient's run: a proper\n#' density \(every kind but `"flat"`\), or a finite bound\.\n/#' Whether a resolved prior entry stops a coefficient's run: a proper\n#' density (every kind but `"flat"`). A flat prior with only a bound\n#' resolves to no entry, so it does not count; the bound test reads an\n#' entry that carries both.\n/);
$n += ($t =~ s/  cutpoints; the standard errors of the fit are then not usable\. Under\n/  cutpoints; the standard errors of `kappa`, and of `xi` with no exact\n  0, are then not usable. Under\n/);
print STDERR "ordbeta low: $n\n"; print $t;
