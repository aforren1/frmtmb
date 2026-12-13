# Applies the review 4 commit-message edit (r4/commit-para.txt) to
# dev/rel089-commit.sh: exact replacements, each matched once.
source("dev/rel089-flatfix/r4/rep.R")
f <- "dev/rel089-commit.sh"
rep(f, "A gp() term's edge or
white-limit record now holds that term's sd and length scales out of
the test (cert_flat_gp_terms()): an mvbf fit with a gp() term at its
white limit read \"undetermined\" and now reads \"edge\".", "A gp() term's edge or
white-limit record now holds the sd and length scales of the blocks it
judged out of the test, by their outer names (the record's held,
gp_block_outer()): an mvbf fit with a gp() term at its white limit read
\"undetermined\" and now reads \"edge\".")
rep(f, "(se_fit_analysis(force = TRUE)) and reads again without what it names:",
"(se_fit_analysis(force = TRUE)) and reads again without what it names;
when the flat test runs the waiting SE check, its report comes at the
fit:")
rep(f, "
Quadrature settle fix, made on the merged tree.", "
Review 4 of the flat fix (main's decisions of 2026-12-11). A gp()
record held every block of its label; one label can name blocks on
several responses, dpars or nlpars, so it now holds the blocks it
judged by identity. On mvbf(ys ~ gp(x, k = 6, c = 5/4) + gp(x, k = 6,
c = 1.25), y2 ~ gp(x, k = 6)), whose two ys fields trade exactly, the
label hold read 0.932 and the fit \"edge\"; now the reading with only
y2's block held is -9.51e-7 on 80 of 80 fits (20 ulp draws, check at
the fit and waiting, two BLAS) and the fit reads \"se\" at frm(), where
the SE check names the two ys sds. When the flat test runs the waiting
SE check, its report comes at the fit (cert_se_first_report()): the
analysis is already computed, and holding its verdict to the first use
showed \"edge\" or \"certified\" at frm() on a fit whose SE loss was known;
no corpus row takes the path. A step-function component of an ordinal
mixture loses the SEs of its mu, disc and thresholds through
cert_flat_lose(why = \"degenerate\"), NaN in vcov(), fixef(), summary()
and confint() with that reason (they were 1.75e5 to 7.28e135 on the
reference BLAS, 1.64e4 to 3.78e4 on OpenBLAS); a curvature reason the
Hessian gave one of them becomes \"degenerate\", as for a separation. The
other degenerate endings hold only the thresholds they name: the flat
reading is 0.0162 on both BLAS with the four placed thresholds in. A
row of brms_fixef_extra_vcov() with a variance of 0 is NaN: a lost
threshold showed SE 0 and a zero-width interval on the reference BLAS
(also in 0.88.0).

Quadrature settle fix, made on the merged tree.")
cat("COMMIT EDIT OK\n")
