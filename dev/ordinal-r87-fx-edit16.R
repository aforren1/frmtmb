# Lane ordinal, fix round 1: fill the fix document's driver-4 sections.
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/dev/reviews/2026-12-03-ordinal-fix.md"
s <- paste(readLines(f), collapse = "\n")
r <- function(s, a, b) {
  stopifnot(length(gregexpr(a, s, fixed = TRUE)[[1]]) == 1,
            gregexpr(a, s, fixed = TRUE)[[1]][1] > 0)
  sub(a, b, s, fixed = TRUE)
}
s <- r(s, "| bernoulli probit | 41 | 70 | 41 (fx4) | 0.18 | 0.22 | fx4 |",
          "| bernoulli probit | 41 | 70 | 41 | 0.18 | 0.22 | base's tape |")
s <- r(s, "`dev/reviews/ordinal-rv-probit2.R` (bernoulli with (1 | grp), n 2e4)
and `ordinal-rv-probit.R` (the log odds alone on the tape, n 1e5) on
this build: FX4-BERNOULLI.", "`dev/reviews/ordinal-rv-probit2.R` (bernoulli with (1 | grp), n 2e4,
min of 2 fits per run) and `ordinal-rv-probit.R` (the log odds alone,
n 1e5, 50 x (fn + jac)) on this build, order base, lane, lane, base
(`fx4/time-*.txt`). The binomial-type densities read `logit_eta`,
which is 0.86.0's code, so the two builds record the same tape; the
spread is the machine's:

| case | base | lane | review's first-build ratio |
|---|---|---|---|
| bernoulli probit fit | 17.03, 15.72 s | 16.36, 17.47 s | 1.28 |
| bernoulli cloglog fit | 9.03, 7.42 s | 9.11, 9.22 s | 1.34 |
| bernoulli cauchit fit | 1.14, 1.02 s | 1.02, 0.98 s | 9.4 |
| probit log odds, tape | 3.84, 3.81 s | 3.74, 3.64 s | 1.25 |
| cloglog log odds, tape | 1.59, 1.51 s | 1.53, 1.47 s | 1.70 |
| logit log odds, tape | 1.04, 0.95 s | 1.01, 1.14 s | |

logLik is the same to all 10 digits printed in every fit
(-11373.6783757005, -11403.3865756844, -11431.5697942850). Base's own
two passes differ by up to 1.22x (cloglog 9.03 against 7.42 s).")
s <- r(s, "## Reruns

FX4-RERUNS", "## Reruns

Driver 4 (`dev/ordinal-r87-driver4.sh`, log `driver4.txt`), after the
last change (probit's tail term to `ord_logit_eta`, its derivative at
+-1000, one test comment):

- 88 of 88 files, one process each: driver 3's 69 ordinal, link,
  numeric and simplex files of core and frmtmb.sample, and every core
  file that names the probit (`fx4-tests.log`). pass 8622, fail 0,
  error 0, warn 0, skip 101. The skips are gated files only:
  test-brms-likelihood 59, the bcm files 12, latres-brms 5,
  ordinal-mixture-brms 3, refcat-brms 6, simplex-brms 6, and
  frmtmb.sample's fitting files 10.
- The gated tests this lane touched, each run alone by description on
  driver 3's build (`fx/gated.txt`), with 0 failed, 0 skipped and 0
  warnings each: row 12e (18 expectations), 12h (12), 16g (2), 16h
  (4), 22c (8), the nonlinear cauchit block (6), and the logit hurdle
  block (10). The last change does not reach them: it only moves
  probit's tail term, past |eta| = 1000.
- OpenBLAS with LAPACK, 0.3.26 and 0.3.32, 16 files each
  (`fx4-blas0.3.26.log`, `fx4-blas0.3.32.log`): 16 of 16 ran under
  each, with fail 0, error 0, skip 0 and warn 0 in every file.
- The review's `ordinal-rv-switch.R` (`fx4/rv-switch-lane.txt`) reads
  `logit_eta`, which is now 0.86.0's. The ordinal form's value and
  derivative at +-1000 and past it are asserted in
  test-numerical-robustness.R (the test of probit's ordinal log odds
  past 1000).
- R CMD check --as-cran of core (`dev/ordinal-check/core/check.log`):
  `Status: 1 ERROR, 1 NOTE`. The NOTE is the HTML manual's. The ERROR
  is `[ FAIL 4 | WARN 0 | SKIP 640 | PASS 22500 ]`: test-guardrail1.R:170
  (lane ordbeta) and test-pooled-anova.R:57, :59 and :68 (lane misc).
- Base build on the new tests (`fx-base.log`): test-ordinal-tails
  429/79/0, test-softmax-tails 22/6/1, test-numerical-robustness
  775/2/2 (pass/fail/error).")
writeLines(strsplit(s, "\n")[[1]], f)
cat("EDIT16 DONE\n")
