# Lane ordinal, fix round 1 (review findings 3 and 5): the NEWS bullets
# say exactly where the densities are finite, and mark BREAKING the one
# whose values move.
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/NEWS.md"
x <- readLines(f)
i0 <- which(x == "## Ordinal and categorical families")
i1 <- which(x == "# frmtmb 0.86.0")
stopifnot(length(i0) == 1, length(i1) == 1, i1 > i0)
new <- c(
"## Ordinal and categorical families",
"",
"* The densities of `cumulative()`, `sratio()`, `cratio()`, `acat()` and",
"  `hurdle_cumulative()`, with or without `thres(gr = )`, are finite,",
"  with a finite gradient, wherever a category's log probability is a",
"  double, as brms 2.24.0's are (#1962, #1192), with two exceptions",
"  below. Before, a `cauchit` category was `-Inf` once the linear",
"  predictor was about 1e8 beyond a threshold. Under `cloglog`, a row",
"  about 710 below the first threshold was `NaN` in `log_lik()` of draws,",
"  and its gradient was `NaN` on the fitted objective, where its log",
"  probability is 0; the other links did the same near 1e16. Each",
"  category is now formed on its own rows, rather than masked by a 0 on",
"  the others, and `acat()` off the logit reads its categories as brms's",
"  log-linear form through the link's log odds. Elsewhere the values",
"  agree with the old ones to rounding. The exceptions: a category",
"  between two thresholds that are one ulp apart in `tau - eta` (near",
"  |eta| = 1e16) is `-Inf`, as in brms 2.24.0; and under `cloglog` a",
"  log probability below -1.4e217, `-exp(eta)` past eta = 500, is a",
"  finite stand-in, where brms 2.24.0 is exact down to -1.8e308.",
"* The one-step densities of the ordinal families, which",
"  `residuals(type = \"osa\")` reads, are formed in log space as the data",
"  path's are. They were `-Inf` or `NaN` at a linear predictor of 40",
"  under the logit, and of 20 under the probit and the cloglog.",
"* BREAKING: the `probit` link's log odds, which the ordinal families and",
"  the binomial-type densities read, now continues past a linear",
"  predictor of 1000 with the normal tail's log term, as brms 2.24.0's",
"  `log_Phi()` does, so a fit that reaches past 1000 moves. The leading",
"  term alone, used before, was 2.3 off at 1e4 (4.6e-8 relative), and",
"  its derivative 1e-6 off at 1000. Inside 1000 it is unchanged bit for",
"  bit.",
"* `dirichlet()` and `dirichlet_multinomial()` are finite where a",
"  category's softmax underflows, at a gap of about 745 between two",
"  category predictors. The concentration of that category was 0 there,",
"  and the log density `-Inf` where it is an ordinary number, about",
"  -2098 at a gap of 1400.",
"* `simulate()` and `predict()` of a `multinomial()` fit take the largest",
"  category predictor out before `exp()`. A predictor above 709 gave",
"  `NaN` probabilities and stopped every draw.",
"")
x <- c(x[seq_len(i0 - 1)], new, x[i1:length(x)])
writeLines(x, f)
cat("NEWS DONE\n")
