# Lane port224: brms 2.24.0 run on the cases behind the verdicts of the
# rows that do not hold or hold for a reason worth a note, beside
# frmtmb's answer through the same adapter the generated files load.
#
#   Rscript dev/port224-probe-brms.R > dev/port224-log/probe-brms.txt 2>&1
#
# Seeds are the blocks' own where a block sets one (set.seed(123) in
# posterior_predict:531's block), else stated per section.
source("dev/brmsport-suite.R")
brms_suite_set_libs()
brms_suite_header()
suppressMessages(library(frmtmb))
cat("lib:", dirname(system.file(package = "frmtmb")), "frmtmb",
    format(utils::packageVersion("frmtmb")), "\n")
cat("brms:", format(utils::packageVersion("brms")), "\n")
env <- new.env(parent = globalenv())
sys.source("dev/brmsport-bin2-adapters.R", envir = env)
f10 <- function(x) format(x, digits = 10)

cat("\n== A. posterior_predict:549, pp_cdf() at lb = ub = 1 on a count\n")
r <- function(expr) tryCatch(f10(expr),
                             error = function(e) paste("ERROR:",
                                                       conditionMessage(e)))
cat("brms int_response = FALSE (the row's call):",
    r(brms:::pp_cdf(q = 3, distribution = "pois", lb = 1, ub = 1,
                    randomized = FALSE, lambda = 2)), "\n")
cat("brms int_response = TRUE (its posterior_predict()'s call):",
    r(brms:::pp_cdf(q = 3, distribution = "pois", lb = 1, ub = 1,
                    randomized = FALSE, int_response = TRUE, lambda = 2)),
    "\n")
cat("frmtmb shim:",
    r(env$brms_pp_cdf(q = 3, distribution = "pois", lb = 1, ub = 1,
                      randomized = FALSE, lambda = 2)), "\n")
cat("window mass dpois(1, 2):", f10(dpois(1, 2)), "\n")

cat("\n== B. posterior_predict:543 and :544, randomized PIT, lb = 2, ub = 7\n")
lam <- 5
q <- 4
iv <- function(lo) {
  d <- ppois(7, lam) - ppois(lo, lam)
  c((ppois(q - 1, lam) - ppois(lo, lam)) / d,
    (ppois(q, lam) - ppois(lo, lam)) / d)
}
ex <- iv(2)
inc <- iv(1)
cat("brms's interval, exclusive lb (the row's Fqm1, Fq):", f10(ex), "\n")
cat("inclusive lb (frmtmb; brms's int_response = TRUE):", f10(inc), "\n")
set.seed(123)
v <- runif(1)
cat("the block's uniform at set.seed(123):", f10(v), "\n")
set.seed(123)
fr <- env$brms_pp_cdf(q = q, distribution = "pois", lb = 2, ub = 7,
                      randomized = TRUE, lambda = lam)
cat("frmtmb's value:", f10(fr), "= inc[1] + v (inc[2] - inc[1]):",
    f10(inc[1] + v * (inc[2] - inc[1])), "\n")
set.seed(123)
cat("brms int_response = TRUE value:",
    f10(brms:::pp_cdf(q = q, distribution = "pois", lb = 2, ub = 7,
                      randomized = TRUE, int_response = TRUE,
                      lambda = lam)), "\n")
cat("share of uniforms for which frmtmb's value is inside brms's",
    "exclusive interval:",
    f10((min(ex[2], inc[2]) - max(ex[1], inc[1])) / (inc[2] - inc[1])), "\n")

cat("\n== C. log_lik:823, lb = 2.5 on a poisson count (brms#1923)\n")
prep <- structure(list(ndraws = 1L, nobs = 1L), class = "brmsprep")
prep$dpars <- list(mu = matrix(3, ncol = 1))
prep$family <- poisson()
prep$data <- list(Y = 3, lb = 2.5, ub = 6)
cat("brms log_lik_poisson:", f10(brms:::log_lik_poisson(1, prep)), "\n")
cat("frmtmb (adapter):", f10(env$brms_adapt_log_lik("poisson", 1, prep)),
    "\n")
cat("dpois(3) - log(F(6) - F(2)):",
    f10(dpois(3, 3, log = TRUE) - log(ppois(6, 3) - ppois(2, 3))), "\n")
cat("dpois(3) - log(F(6) - F(1)):",
    f10(dpois(3, 3, log = TRUE) - log(ppois(6, 3) - ppois(1, 3))), "\n")
prep$data$lb <- 1.999999
cat("lb = 1.999999: brms", f10(brms:::log_lik_poisson(1, prep)),
    "frmtmb", f10(env$brms_adapt_log_lik("poisson", 1, prep)), "\n")

cat("\n== D. log_lik:761, the return value of the infinite-value check\n")
m <- matrix(c(-1, Inf), nrow = 1)
cat("brms warn_infinite_log_lik():",
    deparse(suppressWarnings(brms:::warn_infinite_log_lik(m))), "\n")
cat("frmtmb.sample draws_warn_infinite():",
    deparse(suppressWarnings(env$brms_adapt_warn_infinite_log_lik(m))), "\n")

cat("\n== E. ordbeta's posterior_epred (tests.posterior_epred.R:232, bin 3I)\n")
# the block's construction; seed 232, the line, as the generator seeds
set.seed(232)
ns <- 50
nobs <- 8
prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
prep$dpars <- list(
  mu = matrix(plogis(rnorm(ns * nobs)), ncol = nobs),
  phi = matrix(rexp(ns * nobs, 0.1), ncol = nobs),
  xi = matrix(rnorm(ns * nobs, -1, 0.5), ncol = nobs),
  kappa = matrix(rexp(ns * nobs, 0.5), ncol = nobs)
)
prep$family <- list(link = "logit")
prep$data <- list(Y = c(0, 0.3, 0.5, 0.7, 1, 0.2, 0.8, 0.4))
b <- brms:::posterior_epred_ordbeta(prep)
fam <- frmtmb::ordbeta()
fr <- matrix(fam$post$mean_fn(lapply(prep$dpars, as.numeric), list()),
             nrow = ns)
cat("dims brms", dim(b), "frmtmb", dim(fr), "\n")
cat("max abs diff", f10(max(abs(fr - b))), "max rel",
    f10(max(abs(fr - b) / abs(b))), "\n")
cat("in [0, 1]: frmtmb", all(fr >= 0 & fr <= 1), "\n")
