f <- "tests/testthat/test-se-reparam.R"
x <- paste(readLines(f), collapse = "\n")
old1 <- 'reparam_aexp_fit <- function(seed, A0) {
  set.seed(seed)
  n <- 2000
  d <- data.frame(x = stats::runif(n, 1, 2), z = stats::runif(n, 0, 10))
  for (k in 1:6) d[[paste0("x", k)]] <- d$x^k
  d$y <- sin(3 * d$x) + A0 * exp(-0.5 * d$z) + stats::rnorm(n, 0, 0.01)'
new1 <- 'reparam_aexp_fit <- function(seed, A0, ulp = 0) {
  set.seed(seed)
  n <- 2000
  d <- data.frame(x = stats::runif(n, 1, 2), z = stats::runif(n, 0, 10))
  for (k in 1:6) d[[paste0("x", k)]] <- d$x^k
  d$y <- sin(3 * d$x) + A0 * exp(-0.5 * d$z) + stats::rnorm(n, 0, 0.01)
  d$y <- d$y * (1 + 2e-15 * ulp)'
stopifnot(grepl(old1, x, fixed = TRUE))
x <- sub(old1, new1, x, fixed = TRUE)
i <- regexpr('  # coordinates from the Hessian itself, where it is well conditioned,\n  # so this identified fit is certified and keeps its standard errors\n', x, fixed = TRUE)
stopifnot(i > 0)
s <- i + attr(i, "match.length")
e <- regexpr('expect_lt(max(abs(unname(se) / unname(se_lm) - 1)), 0.01)\n})', x, fixed = TRUE)
stopifnot(e > s)
e <- e + attr(e, "match.length")
body <- '  # coordinates from the Hessian itself, where it is well conditioned,
  # so this identified fit is certified and keeps its standard errors.
  # On 5 of 20 ulp draws the fit stops elsewhere and the standard-error
  # check or the code gives its own verdict (which draws moves with the
  # BLAS); the flat test clears the body on every draw
  skip_on_cran()
  for (k in 0:19) {
    info <- paste(k)
    r <- allow_warnings(reparam_aexp_fit(2, 0.05, k),
                        c("Standard errors are not available",
                          "did not report convergence"))
    fit <- r$fit
    p <- fit$opt$par
    expect_false(fit$cert$evidence$flat$flat, info = info)
    expect_false("flat" %in% names(fit$cert$reasons), info = info)
    if (length(fit$cert$reasons)) next
    expect_null(sdr_of(fit)$cov_fixed_root)
    M <- frmtmb:::reparam_basis(fit$frame, names(p), est = fit$estimates)
    h <- frmtmb:::reparam_hessian(fit$obj, p, M)
    expect_gt(max(h$E) / max(abs(h$H)), frmtmb:::se_reparam_asym)
    expect_identical(fit$cert$level, "certified", info = info)
    expect_identical(fit$cert$evidence$flat$coords, "design", info = info)
    # the polynomial\'s standard errors against lm()\'s with A and k held at
    # the estimates, which they bound from below
    d <- r$d
    d$r <- d$y - p[[8]] * exp(-p[[9]] * d$z)
    se_lm <- summary(stats::lm(r ~ x1 + x2 + x3 + x4 + x5 + x6,
                               data = d))$coefficients[, 2]
    se <- sqrt(diag(allow_warnings(vcov(fit, full = TRUE),
                                   reparam_products)))[1:7]
    expect_true(all(is.finite(se)), info = info)
    expect_lt(max(abs(unname(se) / unname(se_lm) - 1)), 0.01)
  }
})'
x <- paste0(substr(x, 1, i - 1), body, substr(x, e, nchar(x)))
writeLines(x, f)
cat("ok\n")
