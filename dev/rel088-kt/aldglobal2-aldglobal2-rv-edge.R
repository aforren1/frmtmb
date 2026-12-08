# Reviewer of lane aldglobal2: asym_laplace() quantile ~ z on edge cases.
#   Rscript dev/reviews/aldglobal2-rv-edge.R <base|lane> <cases>
# cases: comma list of names below. Prints logLik to 17 digits, code,
# warning classes, the local reason, LP count and time.
a <- commandArgs(TRUE)
lib_arg <- a[1]
cases <- strsplit(a[2], ",")[[1]]
setwd("C:/Users/adf44/source/r/frmtmb-wt-rel088")
source("dev/rel088-kt/aldglobal2-aldglobal2-common.R")

mk <- function(name) {
  n <- 200
  fo <- bf(y ~ x, quantile ~ z)
  opt <- NULL
  if (name == "exp") {
    set.seed(31); d <- data.frame(x = rnorm(n), z = rnorm(n))
    d$y <- 0.5 * d$x + rexp(n)
  } else if (name == "negexp") {
    set.seed(32); d <- data.frame(x = rnorm(n), z = rnorm(n))
    d$y <- 0.5 * d$x - rexp(n)
  } else if (name == "ties") {
    set.seed(33); d <- data.frame(x = rnorm(n), z = rnorm(n))
    d$y <- round(1 + 0.5 * d$x + rnorm(n))
  } else if (name == "ties01") {
    set.seed(34); d <- data.frame(x = rnorm(n), z = rnorm(n))
    d$y <- round(1 + 0.5 * d$x + rnorm(n), 1)
  } else if (name == "cauchy") {
    set.seed(35); d <- data.frame(x = rnorm(n), z = rnorm(n))
    d$y <- 1 + 0.5 * d$x + rcauchy(n)
  } else if (name == "outl") {
    set.seed(36); d <- data.frame(x = rnorm(n), z = rnorm(n))
    d$y <- 1 + 0.5 * d$x + rnorm(n)
    d$y[1:5] <- d$y[1:5] + c(1e3, -1e3, 1e4, 5e2, -2e3)
  } else if (name == "flat") {
    set.seed(37); d <- data.frame(x = rnorm(n), z = rnorm(n))
    d$y <- rnorm(n)
    fo <- bf(y ~ 1, quantile ~ z)
  } else if (name == "manyx") {
    set.seed(38); X <- matrix(rnorm(n * 8), n)
    d <- data.frame(X, z = rnorm(n))
    d$y <- drop(X %*% (1:8) / 8) + rnorm(n)
    fo <- bf(y ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8, quantile ~ z)
  } else if (name == "lever") {
    set.seed(39); d <- data.frame(x = rnorm(n), z = c(rnorm(n - 1), 50))
    d$y <- 1 + 0.5 * d$x + rnorm(n)
  } else if (name == "bin3") {
    set.seed(40); d <- data.frame(x = rnorm(n), z = c(rep(1, 3), rep(0, n - 3)))
    d$y <- 1 + 0.5 * d$x + rnorm(n)
  } else if (name == "units") {
    set.seed(41); d <- data.frame(x = rnorm(n), z = rnorm(n))
    d$y <- 1e5 * (1 + 0.5 * d$x + rnorm(n))
  } else if (name %in% c("small", "small_cap")) {
    set.seed(42); n <- 12; d <- data.frame(x = rnorm(n), z = rnorm(n))
    d$y <- 1 + 0.5 * d$x + rnorm(n)
    # 20,000 linear programs at 12 rows, against the default's 4.2 million
    if (name == "small_cap") opt <- 20000 * 12
  } else if (name == "capE18") {
    d <- make_E(18)
    opt <- 2e5
  } else if (name == "zfac") {
    set.seed(43); d <- data.frame(x = rnorm(n), z = factor(sample(c("a", "b"), n, TRUE)))
    d$y <- 1 + 0.5 * d$x + rnorm(n)
  } else if (name == "skewq") {
    set.seed(44); d <- data.frame(x = rnorm(n), z = rnorm(n))
    d$y <- 1 + 0.5 * d$x + rexp(n) * exp(d$z)
  } else if (grepl("^E[0-9]+n[0-9]+$", name)) {
    s <- as.integer(sub("^E([0-9]+)n.*", "\\1", name))
    nn <- as.integer(sub(".*n", "", name))
    set.seed(5000 + s)
    d <- data.frame(x = rnorm(nn), z = rnorm(nn))
    d$y <- 1 + 0.5 * d$x + rnorm(nn)
  } else stop("unknown case ", name)
  list(d = d, fo = fo, opt = opt)
}

for (nm in cases) {
  cs <- mk(nm)
  if (!is.null(cs$opt)) options(frmtmb.ald_scale_work = cs$opt) else
    options(frmtmb.ald_scale_work = NULL)
  t0 <- proc.time()
  r <- cap(frm(cs$fo, family = asym_laplace(), data = cs$d))
  tt <- (proc.time() - t0)[["elapsed"]]
  f <- r$v
  if (inherits(f, "error")) {
    cat(sprintf("CASE %s ERROR %s\n", nm, conditionMessage(f)))
    next
  }
  ce <- f$opt$ald_cert
  cat(sprintf("CASE %s n %d | ll %.12f | code %d | global %s | evals %s | time %.2f | warn %s\n",
              nm, nrow(cs$d), as.numeric(logLik(f)), f$opt$convergence,
              isTRUE(ce$global), ce$search$evals %||% NA, tt,
              paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
  if (!is.null(ce$local)) cat("  local:", ce$local, "\n")
  cat("  par:", sprintf("%.10g", f$opt$par), "\n")
  qn <- grep("quantile", names(fixef(f, flatten = TRUE)), value = TRUE)
  cat("  quantile coefs:", sprintf("%.6g", fixef(f, flatten = TRUE)[qn]), "\n")
}
cat("DONE\n")
