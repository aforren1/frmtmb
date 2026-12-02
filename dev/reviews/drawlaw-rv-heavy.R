# Review of lane drawlaw (backlog 6474): does frmtmb_draw_heavy_mean fire
# on correct fits whose expected response is heavy-tailed over the
# parameter draws for a real reason? Data simulated from the fitted model
# itself, so every fit is correctly specified. Per case and seed:
# predict() with its summary, 1000 draws, seed 1, and the classes said;
# where it warns, the rows' share and the largest k from the message.
# Usage: Rscript drawlaw-rv-heavy.R <lib> <case> <from> <to>
args <- commandArgs(TRUE)
.libPaths(c(args[1], "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
case <- args[2]
seeds <- as.integer(args[3]):as.integer(args[4])
q <- function(expr) suppressMessages(suppressWarnings(expr))
mk <- function(case, seed) {
  set.seed(seed)
  nd <- NULL
  ok <- function(fit) fit
  switch(case,
    lognormal = {   # n 30, sigma 1.5
      d <- data.frame(x = stats::rnorm(30))
      d$y <- stats::rlnorm(30, 1 + 0.3 * d$x, 1.5)
      fit <- q(frm(bf(y ~ x), family = lognormal(), data = d))
    },
    lognormal2 = {  # n 15, sigma 2.5
      d <- data.frame(x = stats::rnorm(15))
      d$y <- stats::rlnorm(15, 1 + 0.3 * d$x, 2.5)
      fit <- q(frm(bf(y ~ x), family = lognormal(), data = d))
    },
    negbin = {      # shape 0.3, n 100
      d <- data.frame(x = stats::rnorm(100))
      d$y <- stats::rnbinom(100, mu = exp(1 + 0.3 * d$x), size = 0.3)
      fit <- q(frm(bf(y ~ x), family = negbinomial(), data = d))
    },
    gamma = {       # shape 0.5, n 50
      d <- data.frame(x = stats::rnorm(50))
      d$y <- stats::rgamma(50, shape = 0.5, rate = 0.5 / exp(1 + 0.3 * d$x))
      fit <- q(frm(bf(y ~ x), family = Gamma(link = "log"), data = d))
    },
    weibull = {     # shape 0.6, n 40
      d <- data.frame(x = stats::rnorm(40))
      mu <- exp(1 + 0.3 * d$x)
      d$y <- stats::rweibull(40, 0.6, mu / gamma(1 + 1 / 0.6))
      fit <- q(frm(bf(y ~ x), family = weibull(), data = d))
    },
    pglmm = {       # poisson GLMM, group sd 2, 10 groups of 10
      d <- data.frame(g = factor(rep(1:10, each = 10)), x = stats::rnorm(100))
      u <- stats::rnorm(10, 0, 2)
      d$y <- stats::rpois(100, exp(0.5 + 0.3 * d$x + u[d$g]))
      fit <- q(frm(bf(y ~ x + (1 | g)), family = poisson(), data = d))
      nd <- data.frame(x = c(0, 1), g = factor("new"))
    },
    zip = {         # zero-inflated poisson, zi 0.3, n 80
      d <- data.frame(x = stats::rnorm(80))
      d$y <- stats::rpois(80, exp(1.5 + 0.5 * d$x)) * (stats::runif(80) > 0.3)
      fit <- q(frm(bf(y ~ x), family = zero_inflated_poisson(), data = d))
    },
    zinb = {        # zero-inflated negbin, shape 0.5, zi 0.4, n 80
      d <- data.frame(x = stats::rnorm(80))
      d$y <- stats::rnbinom(80, mu = exp(1.5 + 0.5 * d$x), size = 0.5) *
        (stats::runif(80) > 0.4)
      fit <- q(frm(bf(y ~ x), family = zero_inflated_negbinomial(), data = d))
    },
    poisx = {       # poisson GLM, n 40, predicted at x = 3 and 4
      d <- data.frame(x = stats::runif(40))
      d$y <- stats::rpois(40, exp(0.5 + 1 * d$x))
      fit <- q(frm(bf(y ~ x), family = poisson(), data = d))
      nd <- data.frame(x = c(2, 3, 4))
    },
    stop("unknown case"))
  list(fit = fit, nd = nd)
}
said <- function(expr) {
  s <- character(0)
  withCallingHandlers(expr,
    warning = function(w) {
      m <- conditionMessage(w)
      s <<- c(s, if (inherits(w, "frmtmb_draw_heavy_mean")) {
        sub("^predict\\(\\): at ([0-9]+) of ([0-9]+) rows.*Pareto k up to ([-0-9.e]+),.*$",
            "HEAVY(\\1/\\2,k\\3)", m)
      } else class(w)[1])
      invokeRestart("muffleWarning")
    }, message = function(m) {
      s <<- c(s, class(m)[1]); invokeRestart("muffleMessage")
    })
  if (length(s)) paste(unique(s), collapse = ",") else "none"
}
for (seed in seeds) {
  m <- tryCatch(mk(case, seed), error = function(e) NULL)
  if (is.null(m)) { cat("==", case, seed, "fit failed\n"); next }
  set.seed(1)
  a <- said(predict(m$fit, ndraws = 1000))
  b <- "-"
  if (!is.null(m$nd)) {
    set.seed(1)
    b <- said(predict(m$fit, newdata = m$nd, ndraws = 1000,
                      allow_new_levels = TRUE))
  }
  chk <- m$fit$cache[["draw_check"]]
  cat(sprintf("== %s:%d conv %s fire %s | in-sample %s | newdata %s\n", case,
              seed, m$fit$opt$convergence, isTRUE(chk$fire), a, b))
}
cat("DONE\n")
