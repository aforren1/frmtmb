# Lane gpdraw: an importance-weighted reference for predict() on the poisson
# field of dev/gpdraw-pois.R (m = 60 positions, y ~ gp(x) + (1 | g),
# set.seed(5480)), where the law of b given the parameters is not normal.
#
# For each draw of the parameters from predict()'s own law
# (predict_par_drawer(), set.seed(2)): Newton steps on the tape's joint log
# density in b alone (gradient and the b rows of spHess) to b's mode at
# those parameters, the Laplace proposal N(mode, H^-1), K proposals, weights
# exp(-nll(b) + nll(mode) + (b - mode)' H (b - mode) / 2), and one b
# resampled by weight (sampling importance resampling). mu at the rows from
# that b, and a poisson draw. Prints the reference sd and mean at the rows,
# and the mean effective sample size of the K weights; ISREFP lines give
# P(Y <= q | mu) at a fixed q per row, mu's spread without the noise.
# Args: arm (base|lane) m ndraws K
args <- commandArgs(TRUE)
arm <- args[1]
m <- as.integer(args[2])
nd_draws <- as.integer(args[3])
K <- as.integer(args[4])
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gpdraw-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "brms",
    as.character(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
set.seed(5480)
d <- data.frame(x = sort(stats::runif(m, 0, 10)))
d$g <- factor(sample(rep(1:10, length.out = m)))
u <- stats::rnorm(10, 0, 0.4)
d$y <- stats::rpois(m, exp(1 + sin(d$x) + u[d$g]))
rows <- c(10L, m %/% 2L)
# a count near each row's mean, where P(Y <= q | mu) carries mu's spread
# without the poisson noise (predict(output = "probability") reads it)
qq <- if (m == 60L) c(17L, 1L) else c(2L, 1L)

full_par <- function(fit, est) {
  full <- fit$obj$env$last.par
  pn <- names(full)
  for (cp in unique(pn)) {
    v <- est[[cp]]
    if (cp == "betad" && length(fit$frame[["betad_fixed_idx"]])) {
      v <- v[-fit$frame[["betad_fixed_idx"]]]
    }
    stopifnot(length(v) == sum(pn == cp))
    full[pn == cp] <- v
  }
  full
}

routes <- list(ml = list(), reml = list(REML = TRUE),
               profile = list(control = frmtmb_control(profile = TRUE)))
for (rt in names(routes)) {
  a <- c(list(bf(y ~ gp(x) + (1 | g)), data = d, family = poisson()),
         routes[[rt]])
  fit <- quiet(do.call(frm, a))
  env <- fit$obj$env
  pn <- names(env$last.par)
  bpos <- which(pn == "b")
  bin <- match(bpos, env$random)
  nll <- function(full) as.numeric(env$f(full, order = 0))
  set.seed(2)
  draw <- ns$predict_par_drawer(fit, TRUE, nd_draws)
  yr <- matrix(NA_real_, nd_draws, length(rows))
  pr <- yr
  ess <- numeric(nd_draws)
  nfail <- 0L
  for (s in seq_len(nd_draws)) {
    fs <- draw(s)
    full <- full_par(fit, fs$estimates)
    ok <- FALSE
    for (it in 1:30) {
      g <- as.numeric(env$f(full, order = 1))[bpos]
      H <- as.matrix(env$spHess(full, random = TRUE)[bin, bin])
      R <- tryCatch(chol(H), error = function(e) NULL)
      if (is.null(R)) break
      st <- backsolve(R, backsolve(R, g, transpose = TRUE))
      full[bpos] <- full[bpos] - st
      if (max(abs(st)) < 1e-10) {
        ok <- TRUE
        break
      }
    }
    if (!ok) {
      nfail <- nfail + 1L
      next
    }
    g <- as.numeric(env$f(full, order = 1))[bpos]
    H <- as.matrix(env$spHess(full, random = TRUE)[bin, bin])
    R <- chol(H)
    mode <- full[bpos]
    f0 <- nll(full)
    lw <- numeric(K)
    B <- matrix(0, length(bpos), K)
    for (k in seq_len(K)) {
      zz <- stats::rnorm(length(bpos))
      b <- mode + backsolve(R, zz)
      fk <- full
      fk[bpos] <- b
      lw[k] <- -nll(fk) + f0 + sum(zz^2) / 2
      B[, k] <- b
    }
    w <- exp(lw - max(lw))
    w <- w / sum(w)
    ess[s] <- 1 / sum(w^2)
    pick <- sample.int(K, 1L, prob = w)
    dp <- ns$eval_dpars(fs, b = B[, pick])[[1]]
    mu <- as.numeric(dp$mu)[rows]
    yr[s, ] <- stats::rpois(length(rows), mu)
    pr[s, ] <- stats::ppois(qq, mu)
  }
  ok <- stats::complete.cases(yr)
  cat(sprintf(paste0("ISREF %d %s | sd %s | mean %s | draws %d failed %d | ",
                     "ess of %d: mean %.1f min %.1f\n"),
              m, rt,
              paste(sprintf("%.3f", apply(yr[ok, , drop = FALSE], 2,
                                          stats::sd)), collapse = " "),
              paste(sprintf("%.3f", colMeans(yr[ok, , drop = FALSE])),
                    collapse = " "),
              sum(ok), nfail, K, mean(ess[ok]), min(ess[ok])))
  cat(sprintf("ISREFP %d %s | P(Y <= %s) sd %s mean %s\n", m, rt,
              paste(qq, collapse = ","),
              paste(sprintf("%.4f", apply(pr[ok, , drop = FALSE], 2,
                                          stats::sd)), collapse = " "),
              paste(sprintf("%.4f", colMeans(pr[ok, , drop = FALSE])),
                    collapse = " ")))
}
cat("DONE\n")
