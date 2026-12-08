# Lane gpdraw: the two new assertions of tests/testthat/test-gp-draw-inner.R
# over 20 perturbations of the response by a few ulps, y * (1 + 2e-15 k),
# k = 1..20, each with the test's own seeds. Prints each statistic beside
# its bound, and a PASS/FAIL count per assertion.
# Args: arm (base|lane) [blas label]
args <- commandArgs(TRUE)
arm <- args[1]
lab <- if (length(args) > 1) args[2] else "ref"
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gpdraw-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "brms",
    as.character(packageVersion("brms")), "blas", lab,
    extSoftVersion()[["BLAS"]], La_library(), "\n")
ns <- asNamespace("frmtmb")
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
gpdi_data <- function() {
  set.seed(9200)
  n <- 30
  d <- data.frame(x = sort(stats::runif(n, 0, 10)))
  d$y <- 2 * sin(d$x) + stats::rnorm(n, 0, 0.2)
  d
}
gpdi_group_data <- function() {
  d <- gpdi_data()
  d$g <- factor(rep(1:5, length.out = nrow(d)))
  u <- stats::rnorm(5, 0, 0.5)
  d$y <- d$y + u[d$g]
  d
}
cnt <- list()
tally <- function(nm, ok) cnt[[nm]] <<- c(cnt[[nm]], ok)
for (k in 1:20) {
  d <- gpdi_group_data()
  d$y <- d$y * (1 + 2e-15 * k)
  nd <- d[c(5L, 15L), c("x", "g")]
  set.seed(3)
  p_ml <- quiet(predict(quiet(frm(bf(y ~ gp(x) + (1 | g)), data = d,
                                  family = gaussian())),
                        newdata = nd, summary = FALSE, ndraws = 2000))
  for (rt in c("reml", "profile")) {
    a <- if (rt == "reml") list(REML = TRUE) else
      list(control = frmtmb_control(profile = TRUE))
    fit <- quiet(do.call(frm, c(list(bf(y ~ gp(x) + (1 | g)), data = d,
                                     family = gaussian()), a)))
    sigma <- exp(fit$estimates$betad[1L])
    set.seed(3)
    p <- quiet(predict(fit, newdata = nd, summary = FALSE, ndraws = 2000))
    s1 <- max(apply(p, 2L, stats::sd)) / (3 * sigma)
    tally(paste("pinned", rt), s1 < 1)
    s2 <- NA
    if (rt == "profile") {
      r <- apply(p, 2L, stats::sd) / apply(p_ml, 2L, stats::sd)
      s2 <- max(abs(log(r))) / 0.1
      tally("profile = ml", s2 < 1)
    }
    cat(sprintf("ULP %s k %2d %s | sd/(3 sigma) %.3f | |log ratio|/0.1 %s\n",
                lab, k, rt, s1, format(round(s2, 3))))
  }
  d <- gpdi_data()
  d$y <- d$y * (1 + 2e-15 * k)
  N <- 3000
  for (rt in c("ml", "reml")) {
    a <- if (rt == "reml") list(REML = TRUE) else list()
    fit <- quiet(do.call(frm, c(list(bf(y ~ gp(x)), data = d,
                                     family = gaussian()), a)))
    map <- ns$fit_draw_space(fit)$map
    v0 <- ns$fit_outer_vector(fit, map)
    dl <- numeric(length(v0))
    th <- which(map$comp == "theta")
    dl[th[1L]] <- 0.5
    dl[th[2L]] <- -0.3
    fs <- ns$fit_set_outer(fit, v0 + dl, map)
    set.seed(5)
    drawer <- ns$predict_b_drawer(fit, NULL, function(s) dl, N, TRUE)
    bk <- fit$frame$re_blocks[[1L]]
    ths <- fs$estimates$theta[bk$theta_idx]
    Fd <- t(vapply(seq_len(N), function(s) {
      out <- drawer(fs, s)
      ns$gp_field(out$estimates$b[bk$b_idx], ths,
                  out$frame$re_blocks[[1L]])
    }, numeric(length(bk$b_idx))))
    sigma <- exp(fs$estimates$betad[1L])
    C <- exp(2 * ths[1L]) * ns$gp_corr(ths, bk)
    W <- diag(1 / sigma^2, ncol(C))
    V <- solve(solve(C) + W)
    m <- as.vector(V %*% (W %*% (d$y - fs$estimates$beta[1L])))
    for (j in c(5L, 15L)) {
      sv <- abs(stats::var(Fd[, j]) / V[j, j] - 1) / sqrt(2 / N)
      sm <- abs(mean(Fd[, j]) - m[j]) / sqrt(V[j, j] / N)
      tally(paste("law var", rt), sv < 4)
      tally(paste("law mean", rt), sm < 4)
      cat(sprintf("ULP %s k %2d law %s pos %d | var stat %.2f | mean stat %.2f (bound 4)\n",
                  lab, k, rt, j, sv, sm))
    }
  }
}
for (nm in names(cnt)) {
  cat(sprintf("ULPSUM %s %s pass %d of %d\n", lab, nm, sum(cnt[[nm]]),
              length(cnt[[nm]])))
}
cat("DONE\n")
