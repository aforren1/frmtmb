# Copy of dev/runoff-rev-probe8.R on the lane library (third review T1-T3). Per fixture and ulp draw:
# - what predictions read (cov_fixed_prop) against the limit model's
#   covariance from the fit's own Hessian, Z (Z' H Z)^-1 Z' with Z the
#   complement of the run-off span N (the target of both the hold and
#   the projection);
# - N' prop N over the largest kept variance;
# - the null columns' marks and their rounding-size loadings (ratio to
#   the column's largest), against jc_nonest_null()'s sqrt(eps) cut;
# - fitted() NaN count.
# Usage: runoff-rev-probe8.R <after|base> [fixture ...]
a <- commandArgs(TRUE)
arm <- a[[1]]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "frmtmb", format(packageVersion("frmtmb")),
    "RTMB", format(packageVersion("RTMB")), "brms",
    format(packageVersion("brms")), "lib:", find.package("frmtmb"), "\n")
source("dev/runoff-fixtures.R")
ns <- asNamespace("frmtmb")
# test-ordbeta.R's own no-0 data (dev/runoff-r1d.R), xi ~ g
ob_data <- function(seed, n = 600, xi = -2, kappa = 3.5) {
  set.seed(seed)
  x <- rnorm(n)
  mu <- stats::plogis(0.2 + 0.7 * x)
  phi <- exp(1.8 + 0.4 * x)
  m <- stats::qlogis(mu)
  p0 <- stats::plogis(xi - m)
  p1 <- 1 - stats::plogis(xi + kappa - m)
  v <- runif(n)
  y <- ifelse(v < p0, 0, ifelse(v >= 1 - p1, 1,
              stats::rbeta(n, mu * phi, (1 - mu) * phi)))
  data.frame(y = y, x = x)
}
tob <- ob_data(1, n = 300, xi = -7, kappa = 9)
tob$g <- factor(rep(c("a", "b", "c"), length.out = 300))
fx <- c(runoff_fixtures, list(
  tob_y = function(k) {
    d <- tob; d$x <- tob$x * (1 + 2e-15 * k)
    frm(y ~ x, family = ordbeta(), data = d)
  },
  tob_xig = function(k) {
    d <- tob; d$x <- tob$x * (1 + 2e-15 * k)
    frm(bf(y ~ x, xi ~ g), family = ordbeta(), data = d)
  }))
which_fx <- if (length(a) > 1) a[-1] else names(fx)
short <- c("code", "gradient", "gradient_nonfinite")
for (nm in which_fx) {
  for (k in 0:19) {
    f <- suppressWarnings(suppressMessages(fx[[nm]](k)))
    rs <- names(f$cert$reasons)
    s <- ns$sdr_of(f)
    P <- s$cov_fixed_prop
    N <- f$cache$se_runoff_null
    gold <- gold_np <- NA
    if (!is.null(N) && !is.null(P)) {
      N <- unclass(N); attributes(N) <- list(dim = dim(N))
      h <- tryCatch(ns$fit_outer_hessian(f), error = function(e) NULL)
      H <- h$H
      if (!is.null(H) && all(dim(H) == dim(P))) {
        q <- qr(N)
        Z <- qr.Q(q, complete = TRUE)[, -seq_len(q$rank), drop = FALSE]
        Tm <- tryCatch(Z %*% solve(crossprod(Z, H %*% Z), t(Z)),
                       error = function(e) NULL)
        if (!is.null(Tm)) {
          dT <- diag(Tm)
          use <- dT > 1e-12 * max(dT)
          sc <- sqrt(outer(dT[use], dT[use]))
          dd <- abs(P[use, use] - Tm[use, use]) / sc
          gold <- max(dd)
        }
      }
      kept <- diag(P)
      gold_np <- max(abs(diag(crossprod(N, P %*% N))) / colSums(N^2)) /
        max(kept[is.finite(kept)])
    }
    U <- s$se_null
    noise <- truemin <- NA
    kp_n <- NA
    if (NCOL(U)) {
      Ua <- abs(unclass(U)); attributes(Ua) <- list(dim = dim(U))
      r <- sweep(Ua, 2L, apply(Ua, 2L, max), "/")
      noise <- suppressWarnings(max(r[r > 0 & r < 1e-5]))
      truemin <- suppressWarnings(min(r[r >= 1e-5]))
      ld <- r > sqrt(.Machine$double.eps)
      kp_n <- sum(rowSums(ld) == 0)
    }
    ft <- tryCatch(suppressWarnings(fitted(f))[, "Est.Error"],
                   error = function(e) NA)
    cat(sprintf(paste0("%-17s k=%2d %-6s short=%d | prop-vs-limit %.2e |",
                       " N'PN/kept %.2e | cols %d limit %s runoff %s fc %s |",
                       " noise %.2e true %.2e kp %s | fitted NaN %d/%d | %s\n"),
                nm, k, f$cert$level, any(rs %in% short), gold, gold_np,
                NCOL(U), paste(as.integer(attr(U, "limit")), collapse = ""),
                paste(as.integer(attr(U, "runoff")), collapse = ""),
                paste(s$se_null_flat$cols, collapse = ","), noise, truemin,
                kp_n, sum(!is.finite(ft)), length(ft),
                paste(names(s$se_lost), s$se_lost, sep = "=",
                      collapse = ",")))
  }
}
cat("PROBE8 DONE\n")
