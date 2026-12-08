# Lane routeb: an independent value of each fit's point on the
# proportional-slope design (dev/routeb-designs.R "bnd"). Each frmtmb fit's
# covariance of the group effects (VarCorr(), the user's units) is mapped
# to the standardized column and its profiled ML deviance taken from
# lme4's devfun; beside lme4's own optimum (default and tight bobyqa).
# Usage: Rscript dev/routeb-lme4chk.R <lib|r28|r27> <seeds>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            if (a[1] == "r27") "C:/Users/adf44/source/r/rellib-r27" else
              "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(lme4)})
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")), "lme4",
    as.character(packageVersion("lme4")), "lib:",
    dirname(find.package("frmtmb")), "\n")
source("dev/routeb-designs.R")
q <- function(expr) suppressWarnings(suppressMessages(expr))
for (seed in eval(parse(text = a[2]))) {
  d <- bnd_data(seed)
  m <- mean(d$x)
  s <- sd(d$x)
  dS <- d
  dS$x <- (d$x - m) / s
  dev <- lmer(y ~ 1 + (1 + x | g), data = dS, REML = FALSE,
              devFunOnly = TRUE)
  # the profiled log-likelihood at a covariance Sigma (S's units) and
  # residual sd sig: theta = chol(Sigma / sig^2), lower triangle by column
  at <- function(Sig, sig) {
    S <- Sig / sig^2
    l11 <- sqrt(S[1, 1])
    l21 <- S[2, 1] / l11
    -dev(c(l11, l21, sqrt(max(S[2, 2] - l21^2, 0)))) / 2
  }
  at_fit <- function(f, A) {
    vc <- VarCorr(f)$g
    Su <- vc$cov[, "Estimate", ]
    r <- vc$cor[, "Estimate", ]
    St <- A %*% Su %*% t(A)
    sig <- summary(f)$spec_pars["sigma", "Estimate"]
    out <- tryCatch(at(St, sig), error = function(e) NA_real_)
    c(out, r[1, 2])
  }
  fD <- q(frm(y ~ 1 + (1 + x | g), data = d))
  fS <- q(frm(y ~ 1 + (1 + x | g), data = dS))
  A_D <- matrix(c(1, 0, m, s), 2)
  vD <- at_fit(fD, A_D)
  vS <- at_fit(fS, diag(2))
  l1 <- q(lmer(y ~ 1 + (1 + x | g), data = dS, REML = FALSE))
  l2 <- q(lmer(y ~ 1 + (1 + x | g), data = dS, REML = FALSE,
               control = lmerControl(optimizer = "bobyqa",
                                     optCtrl = list(rhoend = 1e-12,
                                                    maxfun = 1e5))))
  cat(sprintf(paste("seed %d | frmtmb logLik D %.9f S %.9f | devfun at D",
                    "%.9f (cor %.12f) at S %.9f (cor %.12f) | lme4 %.9f",
                    "tight %.9f theta %s\n"),
              seed, as.numeric(logLik(fD)), as.numeric(logLik(fS)),
              vD[1], vD[2], vS[1], vS[2], as.numeric(logLik(l1)),
              as.numeric(logLik(l2)),
              paste(signif(getME(l2, "theta"), 6), collapse = " ")))
}
cat("END\n")
