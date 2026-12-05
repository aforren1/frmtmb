# Lane ordbeta: does ordbeta() run away with an observation-level
# intercept in mu and weights above 1, as Beta() does
# (dev/fuzzfix-spike-families.R)? Constant weights 1.2 (sum(w) > n) and
# 0.9 (sum(w) < n), and a profile of the Laplace objective along log phi
# with the other parameters at their best, for 1.2. Rows at 0 and 1 are
# in the data: their density reads mu but not phi.
#   bash dev/ordbeta-rs.sh dev/ordbeta-spike.R dev/ordbeta-out/spike.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
set.seed(20261203)
n <- 80
d <- data.frame(x = rnorm(n), obs = factor(seq_len(n)))
eta <- 0.3 + 0.4 * d$x + rnorm(n, 0, 0.3)
mu <- plogis(eta)
m <- qlogis(mu)
v <- runif(n)
yo <- ifelse(v < plogis(-1.5 - m), 0, ifelse(v >= plogis(1.5 - m), 1,
             rbeta(n, mu * 8, (1 - mu) * 8)))
cat("rows at 0:", sum(yo == 0), " at 1:", sum(yo == 1), "\n")
fams <- list(
  Beta = list(Beta(), plogis(eta + rnorm(n, 0, 0.5))),
  ordbeta = list(ordbeta(), yo))
for (nm in names(fams)) {
  for (wv in c(1.2, 0.9)) {
    dd <- d; dd$y <- fams[[nm]][[2]]; dd$w <- wv
    warns <- character()
    f <- withCallingHandlers(
      tryCatch(frm(bf(y | weights(w) ~ 1 + x + (1 | obs)),
                   family = fams[[nm]][[1]], data = dd),
               error = function(e) e),
      warning = function(x) {
        warns <<- c(warns, conditionMessage(x))
        invokeRestart("muffleWarning")
      }, message = function(m) invokeRestart("muffleMessage"))
    res <- if (inherits(f, "error")) {
      paste("ERROR", substr(gsub("\n", " ", conditionMessage(f)), 1, 160))
    } else {
      sprintf("logLik %.6g betad %s", as.numeric(logLik(f)),
              paste(format(f$estimates$betad, digits = 3),
                    collapse = ","))
    }
    cat(sprintf("FAM %-8s w=%.1f %s | warn %d %s\n", nm, wv, res,
                length(warns), paste(substr(warns, 1, 80), collapse = " / ")))
  }
}
# the profile: weights 1.2, the fit at 0.9's settings, then log phi
# pushed up with the other outer parameters re-optimized
dd <- d; dd$y <- yo; dd$w <- 1.2
for (lphi in c(2, 4, 6, 8, 10, 12)) {
  f <- tryCatch(withCallingHandlers(
    frm(bf(y | weights(w) ~ 1 + x + (1 | obs), phi = exp(lphi)),
        family = ordbeta(), data = dd),
    warning = function(x) invokeRestart("muffleWarning"),
    message = function(m) invokeRestart("muffleMessage")),
    error = function(e) e)
  cat(sprintf("PROFILE w=1.2 log phi %4.1f: %s\n", lphi,
              if (inherits(f, "error")) paste("ERROR",
                substr(conditionMessage(f), 1, 120)) else
                sprintf("Laplace logLik %.6g, sd(obs) %.4g",
                        as.numeric(logLik(f)),
                        VarCorr(f)$obs$sd[1, "Estimate"])))
}
cat("END\n")
