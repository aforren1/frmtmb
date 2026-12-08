# Review of lane compoisk: rescore rv-1's truncation test against the
# size of each derivative order (max |entry| of the row's order-k
# cumulants), print the worst points raw, and list the non-finite rows.
.libPaths(c("C:/Users/adf44/source/r/wt-compoisk-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cs <- frmtmb:::cmp_sums
A <- readRDS("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/reviews/compoisk-rv-out/rv1-A.rds")
mu <- A$mu; nu <- A$nu; n <- length(mu)
llam <- nu * log(mu)
z <- numeric(n)
md <- floor(mu); sd <- sqrt(pmax(mu, 1) / nu)
score <- function(a, b) {
  out <- matrix(NA_real_, n, 4)
  for (k in 1:4) {
    sc <- apply(abs(b$der[[k]]), 1, max)
    out[, k] <- apply(abs(a$der[[k]] - b$der[[k]]), 1, max) / sc
  }
  out
}
cases <- list(logz = list(z, z - 1, z + 1))
for (k in c(0, 3, 8, 30)) {
  yy <- round(md + k * sd); cases[[paste0("lpmf", k)]] <- list(yy, yy, z)
}
for (k in c(-3, 3, 8)) {
  qq <- pmax(round(md + k * sd), 0)
  cases[[paste0("lS", k)]] <- list(qq + 1, z - 1, z)
  cases[[paste0("lF", k)]] <- list(z, qq, z)
}
for (nm in names(cases)) {
  cc <- cases[[nm]]
  a <- cs(llam, nu, cc[[1]], cc[[2]], cc[[3]], 4L, tol = 2^-60)
  b <- cs(llam, nu, cc[[1]], cc[[2]], cc[[3]], 4L, tol = 2^-120)
  s <- score(a, b)
  bad <- !is.finite(a$val) | !is.finite(b$val)
  nf <- which(!is.finite(rowSums(s)) & !bad)
  cat(sprintf("%-7s vals NaN %d; deriv nonfinite score %d; max rel-to-order-size o1 %.1e o2 %.1e o3 %.1e o4 %.1e\n",
              nm, sum(bad), length(nf),
              max(s[is.finite(s[, 1]), 1]), max(s[is.finite(s[, 2]), 2]),
              max(s[is.finite(s[, 3]), 3]), max(s[is.finite(s[, 4]), 4])))
  for (k in 3:4) {
    w <- which.max(ifelse(is.finite(s[, k]), s[, k], -1))
    if (s[w, k] > 1e-10) {
      cat(sprintf("   o%d worst mu %.6g nu %.6g lo %g hi %g: %s vs %s\n", k,
                  mu[w], nu[w], cc[[1]][w], cc[[2]][w],
                  paste(sprintf("%.6e", a$der[[k]][w, ]), collapse = " "),
                  paste(sprintf("%.6e", b$der[[k]][w, ]), collapse = " ")))
    }
  }
  if (any(bad)) {
    i <- which(bad)
    cat("   NaN value rows (mu, nu):",
        paste(sprintf("(%.4g, %.4g)", mu[i], nu[i])[1:min(8, length(i))],
              collapse = " "), "\n")
  }
}
# NaN rows of rv-1: are they past the cap, and are they legitimately so?
r <- cs(llam, nu, z, z - 1, z + 1, 1L)
i <- which(!is.finite(r$val))
cat("\nlog Z NaN rows:", length(i), "\n")
print(data.frame(mu = signif(mu[i], 4), nu = signif(nu[i], 4),
                 sd = signif(sd[i], 3), mode = md[i])[1:min(25, length(i)), ])
cat("RV1B DONE\n")
