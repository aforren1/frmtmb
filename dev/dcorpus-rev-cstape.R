# Reviewer (d089 dcorpus): the beat run found fit$obj$fn of d-cs-slope-corlim
# at -8263.36 (theta_2 -354.9, theta_3 21.4) against the reference 601.64.
# Is that a likelihood or a tape artifact? The model is gaussian, so the
# exact marginal is dense: y ~ N(X b, Z G Z' + s^2 I) with G from the two
# sds and the correlation. Evaluates it at the reference point and at the
# beaten point, beside the tape's value at both.
#   Rscript dev/dcorpus-rev-cstape.R
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_case("dev/fitcorpus/cases/d-cs-slope-corlim.R")
d <- cs$data(cs$seed)
f <- suppressWarnings(suppressMessages(cs$fit(d)))
keys <- fc_outer_keys(f)
cat("keys", keys, "\n")
tab <- fc_read_tsv("dev/fitcorpus/data/refs/d-cs-slope-corlim.tsv")
p_ref <- as.numeric(tab$p_ref[tab$outer])
p_bad <- c(0.951452, 5.89927, 0.0330324, -1.07854, -354.878, 21.418)
# frm's correlation map for this block, read from the fit's own reporter:
# take rho from the template helpers if present, else tanh and x/sqrt(1+x^2)
exact <- function(p, rho) {
  b <- p[1:2]; s <- exp(p[3]); sd0 <- exp(p[4]); sd1 <- exp(p[5])
  G <- matrix(c(sd0^2, rho * sd0 * sd1, rho * sd0 * sd1, sd1^2), 2)
  X <- cbind(1, d$x)
  gi <- as.integer(d$g)
  V <- diag(s^2, nrow(d))
  for (gg in unique(gi)) {
    i <- which(gi == gg)
    Zg <- cbind(1, d$x[i])
    V[i, i] <- V[i, i] + Zg %*% G %*% t(Zg)
  }
  r <- d$y - X %*% b
  L <- chol(V)
  z <- backsolve(L, r, transpose = TRUE)
  as.numeric(sum(log(diag(L))) + 0.5 * sum(z^2) + nrow(d) / 2 * log(2 * pi))
}
for (nm in c("ref", "beaten")) {
  p <- if (nm == "ref") p_ref else p_bad
  tv <- as.numeric(f$obj$fn(p))
  cat(sprintf("%-6s tape %.6f | exact (rho tanh) %.6f | exact (rho x/sqrt(1+x^2)) %.6f | exact (rho 1) %.6f\n",
              nm, tv, exact(p, tanh(p[6])), exact(p, p[6] / sqrt(1 + p[6]^2)),
              exact(p, 1)))
}
# the tape along the slope's log sd from the reference toward the beaten
# value, everything else at the reference
for (t2 in c(-5, -20, -50, -100, -200, -300, -340, -350, -354.878)) {
  p <- p_ref; p[5] <- t2
  cat(sprintf("theta_2 %-9g tape %.6f exact %.6f\n", t2, as.numeric(f$obj$fn(p)),
              exact(p, tanh(p[6]))))
}
cat("CSTAPE DONE\n")
