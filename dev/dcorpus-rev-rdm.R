# Reviewer (d089 dcorpus): the beat run found c-ext-eam-rdm3's objective
# at -82.03 (v3 = exp(-73)) against the reference -64.71. A better
# maximum, or the survivor's division by 2 v at v near 0? A hand-written
# racing diffusion likelihood (Tillman, Van Zandt and Logan 2020): start
# uniform on (0, A), threshold b = A + k, unit noise, so the distance d is
# uniform on (k, k + A); the density in closed form, the survivor by
# integrating the Wald cdf over d with integrate(). Evaluated at both
# points beside the tape, and per accumulator at the beaten point.
#   Rscript dev/dcorpus-rev-rdm.R
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
suppressPackageStartupMessages(library(frmtmb.eam))
cs <- fc_load_case("dev/fitcorpus/cases/c-ext-eam-rdm3.R")
d <- cs$data(cs$seed)
f <- suppressWarnings(suppressMessages(cs$fit(d)))
cat("keys", fc_outer_keys(f), "\n")
tab <- fc_read_tsv("dev/fitcorpus/data/refs/c-ext-eam-rdm3.tsv")
p_ref <- as.numeric(tab$p_ref[tab$outer])
p_bad <- c(0.520033, -0.847172, -73.0044, -4.21552, -0.763845, 2.97954)
rt <- d$rt; ch <- as.integer(d$choice)
bound <- min(rt)
dens <- function(t, v, A, k) {
  a <- (k - v * t) / sqrt(t); b <- (k + A - v * t) / sqrt(t)
  (v * (pnorm(b) - pnorm(a)) + (dnorm(a) - dnorm(b)) / sqrt(t)) / A
}
wald_cdf <- function(t, v, dd) {
  pnorm((v * t - dd) / sqrt(t)) +
    exp(2 * v * dd + pnorm(-(v * t + dd) / sqrt(t), log.p = TRUE))
}
surv <- function(t, v, A, k) {
  vapply(t, function(tt) {
    1 - integrate(function(dd) wald_cdf(tt, v, dd), k, k + A,
                  rel.tol = 1e-10)$value / A
  }, 0)
}
hand <- function(p, detail = FALSE) {
  v <- exp(p[1:3]); A <- exp(p[4]); k <- exp(p[5])
  ndt <- bound * plogis(p[6])
  t <- rt - ndt
  ll <- 0
  per <- matrix(0, length(t), 3)
  for (j in 1:3) {
    lf <- log(pmax(dens(t, v[j], A, k), 1e-300))
    ls <- log(pmax(surv(t, v[j], A, k), 1e-300))
    per[, j] <- ifelse(ch == j, lf, ls)
  }
  if (detail) return(colSums(per))
  -sum(per)
}
for (nm in c("ref", "beaten")) {
  p <- if (nm == "ref") p_ref else p_bad
  cat(sprintf("%-6s tape %.6f  hand %.6f  hand per accumulator %s\n", nm,
              as.numeric(f$obj$fn(p)), hand(p),
              paste(sprintf("%.4f", hand(p, TRUE)), collapse = " ")))
}
# the tape along v3 at the reference, everything else held
for (v3 in c(-0.0967, -2, -5, -10, -20, -40, -73)) {
  p <- p_ref; p[3] <- v3
  cat(sprintf("v3 %-7g tape %.6f hand %.6f\n", v3, as.numeric(f$obj$fn(p)),
              hand(p)))
}
cat("RDM DONE\n")
