# Reviewer: dirichlet_multinomial and dirichlet log density, and the
# derivative in log(phi), at growing phi against a 256-bit Rmpfr
# reference, base vs lane. The base formed lgamma(y + a) - lgamma(a)
# with lgamma_shift_diff(a, y); the lane forms it through a + 1 less
# log(y + a) - log(a), a difference of two numbers of size log(a).
# Usage: RV_ARM=base|lane Rscript dev/reviews/ordinal-rv-dm.R
arm <- Sys.getenv("RV_ARM", "base")
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(Rmpfr)
})
cat("arm:", arm, "lib: frmtmb", format(packageVersion("frmtmb")),
    find.package("frmtmb"), "\n")
cats <- c("a", "b", "c", "d")
mp <- function(x) mpfr(x, 256)
e <- c(0, 0.4, -0.3, 0.2)
lp_ref <- function(e) {
  E <- mp(e)
  E - log(sum(exp(E)))
}
fm <- frmtmb:::fam_multinomial_impl(cats, link_phi = "log")
fd <- frmtmb:::fam_dirichlet_impl(cats, 1L)
set.seed(5)
Ym <- matrix(c(3, 1, 0, 8, 2, 2, 5, 1, 0, 0, 1, 6, 7, 3, 2, 0), 4, 4,
             byrow = TRUE)
Yd <- matrix(c(0.1, 0.2, 0.3, 0.4, 0.25, 0.25, 0.4, 0.1), 2, 4,
             byrow = TRUE)
ref_dm <- function(phi) {
  a <- phi * exp(lp_ref(e))
  tot <- 0
  for (i in seq_len(nrow(Ym))) {
    y <- Ym[i, ]
    T <- sum(y)
    tot <- tot + lgamma(phi) + lgamma(mp(T + 1)) - lgamma(T + phi) +
      sum(lgamma(mp(y) + a) - lgamma(a) - lgamma(mp(y + 1)))
  }
  tot
}
ref_d <- function(phi) {
  a <- phi * exp(lp_ref(e))
  tot <- 0
  for (i in seq_len(nrow(Yd))) {
    tot <- tot + lgamma(phi) + sum((a - 1) * log(mp(Yd[i, ])) - lgamma(a))
  }
  tot
}
for (fam in list(list(f = fm, Y = Ym, ref = ref_dm, nm = "dirmult"),
                 list(f = fd, Y = Yd, ref = ref_d, nm = "dirichlet"))) {
  nm <- setdiff(fam$f$dpars, "phi")
  for (lphi in c(0, 2, 5, 8, 12, 16, 20, 25, 30)) {
    phi <- exp(lphi)
    dp <- c(stats::setNames(as.list(e[-1]), nm), list(phi = phi))
    v <- sum(fam$f$lpdf(fam$Y, dp, list()))
    tp <- RTMB::MakeTape(function(x) {
      sum(fam$f$lpdf(fam$Y, c(stats::setNames(as.list(e[-1]), nm),
                              list(phi = exp(x))), list()))
    }, lphi)
    g <- as.numeric(tp$jacobian(lphi))
    P <- mp(phi)
    r <- fam$ref(P)
    h <- mp(1e-25)
    rg <- (fam$ref(P * exp(h)) - fam$ref(P * exp(-h))) / (2 * h)
    # the part of the density that phi moves: f(phi) - f(phi -> Inf)
    cat(sprintf("%s %-9s log(phi)=%5.1f value %.15g abs.err %.3e | dlogphi %.6e rel.err %.3e\n",
                arm, fam$nm, lphi, v, abs(v - asNumeric(r)), asNumeric(rg),
                abs(g - asNumeric(rg)) / abs(asNumeric(rg))))
  }
}
cat("DONE dm", arm, "\n")
