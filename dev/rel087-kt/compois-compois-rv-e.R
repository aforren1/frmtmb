# Reviewer probe E (lane compois): lower-tail windows in TMB's Laplace
# region; broad upper-tail survivor outside it; default priors.
# RV_ARM=before runs the base build (compois only).
arm <- Sys.getenv("RV_ARM", "after")
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/rellib-r26" else "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
cat("arm", arm, "lib:", dirname(find.package("frmtmb")), "brms", format(packageVersion("brms")), "\n")
lse <- function(v) { v <- v[is.finite(v)]; m <- max(v); m + log(sum(exp(v - m))) }
cref <- function(mu, nu) {
  K <- ceiling(mu + 80 * sqrt(mu / nu + 1) + 300); y <- 0:K; lg <- nu * lgamma(y + 1)
  mean_at <- function(ll) { lw <- y * ll - lg; sum(y * exp(lw - lse(lw))) }
  ll <- uniroot(function(l) mean_at(l) - mu, nu * log(mu) + c(-40, 40), tol = 1e-15)$root
  lw <- y * ll - lg; list(y = y, lp = lw - lse(lw))
}
mref <- function(mu, s) {
  K <- ceiling(mu + 80 * sqrt(mu / s + 1) + 300); y <- 0:K
  lw <- s * (y * log(mu) - lgamma(y + 1)); list(y = y, lp = lw - lse(lw))
}
win <- function(r, lo, hi) lse(r$lp[r$y > lo & r$y <= hi])
cat("\n== interval-censored (lo, lo+1] rows below the mode, Laplace region (mean/mode 150, dispersion 10)\n")
for (lo in c(140, 135, 130, 125, 120, 115, 110)) {
  r <- cref(150, 10)
  g <- as.numeric(frmtmb::row_lpdf(compois(), lo, lo, list(mu = 150, nu = 10),
                                   list(cens = 2, cens_y2 = lo + 1), NULL, exact = TRUE))
  line <- sprintf("compois lo %d: ref %.4f diff %.2e", lo, win(r, lo, lo + 1), g - win(r, lo, lo + 1))
  if (arm == "after") {
    r2 <- mref(150, 10)
    g2 <- as.numeric(frmtmb::row_lpdf(brmsfamily("com_poisson"), lo, lo, list(mu = 150, shape = 10),
                                      list(cens = 2, cens_y2 = lo + 1), NULL, exact = TRUE))
    line <- paste(line, sprintf("| com_poisson ref %.4f diff %.2e", win(r2, lo, lo + 1), g2 - win(r2, lo, lo + 1)))
  }
  cat(line, "\n")
}
cat("\n== broad upper-tail survivor, OUTSIDE the Laplace region (mu * dispersion < 200)\n")
for (p in list(c(3000, 0.05), c(1000, 0.15), c(500, 0.3), c(20, 0.01), c(100, 0.02))) {
  sd <- sqrt(p[1] / p[2] + 1)
  q <- round(p[1] + seq(1, 5, by = 0.5) * sd)
  if (arm == "after") {
    r <- mref(p[1], p[2])
    cd <- frmtmb:::com_poisson_cdf_log(q, p[1], p[2])
    rS <- vapply(q, function(k) lse(r$lp[r$y > k]), 0)
    bS <- brms:::pcom_poisson(q, p[1], p[2], lower.tail = FALSE, log.p = TRUE)
    e <- abs(cd$lS - rS); i <- which.max(e)
    cat(sprintf("com_poisson mu %g s %g (sd %.0f): max |lS err| %.2e at q %d (S %.2e); brms max %.2e\n",
                p[1], p[2], sd, e[i], q[i], exp(rS[i]), max(abs(bS - rS))))
  }
  r <- cref(p[1], p[2])
  cd <- frmtmb:::compois_cdf_log(q, p[1], p[2])
  rS <- vapply(q, function(k) lse(r$lp[r$y > k]), 0)
  e <- abs(cd$lS - rS); i <- which.max(e)
  cat(sprintf("compois mean %g nu %g: max |lS err| %.2e at q %d (S %.2e)\n", p[1], p[2], e[i], q[i], exp(rS[i])))
}
if (arm == "after") {
  suppressPackageStartupMessages(library(frmtmb.sample))
  cat("\n== default priors, route = sample, vs brms 2.24.0\n")
  set.seed(2)
  d <- data.frame(y = rpois(100, 4), x = rnorm(100))
  show <- function(tab, lab) {
    tab <- as.data.frame(tab)
    k <- tab$class %in% c("shape", "nu", "Intercept") | tab$dpar %in% c("shape", "nu")
    cat(lab, ":\n"); print(tab[k, intersect(c("prior", "class", "coef", "dpar"), names(tab))], row.names = FALSE)
  }
  show(brms::default_prior(y ~ x, data = d, family = brms::brmsfamily("com_poisson")), "brms com_poisson")
  show(brms::default_prior(y ~ x, data = d, family = brms::brmsfamily("com_poisson", link_shape = "identity")), "brms com_poisson link_shape identity")
  show(frmtmb::default_prior(y ~ x, data = d, family = brmsfamily("com_poisson"), route = "sample"), "frmtmb com_poisson")
  show(frmtmb::default_prior(y ~ x, data = d, family = brmsfamily("com_poisson", link_shape = "identity"), route = "sample"), "frmtmb com_poisson identity")
  show(frmtmb::default_prior(y ~ x, data = d, family = compois(), route = "sample"), "frmtmb compois")
  show(frmtmb::default_prior(y ~ x, data = d, family = compois(link_nu = "identity"), route = "sample"), "frmtmb compois identity")
  mx <- function(f) tryCatch({
    tab <- as.data.frame(frmtmb::default_prior(bf(y ~ 1) + f, data = d, route = "sample"))
    tab[grepl("^(nu|shape)", tab$class) | grepl("^(nu|shape)", tab$dpar), intersect(c("prior", "class", "dpar"), names(tab))]
  }, error = function(e) conditionMessage(e))
  cat("mixture(compois, compois):\n"); print(mx(mixture(compois(), compois())))
  cat("mixture(com_poisson x2):\n"); print(mx(mixture(brmsfamily("com_poisson"), brmsfamily("com_poisson"))))
  cat("brms mixture(com_poisson x2):\n")
  tab <- as.data.frame(brms::default_prior(brms::bf(y ~ 1), data = d, family = brms::mixture("com_poisson", "com_poisson")))
  print(tab[grepl("^shape", tab$class) | grepl("^shape", tab$dpar), c("prior", "class", "dpar")])
}
cat("\n== support cap at mode 3e5\n")
if (arm == "after") {
  g <- frmtmb:::com_poisson_probs(3e5, 0.05)
  cat(sprintf("com_poisson ymax %d, top log weight rel mode %.2f, z of top %.2f\n", max(g$y), log(g$p[length(g$p)] / max(g$p)), (max(g$y) - 3e5) / sqrt(3e5 / 0.05)))
}
cat("DONE\n")
