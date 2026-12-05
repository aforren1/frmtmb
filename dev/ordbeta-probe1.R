# Lane ordbeta, probe 1: what brms 2.24.0 accepts and refuses for
# ordbeta(), and its default priors. No compile.
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(brms))
cat("brms", format(packageVersion("brms")), "\n")
try_print <- function(label, expr) {
  cat("\n==", label, "\n")
  r <- tryCatch(expr, error = function(e) paste("ERROR:", conditionMessage(e)),
                warning = function(w) paste("WARNING:", conditionMessage(w)))
  print(r)
}
f <- ordbeta()
str(unclass(f)[c("family", "link", "link_phi", "link_xi", "link_kappa",
                 "dpars", "ad", "ybounds", "closed", "type")])
for (lk in c("logit", "probit", "probit_approx", "cloglog", "cauchit",
             "softit", "identity", "log")) {
  try_print(paste("link", lk), ordbeta(lk)$link)
}
try_print("link_xi log1p", ordbeta(link_xi = "log1p")$link_xi)
try_print("link_xi log", ordbeta(link_xi = "log")$link_xi)
try_print("link_kappa identity", ordbeta(link_kappa = "identity")$link_kappa)
try_print("link_kappa softplus", ordbeta(link_kappa = "softplus")$link_kappa)
try_print("link_phi identity", ordbeta(link_phi = "identity")$link_phi)

set.seed(1)
n <- 60
dd <- data.frame(x = rnorm(n), g = factor(rep(1:6, each = 10)))
dd$y <- c(0, 1, runif(n - 2))
dd$y2 <- dd$y + 0.5
dd$cen <- 0
dd$lb <- 0
try_print("default_prior y ~ x", as.data.frame(default_prior(
  y ~ x, data = dd, family = ordbeta()))[, c("prior", "class", "coef",
                                            "dpar", "lb", "ub")])
try_print("default_prior with phi, xi, kappa formulas", as.data.frame(
  default_prior(bf(y ~ x + (1 | g), phi ~ x, xi ~ x, kappa ~ x), data = dd,
                family = ordbeta()))[, c("prior", "class", "coef", "group",
                                         "dpar", "lb", "ub")])
try_print("default_prior link_kappa identity, kappa ~ x", as.data.frame(
  default_prior(bf(y ~ x, kappa ~ x), data = dd,
                family = ordbeta(link_kappa = "identity")))[
                  , c("prior", "class", "coef", "dpar", "lb", "ub")])
try_print("default_prior xi link log1p", as.data.frame(
  default_prior(bf(y ~ x, xi ~ x), data = dd,
                family = ordbeta(link_xi = "log1p")))[
                  , c("prior", "class", "coef", "dpar", "lb", "ub")])
try_print("stancode y ~ x", cat(stancode(y ~ x, data = dd, family = ordbeta())))
try_print("cens", stancode(y | cens(cen) ~ x, data = dd, family = ordbeta()))
try_print("trunc", stancode(y | trunc(lb = 0) ~ x, data = dd,
                            family = ordbeta()))
try_print("mi", stancode(y | mi() ~ x, data = dd, family = ordbeta()))
try_print("weights", nchar(stancode(y | weights(x^2) ~ x, data = dd,
                                    family = ordbeta())))
try_print("subset", nchar(stancode(bf(y | subset(x > 0) ~ x) +
                                     bf(x ~ 1) + set_rescor(FALSE),
                                   data = transform(dd, x = x),
                                   family = ordbeta())))
try_print("mixture", nchar(stancode(y ~ x, data = dd,
                                    family = mixture(ordbeta, ordbeta))))
try_print("mixture with beta", nchar(stancode(y ~ x, data = dd,
                                    family = mixture(ordbeta, gaussian))))
try_print("y out of range", stancode(y2 ~ x, data = dd, family = ordbeta()))
try_print("nl", nchar(stancode(bf(y ~ a + b * x, a + b ~ 1, nl = TRUE),
                               data = dd, family = ordbeta(),
                               prior = prior(normal(0, 1), nlpar = "a") +
                                 prior(normal(0, 1), nlpar = "b"))))
try_print("mi() predictor", nchar(stancode(
  bf(y ~ mi(x)) + bf(x | mi() ~ 1) + set_rescor(FALSE),
  data = dd, family = list(ordbeta(), gaussian()))))
sc <- stancode(y ~ x, data = dd, family = mixture(ordbeta, ordbeta))
cat("\n== mixture code\n", sc, "\n")
cat("\n== posterior_epred / predict exist:",
    exists("posterior_epred_ordbeta", asNamespace("brms")),
    exists("posterior_predict_ordbeta", asNamespace("brms")),
    exists("log_lik_ordbeta", asNamespace("brms")),
    exists("log_lik_ordbeta", asNamespace("brms")), "\n")
cat("stanli installed:", requireNamespace("stanli", quietly = TRUE), "\n")
cat("DONE\n")
