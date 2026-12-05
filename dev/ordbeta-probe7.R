# Lane ordbeta, probe 7 (brms 2.24.0 only, frmtmb not loaded):
#   1. posterior_predict(output = "probability") on an ordbeta prep;
#   2. the Stan code of a censored mixture with an ordbeta component;
#   3. brms's default priors of a mixture with ordbeta components.
# Output: dev/ordbeta-out/probe7.txt
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(brms))
cat("brms", format(packageVersion("brms")), "\n")
set.seed(1)
ns <- 6
nobs <- 3
prep <- structure(list(ndraws = ns, nobs = nobs), class = "brmsprep")
prep$dpars <- list(mu = matrix(0.6, ns, nobs), phi = rep(5, ns),
                   xi = rep(-1.5, ns), kappa = rep(3, ns))
prep$family <- brms::ordbeta()
prep$family$fun <- "ordbeta"
prep$data <- list(Y = c(0.2, 0.5, 0.9))
for (out in c("random", "probability", "pit", "density", "quantile")) {
  r <- tryCatch(
    brms:::posterior_predict.brmsprep(prep, output = out, q = 0.5, p = 0.5),
    error = function(e) paste("ERROR:", conditionMessage(e)))
  cat("\n== output =", out, "\n")
  print(r)
}
cat("\npordbeta(0.5) at these parameters:",
    brms::pordbeta(0.5, 0.6, 5, -1.5, 3), "\n")
cat("dordbeta(0.5):", brms::dordbeta(0.5, 0.6, 5, -1.5, 3), "\n")
cat("qordbeta(0.5):", brms::qordbeta(0.5, 0.6, 5, -1.5, 3), "\n")

dd <- data.frame(y = c(0, 1, runif(58)), x = rnorm(60), cen = 0)
sc <- tryCatch(brms::stancode(brms::bf(y | cens(cen) ~ x), data = dd,
                              family = brms::mixture(brms::ordbeta(),
                                                     "gaussian")),
               error = function(e) paste("ERROR:", conditionMessage(e)))
cat("\n== censored mixture(ordbeta, gaussian)\n")
cat(grep("ordbeta_l|lcdf|lccdf", strsplit(sc, "\n")[[1]], value = TRUE),
    sep = "\n")
cat("defines ordbeta_lcdf:", grepl("real ordbeta_lcdf", sc),
    " ordbeta_lccdf:", grepl("real ordbeta_lccdf", sc), "\n")
dp <- as.data.frame(default_prior(brms::bf(y ~ x), data = dd,
                                  family = brms::mixture(brms::ordbeta(),
                                                         brms::ordbeta())))
cat("\n== default priors, mixture(ordbeta, ordbeta)\n")
print(dp[, c("prior", "class", "dpar", "lb", "ub")])
cat("DONE\n")
