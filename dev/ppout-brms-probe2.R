# Lane ppout: why brms's quantile output errors on a hand-built prep.
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(brms))
cat("lib: brms", as.character(packageVersion("brms")), "\n")
mkprep <- function(fam, dpars, Y, lb = NULL, ub = NULL, trials = NULL) {
  S <- nrow(dpars[[1]])
  prep <- structure(list(ndraws = S, nobs = length(Y)), class = "brmsprep")
  prep$dpars <- dpars
  prep$family <- fam
  prep$family$fun <- fam$family
  prep$data <- list(Y = Y, lb = lb, ub = ub, trials = trials)
  prep
}
lam <- matrix(c(3, 3.5), 2, 4)
pr <- mkprep(poisson(), list(mu = lam), Y = c(0, 2, 5, 9), lb = rep(2, 4),
             ub = rep(6, 4))
r <- try(brms:::posterior_predict.brmsprep(pr, output = "quantile", p = 0.5))
print(r)
options(error = NULL)
r <- tryCatch(brms:::posterior_predict.brmsprep(pr, output = "quantile", p = 0.5),
              error = function(e) print(sys.calls()))
withCallingHandlers(
  try(brms:::posterior_predict.brmsprep(pr, output = "quantile", p = 0.5)),
  error = function(e) {
    cl <- sys.calls()
    for (k in seq_along(cl)) cat(k, ":", deparse(cl[[k]])[1], "\n")
  })
# the summary-only partial match: `p` reaching probs?
print(names(formals(brms:::posterior_predict.brmsprep)))
r2 <- brms:::posterior_predict_poisson(1, pr, output = "quantile", p = 0.5)
print(r2)
pr$dpars$mu <- lam
r3 <- try(brms:::predict_discrete_helper(1, pr, "quantile", "pois",
                                          lambda = lam[, 1], p = 0.5))
print(r3)
