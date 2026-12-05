# Lane ppout: what brms 2.24.0's posterior_predict(output =) does on the
# edge cases frmtmb has to decide. Run alone:
#   Rscript dev/ppout-brms-probe.R > dev/ppout-out/brms-probe.txt 2>&1
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(brms))
cat("lib: brms", as.character(packageVersion("brms")), "\n")
show <- function(label, expr) {
  cat("\n==", label, "\n")
  r <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    cat("WARNING:", conditionMessage(w), "\n")
    invokeRestart("muffleWarning")
  }), error = function(e) {
    cat("ERROR:", conditionMessage(e), "\n")
    NULL
  })
  if (!is.null(r)) print(r)
  invisible(r)
}

for (k in 1:6) {
  nm <- paste0("brmsfit_example", k)
  f <- get(nm, asNamespace("brms"))
  cat(nm, ":", format(f$formula)[1], "| family", f$family$family,
      "| ndraws", ndraws(f), "| nobs", nobs(f), "\n")
}
fit <- rename_pars(brms:::brmsfit_example3)
cat("example3 family:", fit$family$family, "\n")
n <- nobs(fit)

show("default q = Y, probability, first 3 draws x 4 obs",
     posterior_predict(fit, output = "probability", ndraws = 3)[, 1:4])
show("scalar q = 15",
     posterior_predict(fit, output = "probability", q = 15, ndraws = 3)[, 1:4])
show("q of length nobs: is q[i] used for observation i?", {
  qv <- seq_len(n)
  a <- posterior_predict(fit, output = "probability", q = qv, draw_ids = 1:3)
  b <- sapply(1:4, function(i) posterior_predict(
    fit, output = "probability", q = qv[i], draw_ids = 1:3)[, i])
  list(vector_q = a[, 1:4], per_obs_scalar_q = b)
})
show("q of length 3 with 5 draws",
     posterior_predict(fit, output = "probability", q = 1:3,
                       draw_ids = 1:5)[, 1:2])
show("p of length 2",
     posterior_predict(fit, output = "quantile", p = c(0.2, 0.8),
                       draw_ids = 1:4)[, 1:2])
show("predict(output = 'probability')",
     head(predict(fit, output = "probability"), 3))
show("predict(output = 'quantile')",
     head(predict(fit, output = "quantile"), 3))
show("predict(output = 'quantile', p = 0.5)",
     head(predict(fit, output = "quantile", p = 0.5), 3))
show("density, log", posterior_predict(fit, output = "density", log = TRUE,
                                       draw_ids = 1:2)[, 1:3])
show("pit draws 1:3 obs 1:4, seed 1", {
  set.seed(1)
  posterior_predict(fit, output = "pit", draw_ids = 1:3)[, 1:4]
})

# hand-built preps, as brms's own tests build them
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
pp <- function(.obj, ...) brms:::posterior_predict.brmsprep(.obj, ...)
pr <- mkprep(poisson(), list(mu = lam), Y = c(0, 2, 5, 9), lb = rep(2, 4),
             ub = rep(6, 4))
show("trunc pois [2,6] probability at Y = 0,2,5,9", pp(pr, output = "probability"))
show("trunc pois [2,6] density at Y = 0,2,5,9", pp(pr, output = "density"))
show("trunc pois [2,6] quantile p = 0, 0.5, 1",
     sapply(c(0, 0.5, 1), function(p) pp(pr, output = "quantile", p = p)[1, 1]))
show("trunc pois [2,6] probability, lower.tail = FALSE",
     pp(pr, output = "probability", lower.tail = FALSE))
show("trunc pois [2,6] quantile p = 0.3, lower.tail = FALSE",
     pp(pr, output = "quantile", p = 0.3, lower.tail = FALSE))
show("trunc pois [2,6] quantile p = log(0.3), log.p = TRUE",
     pp(pr, output = "quantile", p = log(0.3), log.p = TRUE))
pr0 <- mkprep(poisson(), list(mu = lam), Y = c(0, 2, 5, 9))
show("pois density at q = 2.5", pp(pr0, output = "density", q = 2.5))
show("pois probability at q = 2.5", pp(pr0, output = "probability", q = 2.5))
show("pois quantile p = 0.5, lower.tail = FALSE",
     pp(pr0, output = "quantile", p = 0.5, lower.tail = FALSE))
show("pois quantile p = log(0.5), log.p = TRUE",
     pp(pr0, output = "quantile", p = log(0.5), log.p = TRUE))
show("pois quantile p = 1.2", pp(pr0, output = "quantile", p = 1.2))
show("pois probability log.p", pp(pr0, output = "probability", log.p = TRUE))
gp <- mkprep(gaussian(), list(mu = matrix(0, 2, 2), sigma = matrix(1, 2, 2)),
             Y = c(-1, 0.5), lb = c(0, 0), ub = c(1, 1))
show("trunc gaussian [0,1] probability at -1, 0.5", pp(gp, output = "probability"))
show("trunc gaussian [0,1] density at -1, 0.5", pp(gp, output = "density"))
show("trunc gaussian [0,1] quantile p = 0.25", pp(gp, output = "quantile", p = 0.25))
show("gaussian probability lower.tail = FALSE log.p at q = 40",
     pp(mkprep(gaussian(), list(mu = matrix(0, 1, 1), sigma = matrix(1, 1, 1)),
               Y = 40), output = "probability", lower.tail = FALSE,
        log.p = TRUE))
show("gaussian quantile p = -50, log.p = TRUE",
     pp(mkprep(gaussian(), list(mu = matrix(0, 1, 1), sigma = matrix(1, 1, 1)),
               Y = 0), output = "quantile", p = -50, log.p = TRUE))
show("bernoulli probability",
     pp(mkprep(bernoulli(), list(mu = matrix(0.3, 2, 2)), Y = c(0, 1)),
        output = "probability"))
show("binomial without trials",
     pp(mkprep(binomial(), list(mu = matrix(0.3, 2, 2)), Y = c(0, 1),
               trials = c(4, 4)), output = "density"))
show("output = 'pit' on ordbeta (no output formal)", {
  ob <- mkprep(brms::ordbeta(), list(mu = matrix(0.4, 2, 2),
                                     phi = matrix(3, 2, 2),
                                     xi = matrix(0.05, 2, 2),
                                     kappa = matrix(0.9, 2, 2)),
               Y = c(0, 0.4))
  set.seed(3)
  pp(ob, output = "probability")
})
show("output on mixture", {
  pm <- mkprep(gaussian(), list(mu = matrix(0, 2, 2)), Y = c(0, 1))
  pm$family$fun <- "mixture"
  pp(pm, output = "density")
})
show("output = 'Random' (case)", pp(pr0, output = "Random"))
show("output = 'prob' (partial)", pp(pr0, output = "prob")[1, ])
show("output = c('pit','density')", pp(pr0, output = c("pit", "density")))
