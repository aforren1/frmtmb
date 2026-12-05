# Lane trunc: a non-integer lower bound on a count (lane compois's item
# 2): what frm() does with trunc(lb = 0.2) on poisson, and what brms
# 2.24.0's Stan program and log_lik() do with it.
#   TRUNC_ARM=<lane|base> Rscript dev/trunc-lbfrac.R
source("C:/Users/adf44/source/r/frmtmb-wt-trunc/dev/trunc-common.R")
set.seed(3)
d <- data.frame(y = rpois(50, 2))
d <- d[d$y >= 1, , drop = FALSE]
show <- function(lab, expr) {
  r <- tryCatch(expr, error = function(e) paste("ERROR:", conditionMessage(e)))
  cat(lab, ":", if (is.character(r)) r else format(r, digits = 12), "\n")
}
show("frm trunc(lb = 0.2) logLik",
     as.numeric(logLik(frm(y | trunc(lb = 0.2) ~ 1, family = poisson(),
                           data = d))))
show("frm trunc(lb = 1) logLik",
     as.numeric(logLik(frm(y | trunc(lb = 1) ~ 1, family = poisson(),
                           data = d))))
bf02 <- brms::bf(y | trunc(lb = 0.2) ~ 1)
sd02 <- tryCatch(brms::make_standata(bf02, data = d, family = poisson()),
                 error = function(e) e)
if (inherits(sd02, "error")) {
  cat("brms make_standata ERROR:", conditionMessage(sd02), "\n")
} else {
  cat("brms standata lb:", head(sd02$lb), " class", class(sd02$lb), "\n")
}
code <- tryCatch(brms::make_stancode(bf02, data = d, family = poisson()),
                 error = function(e) conditionMessage(e))
cat(grep("lb|lccdf", strsplit(code, "\n")[[1]], value = TRUE), sep = "\n")
# brms's log_lik on a hand-built prep, as in dev/trunc-tails.R
mu <- 2
prep <- structure(list(dpars = list(mu = matrix(mu, 1, 1)),
                       data = list(Y = 3, lb = 0.2), ndraws = 1, nobs = 1,
                       family = brms::brmsfamily("poisson")),
                  class = "brmsprep")
bll <- brms:::log_lik_poisson(1, prep)
cat("brms log_lik y = 3, lb = 0.2:", format(bll, digits = 12),
    " ref ceiling:", format(dpois(3, mu, log = TRUE) -
                              ppois(0, mu, lower.tail = FALSE, log.p = TRUE),
                            digits = 12),
    " ref none:", format(dpois(3, mu, log = TRUE), digits = 12), "\n")
