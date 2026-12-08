# Lane port224: a count's trunc(lb = ) at a bound that is not a whole
# number (brms 2.24.0's log_lik:823 reads lb = 2.5 as Y >= 3, brms#1923).
# Where can frmtmb meet such a bound, and what does it compute there?
#
#   Rscript dev/port224-probe-trunc.R > dev/port224-log/probe-trunc.txt 2>&1
#
# Seed 1. Reference values from R's ppois(), dpois().
source("dev/brmsport-suite.R")
brms_suite_set_libs()
brms_suite_header()
suppressMessages(library(frmtmb))
cat("lib:", dirname(system.file(package = "frmtmb")), "frmtmb",
    format(utils::packageVersion("frmtmb")), "\n")
set.seed(1)
lam <- 3
show <- function(label, x) cat(sprintf("%-58s %s\n", label, format(x, digits = 10)))
try_show <- function(label, expr) {
  r <- tryCatch(expr, error = function(e) paste("ERROR:", conditionMessage(e)))
  show(label, r)
}

# 1. the row density, as log_lik() and the objective read it
fam <- frmtmb::brmsfamily("poisson")
rl <- function(y, lb, ub) {
  av <- list(trunc_lb = lb, trunc_ub = ub)
  as.numeric(frmtmb::row_lpdf(fam, y, y, list(mu = lam), av, NULL,
                              exact = TRUE))
}
ref <- function(y, lb, ub) {
  dpois(y, lam, log = TRUE) - log(ppois(ub, lam) - ppois(ceiling(lb) - 1, lam))
}
for (lb in c(2, 2.5, 2.000001, 1.999999)) {
  show(sprintf("row_lpdf y = 3, lb = %s, ub = 6", format(lb, digits = 8)),
       c(frmtmb = rl(3, lb, 6), brms_ceiling = ref(3, lb, 6)))
}
show("row_lpdf y = 2, lb = 2.5, ub = 6 (y below the window)",
     rl(2, 2.5, 6))
# the probability scale path (a family without cdf_log): binomial?
cat("cdf_log slots: poisson", !is.null(fam$cdf_log), "\n")

# 2. frm() with a bound that is not a whole number
n <- 200
d <- data.frame(y = rpois(n, lam))
d <- d[d$y >= 3 & d$y <= 6, , drop = FALSE]
d$lb <- 2.5
d$lb2 <- 2
try_show("frm(y | trunc(lb = 2.5, ub = 6))",
         {
           f <- frm(bf(y | trunc(lb = lb, ub = 6) ~ 1), family = poisson(),
                    data = d)
           exp(fixef(f)[1, 1])
         })
f2 <- frm(bf(y | trunc(lb = lb2, ub = 6) ~ 1), family = poisson(), data = d)
cat("fit with lb = 2: lambda", format(exp(fixef(f2)[1, 1]), digits = 10), "\n")
f3 <- frm(bf(y | trunc(lb = 3, ub = 6) ~ 1), family = poisson(), data = d)
cat("fit with lb = 3: lambda", format(exp(fixef(f3)[1, 1]), digits = 10), "\n")

# 3. newdata with a bound that is not a whole number
nd <- data.frame(y = 3, lb2 = 2.5)
try_show("fitted(f2, newdata lb = 2.5)",
         as.numeric(fitted(f2, newdata = nd)[, 1]))
try_show("fitted(f3) (lb = 3) row 1", as.numeric(fitted(f3)[1, 1]))
nd3 <- data.frame(y = 3, lb2 = 3)
try_show("fitted(f2, newdata lb = 3)",
         as.numeric(fitted(f2, newdata = nd3)[, 1]))
try_show("predict(f2, newdata lb = 2.5, output = density, q = 3)",
         as.numeric(predict(f2, newdata = nd, output = "density", q = 3,
                            summary = FALSE, ndraws = 1)))
try_show("predict(f2, newdata lb = 3, output = density, q = 3)",
         as.numeric(predict(f2, newdata = nd3, output = "density", q = 3,
                            summary = FALSE, ndraws = 1)))
lam2 <- exp(fixef(f2)[1, 1])
show("reference dpois(3)/(F(6)-F(2)) at the fitted lambda",
     dpois(3, lam2) / (ppois(6, lam2) - ppois(2, lam2)))

# 4. the count CDF slot itself at an argument that is not a whole number
# (the trunc() edge lb - 1 at lb = 2.5 or 1.999999 reaches it)
for (fn in c("poisson", "negbinomial", "binomial")) {
  fm <- frmtmb::brmsfamily(fn)
  dp <- switch(fn, poisson = list(mu = lam),
               negbinomial = list(mu = lam, shape = 2),
               binomial = list(mu = 0.3))
  av <- if (fn == "binomial") list(trials = 10) else list()
  for (x in c(1, 1.5, 0.999999, 1.000001, 5.5)) {
    pr <- frmtmb:::fam_log_pair(fm, x, dp, av, NULL, 1L)
    r <- switch(fn, poisson = ppois(x, lam, log.p = TRUE),
                negbinomial = pnbinom(x, size = 2, mu = lam, log.p = TRUE),
                binomial = pbinom(x, 10, 0.3, log.p = TRUE))
    show(sprintf("%s log F(%s): frmtmb, R", fn, format(x, digits = 8)),
         c(as.numeric(pr$lF), r))
  }
}
