# Lane nlpole2: the two wall tests of test-fit-restart.R that the
# ungated far start changes: the fit returned (logLik, b, code, classes),
# and on the lane's arm, what each nl_far_at_max() call saw.
#   wall3   bernoulli band data seed 3, the pole on the row x1 (seed 503)
#   bin5    binomial binnear_data(5, 20)
# NLPOLE2_ARM=before|after Rscript dev/nlpole2-wallcase.R
source("dev/nlpole2-common.R")
if (exists("nl_far_at_max", envir = ns)) {
  suppressMessages(trace("nl_far_at_max", where = ns, print = FALSE,
    exit = quote({
      an <- ns$se_fit_analysis(r$fit, force = TRUE)
      cat(sprintf("   FAR b %.6g code %d ll %.6f at max %s lost %s\n",
                  r$fit$estimates$beta[2], r$fit$opt$convergence,
                  as.numeric(logLik(r$fit)), returnValue(),
                  if (length(an$lost)) paste(an$lost, collapse = "+") else
                    "-"))
    })))
}
show <- function(tag, r) {
  cat(sprintf("CASE %s | ll %.6f code %s b %.6g a %.6g | warn %s msg %s\n",
              tag, llv(r), r$opt$convergence, r$estimates$beta[2],
              r$estimates$beta[1], wsum(r), msum(r)))
}
band_data <- function(seed, inv = -2) {
  set.seed(seed)
  x <- runif(400, 0, 4)
  x <- x[abs(x - 2) > 0.3]
  data.frame(x = x, y = 1 / (x + inv) + rnorm(length(x), 0, 0.2))
}
binnear_data <- function(seed, trials) {
  set.seed(seed)
  x <- runif(300, 0, 4)
  x <- x[abs(x - 2) > 0.3]
  p0 <- min(x[x > 2]) - 0.003
  set.seed(seed + 900)
  n <- rep(trials, length(x))
  data.frame(x = x, n = n, y = rbinom(length(x), n, plogis(1 / (x - p0))))
}
band_body <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
d <- band_data(3)
x1 <- min(d$x[d$x > 2])
set.seed(503)
p <- plogis(2 / (d$x - x1))
p[d$x == x1] <- 1
d$y <- rbinom(nrow(d), 1, p)
cat("wall3: -min(x)", -min(d$x), "-max(x)", -max(d$x), "\n")
show("wall3", tt(frm(band_body, family = bernoulli(), data = d)))
d <- binnear_data(5, 20)
cat("bin5: -min(x)", -min(d$x), "-max(x)", -max(d$x), "\n")
show("bin5", tt(frm(bf(y | trials(n) ~ a / (x + b), a + b ~ 1, nl = TRUE),
                    family = binomial(), data = d)))
cat("DONE\n")
