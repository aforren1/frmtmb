# A separated bernoulli fit with a proper prior on the slope: the
# penalized objective has a maximum.
case <- list(
  id = "d-sep-linear-prior",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.85.0 release', 'From lane",
    "nlpole': MEDIUM. The linear separation certificate ignores a prior.",
    "Construction: dev/reviews/nlpole-review-sep.R (c5198119), 'SEP linear",
    "prior', set.seed(800 + 1)."),
  mechanism = "separation under a prior",
  family_group = "binary",
  extension = "core",
  re = "none",
  method = "MAP",
  packages = character(0),
  seed = 801L,
  data = function(seed) {
    set.seed(seed)
    x <- runif(100, 0, 4)
    data.frame(x = x, y = as.integer(x > 2), z = x - 2)
  },
  fit = function(d, ...) frm(bf(y ~ z), data = d, family = bernoulli(),
                             prior = prior(normal(0, 2), class = "b"), ...),
  ulp = fc_ulp_col("z"),
  ref = list(
    # The bernoulli log-likelihood plus the normal(0, 2) log density of
    # the slope, written out; the intercept is flat in frm() here, so the
    # penalized objectives are equal with no constant.
    indep = function(d) {
      nll <- function(q) {
        eta <- q[1] + q[2] * d$z
        -sum(d$y * plogis(eta, log.p = TRUE) +
               (1 - d$y) * plogis(-eta, log.p = TRUE)) -
          dnorm(q[2], 0, 2, log = TRUE)
      }
      o <- nlminb(c(0, 1), nll, control = list(rel.tol = 1e-14))
      se <- sqrt(diag(solve(numDeriv::hessian(nll, o$par))))
      names(se) <- c("beta:(Intercept)", "beta:z")
      list(nll = o$objective, se = se,
           how = "hand-written penalized logistic, nlminb")
    }
  )
)
