# Two-state gaussian hidden Markov model over 20 short sequences,
# stationary initial distribution.
case <- list(
  id = "c-ext-lat-hmm-seq",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.latent/man/hmm.Rd example: set.seed(11), 20",
    "sequences of 25, means 0 and 3, sd 0.6, bf(y ~ 1),",
    "hmm(K = 2, gaussian(), time = t, group = id)"),
  mechanism = "none",
  family_group = "latent",
  extension = "frmtmb.latent",
  re = "none",
  method = "ML",
  packages = "frmtmb.latent",
  seed = 11L,
  data = function(seed) {
    set.seed(seed)
    n_seq <- 20; len <- 25
    G <- matrix(c(0.9, 0.1, 0.2, 0.8), 2, 2, byrow = TRUE)
    mu <- c(0, 3); sg <- c(0.6, 0.6)
    do.call(rbind, lapply(seq_len(n_seq), function(id) {
      s <- integer(len); s[1] <- 1L
      for (t in 2:len) s[t] <- sample.int(2, 1, prob = G[s[t - 1], ])
      data.frame(id = id, t = seq_len(len),
                 y = rnorm(len, mu[s], sg[s]), state = s)
    }))
  },
  fit = function(d, ...) frm(bf(y ~ 1),
                             family = hmm(K = 2, gaussian(), time = t,
                                          group = id),
                             data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "y"),
  ref = list(
    # The states are exchangeable, so the likelihood has two labelings
    # of one value. The fit starts the state means at spread quantiles
    # (state 1 low); these boxes keep route A's starts on that labeling,
    # so its SEs are the same parameters' (a start of the other labeling
    # reaches the same value with the keys swapped).
    box = list("beta:mu1_(Intercept)" = c(-1.5, 1.4),
               "beta:mu2_(Intercept)" = c(1.6, 4.5)),
    # The forward algorithm written in plain R: the stationary initial
    # distribution of a constant 2 x 2 transition matrix (?hmm, "Initial
    # distribution"), gaussian emissions, each sequence summed out
    # exactly. The same likelihood, no constant. The charts agree: means
    # and log sds as frmtmb writes them, p[5] = logit P(1 to 2) = tr12,
    # p[6] = logit P(2 to 1) = -tr22, so every SE is comparable.
    indep = function(d) {
      seqs <- split(d$y, d$id)
      nll <- function(p) {
        mu <- p[1:2]; sg <- exp(p[3:4])
        a12 <- stats::plogis(p[5]); a21 <- stats::plogis(p[6])
        G <- matrix(c(1 - a12, a12, a21, 1 - a21), 2, 2, byrow = TRUE)
        dl <- c(a21, a12) / (a12 + a21)
        tot <- 0
        for (y in seqs) {
          f <- dl * stats::dnorm(y[1], mu, sg)
          c0 <- sum(f); tot <- tot + log(c0); f <- f / c0
          for (t in seq_along(y)[-1]) {
            f <- as.vector(f %*% G) * stats::dnorm(y[t], mu, sg)
            c0 <- sum(f); tot <- tot + log(c0); f <- f / c0
          }
        }
        -tot
      }
      best <- NULL
      for (st in list(c(0, 3, log(0.6), log(0.6), -2, -1.5),
                      c(0.3, 2.5, 0, 0, -1, -1),
                      c(-0.3, 3.3, -1, -1, -3, -3))) {
        op <- stats::nlminb(st, nll, control = list(rel.tol = 1e-13,
                                                   eval.max = 5000,
                                                   iter.max = 5000))
        if (is.null(best) || op$objective < best$objective) best <- op
      }
      H <- numDeriv::hessian(nll, best$par)
      se <- sqrt(diag(solve(H)))
      names(se) <- c("beta:mu1_(Intercept)", "beta:mu2_(Intercept)",
                     "betad:sigma1_(Intercept)", "betad:sigma2_(Intercept)",
                     "betad:tr12_(Intercept)", "betad:tr22_(Intercept)")
      list(nll = best$objective, se = se,
           how = "hand-written forward algorithm, plain R, 3 starts")
    }
  )
)
