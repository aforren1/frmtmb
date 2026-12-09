# beta(2, 2) on a slope the data put below 0, no bound, and a caller's
# start on 0, where the prior's density is 0.
case <- list(
  id = "d-prior-start-zero-density",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.83.0 release', 'From lane",
    "famend': LOW. A caller's start where a prior's density is 0, with no",
    "bound, stops there at code 0 with the objective Inf. Construction:",
    "dev/famend-probe-beta22.R (c5198119), seed 1, 'no bound, start 0'."),
  mechanism = "priors and bounds",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "MAP",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    n <- 120
    d <- data.frame(x = rnorm(n), z = rnorm(n),
                    g = factor(rep(1:10, each = 12)))
    d$y <- 1 + 0.3 * d$z + rnorm(10)[d$g] * 0.3 + rnorm(n, sd = 0.3)
    # the probe's yneg: the slope the data want is about -0.5
    d$y <- d$y - 0.8 * d$z
    d[, c("y", "z")]
  },
  fit = function(d, ...) frm(y ~ z, data = d,
                             prior = set_prior("beta(2, 2)", class = "b",
                                               coef = "z"),
                             start = list(beta = c(1, 0)), ...),
  ref = list(
    # The gaussian likelihood plus the beta(2, 2) log density of the
    # slope, written out; frm() puts no other prior on this call (flat
    # intercept and sigma), so the penalized objectives are equal with no
    # constant. The slope is taken through plogis() to stay in (0, 1).
    indep = function(d) {
      nll <- function(q) {
        b1 <- plogis(q[2])
        -sum(dnorm(d$y, q[1] + b1 * d$z, exp(q[3]), log = TRUE)) -
          dbeta(b1, 2, 2, log = TRUE)
      }
      best <- NULL
      for (s in c(-6, -3, 0, 3)) {
        o <- nlminb(c(mean(d$y), s, log(sd(d$y))), nll,
                    control = list(rel.tol = 1e-14))
        if (is.null(best) || o$objective < best$objective) best <- o
      }
      list(nll = best$objective, how = "hand-written gaussian + beta(2, 2)")
    },
    # The penalized objective is finite only for the slope in (0, 1) and
    # rises to +Inf at both ends, so its maximum is inside; the default
    # box (3 units around 0) puts about a sixth of the starts there, and
    # these starts add a grid inside the support.
    starts = function(keys, p_fit) {
      j <- which(keys == "beta:z")
      out <- NULL
      for (v in c(0.01, 0.05, 0.2, 0.5, 0.8)) {
        p <- p_fit
        p[j] <- v
        out <- rbind(out, p)
      }
      out
    }
  )
)
