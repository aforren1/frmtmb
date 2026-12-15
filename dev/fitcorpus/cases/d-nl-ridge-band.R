# a / (sinh(b) - x) with the pole at x = 6, beyond the rows, fitted with
# the nonlinear starts off: the fit stops on the ridge toward b -> -Inf,
# where only a / sinh(b) is determined, 267 below the maximum at b 2.49.
case <- list(
  id = "d-nl-ridge-band",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.89.0 release (2026-12-11)',",
    "'From the flat fix of the consolidation': MEDIUM, R2 'A ridge fit",
    "stops 267 below its maximum and no check says short'. Construction:",
    "tests/testthat/test-fit-restart.R, 'a fit beyond a band is",
    "restarted past its other end on any ridge', its `off` fit",
    "(frmtmb_control(nl_starts = FALSE)), data seed 1"),
  mechanism = "nonlinear poles",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    # the model with a = 1, sinh(b) = 6, sigma 0.05
    set.seed(seed)
    d <- data.frame(x = stats::runif(200, 0.1, 5))
    d$y <- 1 / (6 - d$x) + stats::rnorm(200, 0, 0.05)
    d
  },
  fit = function(d, ...) frm(bf(y ~ a / (sinh(b) - x), a + b ~ 1, nl = TRUE),
                             data = d,
                             control = frmtmb_control(nl_starts = FALSE), ...),
  ref = list(
    # the test's reference start (a 1, b asinh(6)), sigma at the stop: the
    # default box around the ridge stop and the tape's start crosses the
    # band of poles (sinh(b) in [0.1, 5]): a start there stays between two
    # rows' poles, and one beyond 5 is rare in the box
    starts = function(keys, p_fit) {
      p <- p_fit
      p[keys == "beta:a_(Intercept)"] <- 1
      p[keys == "beta:b_(Intercept)"] <- asinh(6)
      p[keys == "betad:sigma_(Intercept)"] <- log(0.05)
      rbind(p)
    },
    # route B is an exact profile maximized in every gap between the poles,
    # a global maximum by construction, so one start of route A reaching
    # it is enough (settle.R; as d-nl-loose-pole)
    exhaustive = TRUE,
    # The gaussian likelihood profiled exactly: for a fixed b the body is
    # a times z = 1 / (sinh(b) - x), so a and sigma have closed forms and
    # -log L(b) = n/2 (log(2 pi RSS(b) / n) + 1). b is optimized in every
    # gap between the rows' poles (asinh of the sorted x) and beyond both
    # ends (down to b -40 on the ridge's side, up to 12 on the side of the
    # maximum), the best kept. The same density as the package's, no
    # constant. SEs from the Hessian of the full -log L in (a, b, log
    # sigma) there.
    indep = function(d) {
      x <- d$x; y <- d$y; n <- length(y)
      prof <- function(b) {
        z <- 1 / (sinh(b) - x)
        a <- sum(y * z) / sum(z * z)
        n / 2 * (log(2 * pi * sum((y - a * z)^2) / n) + 1)
      }
      xs <- sort(unique(asinh(x)))
      lo <- c(-40, xs + 1e-12)
      hi <- c(xs - 1e-12, 12)
      best <- NULL
      for (i in seq_along(lo)) {
        if (!(hi[i] > lo[i])) next
        r <- stats::optimize(prof, c(lo[i], hi[i]), tol = 1e-12)
        if (is.null(best) || r$objective < best$objective) best <- r
      }
      b <- best$minimum
      z <- 1 / (sinh(b) - x)
      a <- sum(y * z) / sum(z * z)
      ls <- 0.5 * log(sum((y - a * z)^2) / n)
      nll <- function(p) {
        -sum(stats::dnorm(y, p[1] / (sinh(p[2]) - x), exp(p[3]), log = TRUE))
      }
      H <- stats::optimHess(c(a, b, ls), nll)
      se <- sqrt(diag(solve(H)))
      list(nll = best$objective,
           se = c("beta:a_(Intercept)" = se[1], "beta:b_(Intercept)" = se[2],
                  "betad:sigma_(Intercept)" = se[3]),
           how = "exact profile in b over every gap between the poles")
    }
  )
)
