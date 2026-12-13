# a / (e^3 + x^3) on x of both signs, pole at x = -2 (hole 0.3 seed 19).
# The exact maximum over the pole's place (glob_w() of
# dev/nlpole2-common.R): with w = e^3 the body is a / (w - X), X = -x^3,
# so for each w the best a is least squares and the best sigma the ML
# one, in closed form; each gap between adjacent walls X_i, and each side
# beyond them to 1000 times their range, is maximized by optimize().
hill3_glob <- function(d) {
  X <- -d$x^3
  y <- d$y
  n <- length(y)
  fit_w <- function(w) {
    z <- 1 / (w - X)
    a <- sum(y * z) / sum(z * z)
    s2 <- sum((y - a * z)^2) / n
    list(ll = -n / 2 * (log(2 * pi * s2) + 1), a = a, s2 = s2)
  }
  wv <- sort(unique(X))
  r <- diff(range(wv))
  iv <- rbind(cbind(wv[-length(wv)], wv[-1L]),
              c(wv[1] - 1e3 * r, wv[1]),
              c(wv[length(wv)], wv[length(wv)] + 1e3 * r))
  best <- list(ll = -Inf)
  for (i in seq_len(nrow(iv))) {
    o <- optimize(function(w) fit_w(w)$ll, iv[i, ], maximum = TRUE,
                  tol = 1e-12)
    if (is.finite(o$objective) && o$objective > best$ll) {
      best <- c(fit_w(o$maximum), w = o$maximum)
    }
  }
  best
}
case <- list(
  id = "d-nl-hill3-probe-hole19",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release', 'From lane",
    "nlpole2': LOW. A fit whose sign-probe refit did not settle is not",
    "escaped. Construction: dev/nlpole2-repro.R hill (dev/nlpole2-findings.md",
    "section 1), hole 0.3 seed 19, 33.473 short, warned",
    "frmtmb_nl_multistart_unsettled."),
  mechanism = "nonlinear poles",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 19L,
  data = function(seed) {
    set.seed(seed)
    x <- runif(400, -4, 4)
    x <- x[abs(x + 2) > 0.3]
    data.frame(x = x, y = 1 / (8 + x^3) + rnorm(length(x), 0, 0.2))
  },
  fit = function(d, ...) frm(bf(y ~ a / (e^3 + x^3), a + e ~ 1, nl = TRUE),
                             data = d, ...),
  ref = list(
    # route B is an exact profile maximized in every gap between the poles,
    # a global maximum by construction, so one start of route A reaching
    # it is enough (settle.R)
    exhaustive = TRUE,
    # The same gaussian likelihood as the fit's, no constant.
    indep = function(d) {
      g <- hill3_glob(d)
      list(nll = -g$ll, how = "exact profile over every gap of the walls")
    },
    # In dense data the maximum sits in a gap between two adjacent walls
    # that no random start finds, so the profile's maximum is a start.
    starts = function(keys, p_fit) {
      g <- hill3_glob(case$data(case$seed))
      p <- p_fit
      p[keys == "beta:a_(Intercept)"] <- g$a
      p[keys == "beta:e_(Intercept)"] <- sign(g$w) * abs(g$w)^(1 / 3)
      p[keys == "betad:sigma_(Intercept)"] <- 0.5 * log(g$s2)
      rbind(p)
    },
    # the multi-start's box: the walls run over e in (-4, 4), and the
    # pole term's amplitude (1 in the data) is far from the stop's a
    box = list("beta:e_(Intercept)" = c(-5, 5),
               "beta:a_(Intercept)" = c(-3, 3))
  )
)
