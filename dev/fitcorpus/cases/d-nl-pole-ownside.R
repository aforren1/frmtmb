# a / (b - x) with the pole beyond the data, at x = 6.
# The exact maximum over the pole's place: for each b the best a is least
# squares and the best sigma the ML one, in closed form; each gap between
# adjacent walls x_i, and each side beyond them to 1000 times their range,
# is maximized by optimize() (glob_w() of dev/nlpole2-common.R).
pole_glob <- function(d) {
  X <- d$x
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
  id = "d-nl-pole-ownside",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release', 'From lane",
    "nlpole2': LOW. A fit beyond a band is not restarted on its own side.",
    "Construction: dev/reviews/nlpole2-rv-sinh.R body lin, seed 5 (284.454",
    "below the maximum at b 6.00, warned)."),
  mechanism = "nonlinear poles",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 5L,
  data = function(seed) {
    set.seed(seed)
    n <- 200
    d <- data.frame(x = runif(n, 0.1, 5))
    d$y <- 1 / (6 - d$x) + rnorm(n, 0, 0.05)
    d
  },
  fit = function(d, ...) frm(bf(y ~ a / (b - x), a + b ~ 1, nl = TRUE),
                             data = d, ...),
  ref = list(
    # route B is an exact profile maximized in every gap between the poles,
    # a global maximum by construction, so one start of route A reaching
    # it is enough (settle.R)
    exhaustive = TRUE,
    # The same gaussian likelihood as the fit's, no constant.
    indep = function(d) {
      g <- pole_glob(d)
      list(nll = -g$ll, how = "exact profile over every gap of the walls")
    },
    # The stop is at b 3.9e9 on the ridge to the linear limit, so the
    # default box (4 units around it) holds no pole; the walls run over b
    # in (0.1, 5) and the amplitude in the data is 1.
    box = list("beta:b_(Intercept)" = c(-5, 15),
               "beta:a_(Intercept)" = c(-3, 3))
  )
)
