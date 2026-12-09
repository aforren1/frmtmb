# a / ((x + b)(x + c)(x + e)(x + f)) on data with four poles.
# The profile in the four pole coefficients: the best a is least squares
# and the best sigma the ML one, in closed form (dev/reviews/
# nlpole2-rv-chain.R prof()); Nelder-Mead from the true poles and from
# the true poles each moved by 0.05 toward the next row.
four_prof <- function(d) {
  poles <- c(0.4, 1.4, 2.6, 3.6)
  n <- nrow(d)
  fit_q <- function(q) {
    z <- 1 / Reduce(`*`, lapply(q, function(v) d$x + v))
    a <- sum(d$y * z) / sum(z * z)
    s2 <- sum((d$y - a * z)^2) / n
    list(ll = -n / 2 * (log(2 * pi * s2) + 1), a = a, s2 = s2)
  }
  best <- list(ll = -Inf)
  for (sh in c(0, 0.05, -0.05)) {
    o <- optim(-poles + sh, function(q) {
      v <- fit_q(q)$ll
      if (is.finite(v)) -v else 1e10
    }, control = list(reltol = 1e-14, maxit = 20000))
    o <- optim(o$par, function(q) {
      v <- fit_q(q)$ll
      if (is.finite(v)) -v else 1e10
    }, control = list(reltol = 1e-14, maxit = 20000))
    if (-o$value > best$ll) best <- c(fit_q(o$par), list(q = o$par))
  }
  best
}
case <- list(
  id = "d-nl-pole-four",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release', 'From lane",
    "nlpole2': LOW. With four poles the kept run depends on the order of",
    "the escape's runs on one tape. Construction:",
    "dev/reviews/nlpole2-rv-chain.R 4 4 (four poles, seed 4)."),
  mechanism = "nonlinear poles",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 4L,
  data = function(seed) {
    poles <- c(0.4, 1.4, 2.6, 3.6)
    set.seed(seed)
    x <- runif(500, 0, 4)
    for (p in poles) x <- x[abs(x - p) > 0.2]
    yt <- 1 / Reduce(`*`, lapply(poles, function(p) x - p))
    data.frame(x = x, y = yt + rnorm(length(x), 0, 0.2))
  },
  fit = function(d, ...) frm(bf(y ~ a / ((x + b) * (x + c) * (x + e) *
                                           (x + f)),
                                a + b + c + e + f ~ 1, nl = TRUE),
                             data = d, ...),
  ref = list(
    # The same gaussian likelihood as the fit's, a and sigma profiled out
    # exactly, no constant.
    indep = function(d) {
      g <- four_prof(d)
      list(nll = -g$ll, how = "profile in the poles, Nelder-Mead from truth")
    },
    starts = function(keys, p_fit) {
      g <- four_prof(case$data(case$seed))
      p <- p_fit
      p[keys == "beta:a_(Intercept)"] <- g$a
      for (k in 1:4) {
        p[keys == paste0("beta:", c("b", "c", "e", "f")[k],
                         "_(Intercept)")] <- g$q[k]
      }
      p[keys == "betad:sigma_(Intercept)"] <- 0.5 * log(g$s2)
      # and ten starts with each true pole moved by up to 0.15 (inside
      # its hole of rows), a and sigma at the stop: the random starts of
      # a 6-dimensional box almost never put four poles in four holes
      set.seed(44)
      out <- rbind(p)
      for (i in 1:10) {
        q <- p_fit
        for (k in 1:4) {
          q[keys == paste0("beta:", c("b", "c", "e", "f")[k],
                           "_(Intercept)")] <-
            -c(0.4, 1.4, 2.6, 3.6)[k] + runif(1, -0.15, 0.15)
        }
        q[keys == "beta:a_(Intercept)"] <- 1
        out <- rbind(out, q)
      }
      out
    },
    # the walls run over each pole coefficient in (-4, 0) and the
    # amplitude in the data is 1
    box = list("beta:a_(Intercept)" = c(-3, 3),
               "beta:b_(Intercept)" = c(-4.5, 0.5),
               "beta:c_(Intercept)" = c(-4.5, 0.5),
               "beta:e_(Intercept)" = c(-4.5, 0.5),
               "beta:f_(Intercept)" = c(-4.5, 0.5))
  )
)
