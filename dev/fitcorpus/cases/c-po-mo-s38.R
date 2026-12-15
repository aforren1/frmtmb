# gaussian ls ~ mo(income) * age, brms_monotonic's own data code: the fit
# can stop at the other sign's maximum or near the simplex chart's pole,
# and mo_search() searches the other sign and the faces.
case <- list(
  id = "c-po-mo-s38",
  kind = "CONTROL",
  source = paste(
    "path mo_search (round R2, lane r2cases part 2): its design case,",
    "tests/testthat/test-optima.R optima_mo_data(38) 'a mo() fit reaches",
    "the exact maximum'; on 0.68.1, with code 0 and no warning,",
    "seed 38 stopped 0.28 below, and on the simplex chart alone crept toward the chart's pole and stopped 0.23 below"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 38L,
  data = function(seed) {
    set.seed(seed)
    lev <- c("below_20", "20_to_40", "40_to_100", "greater_100")
    income <- factor(sample(lev, 100, TRUE), levels = lev, ordered = TRUE)
    ls <- c(30, 60, 70, 75)[income] + stats::rnorm(100, sd = 7)
    d <- data.frame(income, ls)
    d$age <- stats::rnorm(100, mean = 40, sd = 10)
    d
  },
  fit = function(d, ...) frm(ls ~ mo(income) * age, data = d, ...),
  ulp = fc_ulp_col("ls"),
  ref = list(
    # For each sign of the two scale coefficients the increments share that
    # sign, so the model is least squares under sign constraints, whose
    # optimum is the plain least-squares fit on its own support: the best
    # over every sign and support whose coefficients keep their signs is
    # the maximum, exactly (tests/testthat/test-optima.R
    # optima_mo_exact()).
    indep = function(d) {
      code <- as.integer(d$income) - 1L
      S <- sapply(1:3, function(k) as.numeric(code >= k))
      n <- nrow(d)
      best <- -Inf
      for (s1 in c(-1, 1)) for (s2 in c(-1, 1)) for (m1 in 0:7) {
        for (m2 in 0:7) {
          a1 <- which(bitwAnd(m1, c(1L, 2L, 4L)) > 0)
          a2 <- which(bitwAnd(m2, c(1L, 2L, 4L)) > 0)
          X <- cbind(1, d$age, S[, a1, drop = FALSE],
                     (S * d$age)[, a2, drop = FALSE])
          f <- stats::lm.fit(X, d$ls)
          cf <- f$coefficients[-(1:2)]
          if (anyNA(cf)) next
          sg <- c(rep(s1, length(a1)), rep(s2, length(a2)))
          if (any(sg * cf < 0)) next
          best <- max(best, -(n / 2) * (log(2 * pi * sum(f$residuals^2) /
                                              n) + 1))
        }
      }
      list(nll = -best, how = "least squares over every sign and support")
    }
  )
)
