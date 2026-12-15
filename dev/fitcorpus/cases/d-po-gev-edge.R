# gen_extreme_value y ~ 1 on data with xi = -1.2, below the edge at -1:
# the fit runs to xi -> -1 and gev_xi_slope() reads the slope there.
case <- list(
  id = "d-po-gev-edge",
  kind = "DEFECT",
  source = paste(
    "path gev_xi_slope (round R2, lane r2cases part 2): its trigger is xi",
    "within 1e-3 of -1 with no predictor on xi (gev_fit_check()); the",
    "design of tests/testthat/test-family-fitend.R (fe_rgev(300, 0, 1,",
    "xi0), seed 4) with xi0 -1.2, past the edge, constructed here: the",
    "commit that added the path names no data set"),
  mechanism = "shape at its limit",
  family_group = "extreme",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 4L,
  data = function(seed) {
    set.seed(seed)
    xi0 <- -1.2
    data.frame(y = ((-log(stats::runif(300)))^(-xi0) - 1) / xi0)
  },
  fit = function(d, ...) frm(y ~ 1, family = gen_extreme_value(), data = d,
                             ...),
  ref = list(
    # No maximum on xi > -1 (the log1p link's range): the likelihood rises
    # toward xi = -1. There the density is exp(-(U - y) / s) / s with the
    # upper end U = mu + s >= max(y), so the supremum puts U at max(y) and
    # s at mean(max(y) - y): -log L = n log(s) + n. Draw 0's data; a ulp
    # draw moves it by far less than any gap scored.
    no_max = TRUE,
    sup = local({
      set.seed(4)
      y <- ((-log(stats::runif(300)))^1.2 - 1) / -1.2
      n <- length(y)
      s <- mean(max(y) - y)
      n * log(s) + n
    })
  )
)
