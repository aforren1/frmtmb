# rel085 key-table copy (lane smoothsd) of dev/smoothsd-designs.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - none (copied because smoothsd-smoothsd-nomove.R sources it)
# ----- original script follows -----
# Lane smoothsd: the designs the probes and the before/after runs share.
# smoothsd_design(id, seed) returns list(fo, data, args); args are passed
# to frm() beside the formula and the data.
smoothsd_ids <- c("f11", "add4", "pois2", "t2", "hetsig", "f11reml",
                  "f11prof", "byfac", "binom", "gamshape")
smoothsd_design <- function(id, seed) {
  set.seed(seed)
  gs <- function(...) {
    v <- NULL
    utils::capture.output(v <- suppressMessages(
      mgcv::gamSim(..., verbose = FALSE)))
    v
  }
  switch(id,
    f11 = list(fo = bf(y ~ s(x1), sigma ~ s(x2)), data = f11_data(seed),
               args = list()),
    f11reml = list(fo = bf(y ~ s(x1), sigma ~ s(x2)), data = f11_data(seed),
                   args = list(REML = TRUE)),
    f11prof = list(fo = bf(y ~ s(x1), sigma ~ s(x2)), data = f11_data(seed),
                   args = list(control = frmtmb_control(profile = TRUE))),
    add4 = list(fo = bf(y ~ s(x0) + s(x1) + s(x2) + s(x3)),
                data = gs(eg = 1, n = 200), args = list()),
    pois2 = list(fo = bf(y ~ s(x0) + s(x2)),
                 data = gs(eg = 1, n = 200, dist = "poisson", scale = 0.3),
                 args = list(family = poisson())),
    t2 = list(fo = bf(y ~ t2(x, z)), data = gs(eg = 2, n = 200)$data,
              args = list()),
    hetsig = {
      d <- data.frame(x0 = runif(200), x1 = runif(200))
      d$y <- sin(2 * pi * d$x0) + exp(-1 + 0.8 * d$x1) * rnorm(200)
      list(fo = bf(y ~ s(x0), sigma ~ s(x1)), data = d, args = list())
    },
    byfac = {
      d <- gs(eg = 4, n = 200)
      list(fo = bf(y ~ fac + s(x2, by = fac)), data = d, args = list())
    },
    binom = {
      d <- gs(eg = 1, n = 300, dist = "binary", scale = 0.33)
      list(fo = bf(y ~ s(x0) + s(x2)), data = d,
           args = list(family = bernoulli()))
    },
    gamshape = {
      d <- data.frame(x1 = runif(200), x2 = runif(200))
      mu <- exp(1 + sin(2 * pi * d$x1))
      d$y <- rgamma(200, shape = 3, rate = 3 / mu)
      list(fo = bf(y ~ s(x1), shape ~ s(x2)), data = d,
           args = list(family = Gamma(link = "log")))
    },
    stop("unknown design ", id))
}
smoothsd_fit <- function(ds, ...) {
  do.call(frm, c(list(ds$fo, data = ds$data), ds$args, list(...)))
}
