# Proper CAR field (escar) on poisson counts with a covariate (Laplace).
case <- list(
  id = "c-ext-spat-car-pois",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.spatial/vignettes/spatial.Rmd first chunk's lattice",
    "and field (set.seed(4), 5 x 5, 8 rows per location), varied: a poisson",
    "response log mu = 0.5 + 0.4 x + phi, car(W, gr = loc, type = 'escar')"),
  mechanism = "none",
  family_group = "count",
  extension = "frmtmb.spatial",
  re = "car escar",
  method = "ML",
  packages = "frmtmb.spatial",
  seed = 4L,
  data = function(seed) {
    set.seed(seed)
    grid <- expand.grid(r = 1:5, c = 1:5)
    nloc <- nrow(grid)
    W <- matrix(0, nloc, nloc)
    for (i in seq_len(nloc)) for (j in seq_len(nloc)) {
      if (abs(grid$r[i] - grid$r[j]) + abs(grid$c[i] - grid$c[j]) == 1) {
        W[i, j] <- 1
      }
    }
    dimnames(W) <- list(paste0("L", 1:nloc), paste0("L", 1:nloc))
    phi <- 0.7 * as.numeric(scale(grid$r + grid$c)) + 0.7 * rnorm(nloc)
    d <- data.frame(loc = factor(rep(rownames(W), each = 8),
                                 levels = rownames(W)))
    d$x <- rnorm(nrow(d))
    d$y <- rpois(nrow(d), exp(0.5 + 0.4 * d$x + 0.6 * phi[as.integer(d$loc)]))
    attr(d, "W") <- W
    d
  },
  fit = function(d, ...) frm(bf(y ~ x + car(W, gr = loc, type = "escar")),
                             family = poisson(), data = d,
                             data2 = list(W = attr(d, "W")), ...),
  # a count response: the covariate carries the ulp
  ulp = fc_ulp_col("x")
  # no independent route: no installed package fits a proper CAR under
  # Laplace with frmtmb's parameterization; route B is a second
  # multi-start
)
