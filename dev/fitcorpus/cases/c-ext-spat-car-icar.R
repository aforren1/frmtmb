# Intrinsic CAR field with brms's soft sum-to-zero constraint, gaussian.
case <- list(
  id = "c-ext-spat-car-icar",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.spatial/man/frmtmb-car.Rd example: set.seed(4),",
    "4 x 4 rook lattice, 6 rows per location, car(W, gr = loc, type = 'icar')"),
  mechanism = "none",
  family_group = "spatial",
  extension = "frmtmb.spatial",
  re = "car icar",
  method = "ML",
  packages = "frmtmb.spatial",
  seed = 4L,
  data = function(seed) {
    set.seed(seed)
    grid <- expand.grid(r = 1:4, c = 1:4)
    n <- nrow(grid)
    W <- outer(seq_len(n), seq_len(n), function(i, j) {
      as.numeric(abs(grid$r[i] - grid$r[j]) +
                   abs(grid$c[i] - grid$c[j]) == 1)
    })
    dimnames(W) <- list(paste0("L", 1:n), paste0("L", 1:n))
    d <- data.frame(loc = factor(rep(rownames(W), each = 6),
                                 levels = rownames(W)))
    d$y <- 1 + rnorm(n)[as.integer(d$loc)] + rnorm(nrow(d), 0, 0.5)
    # the adjacency rides with the data so fit() needs nothing else
    attr(d, "W") <- W
    d
  },
  fit = function(d, ...) frm(bf(y ~ car(W, gr = loc, type = "icar")),
                             family = gaussian(), data = d,
                             data2 = list(W = attr(d, "W")), ...),
  ulp = function(d, k) fc_ulp_response(d, k, "y")
  # no independent route: the soft constraint (con_sd 1e-3) is an extra
  # random intercept no other package writes; route B is a second
  # multi-start
)
