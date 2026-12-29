# gen_extreme_value(link_xi = "identity") with a true maximum at xi =
# -0.999092, inside the 1e-3 band of the edge at -1.
case <- list(
  id = "c-gev-near-edge",
  kind = "CONTROL",
  source = paste(
    "path gev_xi_slope (pruning round): the one interior maximum in the band of",
    "720 fits (dev/famuni-findings.md, R2XIEDGE; xi0 -0.99, n 1000, seed 39).",
    "Without the path the fit is told that the edge stopped it"),
  mechanism = "none",
  family_group = "extreme",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 1030138L,
  data = function(seed) {
    set.seed(seed)
    data.frame(y = (stats::rexp(1000)^0.99 - 1) / -0.99)
  },
  fit = function(d, ...) frm(
    y ~ 1, family = gen_extreme_value(link_xi = "identity"), data = d, ...),
  ref = list(
    # value only: below xi = -0.5 the maximum is not regular, so a Hessian is no
    # standard error (Smith, 1985)
    se_scored = FALSE
  )
)
