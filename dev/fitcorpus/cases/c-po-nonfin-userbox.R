# gaussian yneg ~ z with a beta(2, 2) prior, lb = 0, ub = 1, fitted by a
# caller's own optimizer (nlminb in the box): the open chart is not used,
# so the run can stop on the bound z = 0, where the objective is Inf.
case <- list(
  id = "c-po-nonfin-userbox",
  kind = "CONTROL",
  source = paste(
    "path nonfinite_not_converged (round R2, lane r2cases part 2): its",
    "roxygen and tests/testthat/test-prior-bounds-ends.R ('the guard stays",
    "for a stop that does, a box of a caller's own or a run that leaves",
    "the chart'); constructed here on pbe_data(1) with a caller's nlminb.",
    "The trigger needs nlminb to report code 0 at the Inf objective"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "MAP",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    n <- 120
    d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n),
                    g = factor(rep(seq_len(n / 12), each = 12)))
    d$y <- 1 + d$z * 0.3 + stats::rnorm(n / 12)[d$g] * 0.3 +
      stats::rnorm(n, sd = 0.3)
    d$yneg <- d$y - 0.8 * d$z
    d
  },
  fit = function(d, ...) {
    box_nlminb <- function(par, fn, gr, lower, upper, control) {
      stats::nlminb(par, fn, gr, lower = lower, upper = upper,
                    control = control)
    }
    frm(yneg ~ z, data = d,
        prior = set_prior("beta(2, 2)", class = "b", coef = "z", lb = 0,
                          ub = 1),
        control = frmtmb_control(optimizer = box_nlminb), ...)
  },
  ulp = fc_ulp_col("yneg")
)
