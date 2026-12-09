# A cumulative REML fit of x..x^6 beside (1 + v | g) with v a year: the
# first threshold's row of the outer Hessian, differenced in the block's
# centered coordinates, is not measured again, so its SE is lost "flat" or
# kept wrong, in silence.

# x..x^6 from x, so that an ulp draw of x moves every power with it
cum6_powers <- function(d) {
  for (j in 1:6) d[[paste0("x", j)]] <- d$x^j
  d
}
cum6_form <- yc ~ x1 + x2 + x3 + x4 + x5 + x6 + (1 + v | g)

case <- list(
  id = "d-cum6-centered-se",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release (2026-12-07)',",
    "'From lane seremeas': MEDIUM 'An unresolved row of a centered fit's",
    "outer Hessian keeps a wrong standard error, or loses it, in silence'",
    "(20 ulp draws of x: lost \"flat\" on 11, 0.88 to 1.28 of the SE on the",
    "others, against 4309.3 on the twin v = 3 z). Construction:",
    "dev/reviews/seremeas-guards-g1.R design yr, seed 1, the ulp draw on x",
    "before its powers."),
  mechanism = "SE check machinery; random slope far from 0",
  family_group = "ordinal",
  extension = "core",
  re = "intercept+slope, correlated",
  method = "REML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    n <- 300L
    ng <- 30L
    d <- data.frame(x = stats::runif(n, 1, 2),
                    g = factor(rep(seq_len(ng), length.out = n)))
    z <- stats::rnorm(n)
    u <- stats::rnorm(ng, 0, 0.5)[d$g]
    s <- stats::rnorm(ng, 0, 0.4)[d$g]
    d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u + s * z) + stats::rlogis(n),
                       c(-Inf, -0.5, 0.3, 1.1, Inf),
                       labels = c("a", "b", "c", "d")), ordered = TRUE)
    d$v <- 2000 + 3 * z
    cum6_powers(d)
  },
  fit = function(d, ...) frm(cum6_form, data = d, family = cumulative(),
                             REML = TRUE, ...),
  # the item's draw: x times (1 + 2e-15 k), then its powers
  ulp = function(d, k) {
    if (k == 0) return(d)
    d$x <- d$x * (1 + 2e-15 * k)
    cum6_powers(d)
  },
  ref = list(
    # The same model on v' = (v - m) / s, fitted by frm: v enters only the
    # random block, a linear map of each group's effects, and the Laplace
    # approximation is invariant under it; REML integrates the same
    # coefficients (v is not among them), so the value is equal with no
    # constant. The thresholds and the coefficients are the same
    # parameters in both, so their SEs are compared (4309.3 for the first
    # threshold on the item's twin v = 3 z). No other package fits a
    # cumulative model with REML over the coefficients.
    indep = function(d) {
      d$v <- (d$v - mean(d$v)) / stats::sd(d$v)
      f <- suppressMessages(suppressWarnings(
        frm(cum6_form, data = d, family = cumulative(), REML = TRUE)))
      se <- suppressWarnings(fc_pkg_se(f))
      se <- se[!grepl("^theta:", names(se))]
      list(nll = as.numeric(f$obj$fn(f$opt$par)), se = se,
           how = "frm on the standardized twin")
    }
  )
)
