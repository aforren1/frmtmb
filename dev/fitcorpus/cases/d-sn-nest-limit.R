# skew_normal over (1 | ga / gb), nested quadrature: the fit stops at an
# interior local maximum (alpha about 8) where the supremum is the
# half-normal limit, alpha -> +Inf, 4.17e-3 higher, at code 0 and in
# silence.
case <- list(
  id = "d-sn-nest-limit",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.89.0 release (2026-12-11)',",
    "'From lane nestq': MEDIUM, R2 scope 'A skew-normal fit stops quietly",
    "at an interior local maximum when the supremum is the half-normal",
    "limit'. Construction: dev/dstarts-nest.R and dev/nestq-dstarts-nest.R",
    "sim(), data seed 20261212, quadrature = TRUE, the default start;",
    "references dev/nestq-limit.R (log dev/nestq-limit.log), summarized in",
    "dev/nestq-findings.md section 3"),
  mechanism = "shape at its limit",
  family_group = "skew",
  extension = "core",
  re = "nested intercepts (quadrature)",
  method = "ML",
  packages = character(0),
  seed = 20261212L,
  data = function(seed) {
    set.seed(seed)
    ng <- 12; nt <- 8; n <- ng * nt
    d <- data.frame(ga = factor(rep(seq_len(ng), each = nt)),
                    gb = factor(rep(c("i", "ii"), length.out = n)),
                    x = stats::rnorm(n))
    ab <- interaction(d$ga, d$gb, drop = TRUE)
    d$y <- 0.2 + 0.5 * d$x + stats::rnorm(ng, 0, 0.7)[d$ga] +
      stats::rnorm(nlevels(ab), 0, 0.6)[ab] + RTMBdist::rskewnorm2(n, 0, 1, 5)
    d
  },
  fit = function(d, ...) frm(bf(y ~ x + (1 | ga / gb)), data = d,
                             family = skew_normal(), quadrature = TRUE, ...),
  ref = list(
    # No maximum exists. In the limit alpha -> +Inf the skew normal is a
    # shifted half normal and the inner (ga:gb) effect integrates in closed
    # form (a truncated gaussian), the outer (ga) one by integrate()
    # (dev/nestq-limit.R lim_nll(), the review's closed form). Maximized by
    # BFGS, Nelder-Mead and BFGS again, its value is 154.6475739075; the
    # general nested integral (dev/nestq-truev.R) at alpha 1e6 there reads
    # 154.6476839964 (1.1e-4 above, still falling toward the limit). The
    # interior local maximum, where the fits stop, is 154.6517475488 (two
    # routes agree to 2.1e-7), 4.17e-3 above the limit: the supremum is the
    # limit, not attained (dev/nestq-findings.md section 3).
    no_max = TRUE,
    # the supremum on draw 0 (negative log-likelihood); a ulp draw moves it
    # by far less than the gap
    sup = 154.6475739075
  )
)
