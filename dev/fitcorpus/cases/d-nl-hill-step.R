# The Hill body on step data from the start (10, 5, 2). The package tape
# is NaN at the maximum (x^h overflows above h 308); the reference is on
# the same likelihood written in log space.
case <- list(
  id = "d-nl-hill-step",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.83.0 release', 'From lane",
    "nlstop2': LOW. The Hill body on step data stops 1.8e-3 short at code 0",
    "in silence. Construction: dev/nlstop2-hilldbg.R (c5198119), n 1000,",
    "seed 1, start (10, 5, 2)."),
  mechanism = "nonlinear body",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    n <- 1000
    d <- data.frame(x = c(runif(n / 2, 0.5, 4.5), runif(n / 2, 5.5, 10)))
    d$y <- 10 * (d$x > 5) + rnorm(n, 0, 0.5)
    d
  },
  fit = function(d, ...) frm(bf(y ~ Emax * x^h / (EC50^h + x^h),
                                Emax + EC50 + h ~ 1, nl = TRUE),
                             data = d, start = list(beta = c(10, 5, 2)), ...),
  ref = list(
    # Withdrawn: an earlier version of this case said no maximum exists
    # (the profile in h fell to x^h's overflow at h 308, and the h-to-Inf
    # limit 757.7469 was taken as the supremum). That was wrong: the lane's
    # profile stopped at the overflow. Written in log space,
    # Emax * plogis(h (log x - log EC50)), the same likelihood has a maximum
    # at h 487.456, objective 757.6098566 (the review's
    # dev/dcorpus-rev-hill2.R: 300 polished starts, 28 reached; the profile
    # reads 757.7522 at h 305, 757.6102 at 500, 757.7405 at 1000). The
    # package's own tape is NaN there (x^h overflows), so the reference is
    # on that log-space likelihood (route A, ref$twin) and route B is frm()
    # on the overflow-free body. The fit (758.3288) is 0.719 short.
    twin = list(
      keys = c("twin:Emax", "twin:log_EC50", "twin:log_h", "twin:log_sigma"),
      start = c(10, log(5), log(100), log(0.5)),
      fn = function(d) {
        x <- d$x
        y <- d$y
        function(v) {
          mu <- v[1] * stats::plogis(exp(v[3]) * (log(x) - v[2]))
          -sum(stats::dnorm(y, mu, exp(v[4]), log = TRUE))
        }
      },
      # the review's start region: h from 50 to 3000 on a log scale
      box = list("twin:Emax" = c(8, 12),
                 "twin:log_EC50" = c(log(4.5), log(5.6)),
                 "twin:log_h" = c(log(50), log(3000)),
                 "twin:log_sigma" = c(log(0.3), log(1))),
      nstart = 80L
    ),
    # frm() on the overflow-free body (lEC50 = log EC50), from five
    # starts along h; the same likelihood, no constant
    indep = function(d) {
      best <- Inf
      for (h in c(100, 300, 500, 1000, 2000)) {
        f2 <- tryCatch(suppressWarnings(suppressMessages(frm(
          bf(y ~ Emax * inv_logit(h * (log(x) - lEC50)),
             Emax + lEC50 + h ~ 1, nl = TRUE), data = d,
          start = list(beta = c(10, log(5.48), h))))),
          error = function(e) NULL)
        if (!is.null(f2) && is.finite(f2$opt$objective)) {
          best <- min(best, f2$opt$objective)
        }
      }
      list(nll = best, how = "frm() on the log-space body, 5 starts in h")
    },
    se_scored = FALSE
  )
)
