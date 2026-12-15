# A ridge c0 + exp(a)^k tilted only by a weak prior on k, refit with
# restarts = 0 from a stop moved along the ridge to k = 80.
case <- list(
  id = "d-nl-ridge-weakprior-s78",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.83.0 release', 'From lane",
    "nlstop2': LOW. The weak-prior ridge stops of 5053 need `restarts = 0`",
    "or a custom optimizer (merged with 'Filed at the 0.81.0 release'",
    "MINOR 'Under a weak prior, two ridge stops just short of the maximum",
    "lose the gradient warning'). Construction: dev/nlstop2-ridgedbg.R",
    "(c5198119), data seed 78, normal(0.5, 1000) on k, the stop moved",
    "along the ridge to k = 80, given as start with restarts = 0 (the",
    "item's construction at another data seed: 'Filed at the 0.89.0 release', 'From the flat fix of the consolidation', LOW 'The natural reading misses the same nonlinear ridge on other data', seeds 78 and 79, review probe7 (b))."),
  mechanism = "nonlinear ridge under a weak prior",
  family_group = "gaussian",
  extension = "core",
  re = "intercept",
  method = "MAP",
  packages = character(0),
  seed = 78L,
  data = function(seed) {
    set.seed(seed)
    dn <- data.frame(g = factor(rep(seq_len(8), each = 10)))
    dn$x <- rnorm(nrow(dn))
    u <- rnorm(8, 0, 0.6)[dn$g]
    dn$y <- 1 + 0.3 * dn$x + exp(0.3 + u)^0.8 + rnorm(nrow(dn), 0, 0.3)
    dn
  },
  fit = function(d, ...) {
    form <- bf(y ~ c0 + exp(a)^k, c0 ~ 1 + x, a ~ 1 + (1 | g), k ~ 1,
               nl = TRUE)
    pr <- set_prior("normal(0.5, 1000)", nlpar = "k")
    # the item's stop: nlminb to the MAP, then moved exactly along the
    # ridge (a, k, theta_1) -> (s a, k / s, theta_1 + log s) to k = 80
    kt <- 80
    opt <- function(par, fn, gr, lower, upper, control) {
      o <- stats::nlminb(par, fn, gr, control = list(iter.max = 1000,
                                                     eval.max = 2000))
      p <- o$par
      ia <- 3L; ik <- 4L; it <- length(p)
      s <- p[ik] / kt
      p[ia] <- p[ia] * s; p[ik] <- kt; p[it] <- p[it] + log(abs(s))
      list(par = p, objective = fn(p), convergence = 0L,
           message = "relative convergence (4)")
    }
    f0 <- suppressWarnings(suppressMessages(frm(form, data = d, prior = pr,
      control = frmtmb_control(optimizer = opt, restarts = 0))))
    est <- f0$estimates[c("beta", "betad", "theta")]
    frm(form, data = d, prior = pr, start = est,
        control = frmtmb_control(restarts = 0), ...)
  },
  ref = list(
    # The default box sits around the fit's stop on the ridge (k 80, a
    # 0.008): there exp(a)^k = exp(a k) overflows at most of the box's
    # corners, and the second multi-start, in a box twice as wide, found
    # no finite start (route B Inf; the first reference run,
    # dev/r2cases-refs-log/shard1.log). The ridge is a k = const, so the
    # box is put where a and k are both of order 1, around the maximum
    # route A reached (a 3.285, k 0.198, theta_1 0.606): a k stays below
    # 4 here and 9 in route B's box
    box = list("beta:a_(Intercept)" = c(0, 4),
               "beta:k_(Intercept)" = c(0, 1),
               "theta:theta_1" = c(-3, 3))
  )
)
