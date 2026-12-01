# Lane nlpole: what the jump starts cost a fit. One process, the lane's
# build; for each fit, three arms interleaved: "on" (the build), "off"
# (nl_pole_jumps() returns NULL: the hole starts only, as 0.84.0 starts)
# and "ctl" (the build again, a control that must read 1). Each arm's time
# is the minimum of REPS fits; EV counts the objective and gradient
# evaluations of every optimize_obj() run (load-independent). Prints one
# FIT line per fit and a SUM line per design: how many fits started a jump
# gap, and the median and 90th percentile of on/off and ctl/off.
#   Rscript dev/nlpole-cost.R [reps] [seeds]
args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 5L
seeds <- if (length(args) >= 2) eval(parse(text = args[2])) else 1:20
source("dev/nlpole-common.R")
jumps_on <- get("nl_pole_jumps", ns)
jumps_off <- function(wr, yr) NULL
n_ev <- 0
suppressMessages(trace("optimize_obj", exit = quote({
  n_ev <<- n_ev + sum(returnValue()$evals %||% 0)
}), print = FALSE, where = ns))
fired <- FALSE
arm_fit <- function(arm, expr_fun) {
  assignInNamespace("nl_pole_jumps",
                    if (arm == "off") jumps_off else jumps_on, ns)
  best <- Inf
  for (k in seq_len(reps)) {
    n_ev <<- 0
    t0 <- proc.time()[["elapsed"]]
    r <- tt(expr_fun())
    best <- min(best, proc.time()[["elapsed"]] - t0)
  }
  list(t = best, ev = n_ev, ll = llv(r), msg = msum(r))
}
designs <- list(
  mm50 = function(s) {
    set.seed(s); x <- runif(50, 0, 4)
    list(d = data.frame(x = x, y = 2 * x / (0.5 + x) + rnorm(50, 0, 0.2)),
         f = bf(y ~ Vm * x / (K + x), Vm + K ~ 1, nl = TRUE), fam = gaussian())
  },
  mm400 = function(s) {
    set.seed(s); x <- runif(400, 0, 4)
    list(d = data.frame(x = x, y = 2 * x / (0.5 + x) + rnorm(400, 0, 0.2)),
         f = bf(y ~ Vm * x / (K + x), Vm + K ~ 1, nl = TRUE), fam = gaussian())
  },
  hyp_t3 = function(s) {
    set.seed(s); x <- runif(400, 0, 4)
    list(d = data.frame(x = x, y = 1 / (x + 0.5) + 0.2 * rt(400, 3)),
         f = band_form, fam = gaussian())
  },
  hyp_cauchy_student = function(s) {
    set.seed(s); x <- runif(400, 0, 4)
    list(d = data.frame(x = x, y = 1 / (x + 0.5) + 0.2 * rcauchy(400)),
         f = band_form, fam = student())
  },
  poismm200 = function(s) {
    set.seed(s); x <- runif(200, 0, 4)
    list(d = data.frame(x = x, y = rpois(200, 20 * x / (0.5 + x))),
         f = bf(y ~ log(Vm * x / (K + x)), Vm + K ~ 1, nl = TRUE),
         fam = poisson(), pr = c(set_prior("normal(20, 10)", nlpar = "Vm"),
                                    set_prior("normal(0.5, 1)", nlpar = "K")))
  },
  dense_pole = function(s) {
    set.seed(s); x <- runif(400, 0, 4)
    list(d = data.frame(x = x, y = 1 / (x - 2) + rnorm(400, 0, 0.2)),
         f = band_form, fam = gaussian())
  }
)
for (nm in names(designs)) {
  rows <- NULL
  for (s in seeds) {
    g <- designs[[nm]](s)
    fun <- function() frm(g$f, data = g$d, family = g$fam, prior = g$pr)
    jumped <- !is.null({
      fit0 <- suppressWarnings(suppressMessages(
        frm(g$f, data = g$d, family = g$fam, prior = g$pr,
            control = frmtmb_control(nl_starts = FALSE))))
      lp <- Filter(function(q) !is.null(q$nl_body), fit0$frame$linpreds)[[1L]]
      bc <- ns$nl_body_coefs(fit0$frame, lp)
      unlist(lapply(names(bc$coefs), function(p) lapply(bc$coefs[[p]],
        function(at) lapply(ns$nl_pole_walls(fit0$frame, lp, fit0$estimates,
          p, at, ns$nl_denoms(lp$nl_body), ns$nl_pole_response(fit0$frame,
          lp)), function(w) w$jumps))))
    })
    a_on <- arm_fit("on", fun)
    a_off <- arm_fit("off", fun)
    a_ctl <- arm_fit("ctl", fun)
    cat(sprintf(paste0("FIT %s seed %d | jump %s | on t %.3f ev %d ll %.6f ",
                       "%s | off t %.3f ev %d ll %.6f %s | ctl t %.3f ev %d\n"),
                nm, s, jumped, a_on$t, a_on$ev, a_on$ll, a_on$msg, a_off$t,
                a_off$ev, a_off$ll, a_off$msg, a_ctl$t, a_ctl$ev))
    rows <- rbind(rows, c(jumped, a_on$t / a_off$t, a_ctl$t / a_off$t,
                          a_on$ev / a_off$ev, a_on$ll - a_off$ll))
  }
  q <- function(v) sprintf("%.3f / %.3f", median(v), quantile(v, 0.9))
  cat(sprintf(paste0("SUM %s fits %d jump %d | time on/off med/p90 %s ",
                     "ctl/off %s | evals on/off %s | ll changed %d\n"),
              nm, nrow(rows), sum(rows[, 1]), q(rows[, 2]), q(rows[, 3]),
              q(rows[, 4]), sum(abs(rows[, 5]) > 1e-9, na.rm = TRUE)))
}
cat("DONE\n")
