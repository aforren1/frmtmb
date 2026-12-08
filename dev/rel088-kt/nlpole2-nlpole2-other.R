# Lane nlpole2: the other items of the brief, before and after.
#   past  binomial Vm * xp / (K + xp), logit p = -0.5 xp / (xp - 6), 200
#         rows of U(0.1, 5), 10 trials, seeds 9001 to 9020: the default
#         fit against the best of five fixed starts beyond the band
#   two   a / ((x + b) * (x + c)), y = 1 / ((x - 1)(x - 3)) + N(0, 0.2),
#         400 rows of U(0, 4) without |x - 1| < 0.25 or |x - 3| < 0.25:
#         the default fit against the profile maximum (optim from the
#         truth, a and sigma out)
#   sq    the walls nl_pole_walls() reads for `a / (x + b)^2` with every x
#         above 2e4 (the squared denominator and its base)
# NLPOLE2_ARM=before|after Rscript dev/nlpole2-other.R <sections> <seeds>
args <- commandArgs(trailingOnly = TRUE)
secs <- if (length(args)) strsplit(args[1], ",")[[1]] else c("past")
seeds <- if (length(args) > 1) eval(parse(text = args[2])) else NULL
source("dev/rel088-kt/nlpole2-nlpole2-common.R")
wtext <- function(r) {
  for (w in attr(r, "w")) cat("   WARN", substr(w, 1, 240), "\n")
}
if ("past" %in% secs) {
  fm <- bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
  for (s in seeds %||% 9001:9020) {
    set.seed(s)
    xp <- runif(200, 0.1, 5)
    d <- data.frame(xp = xp, nt = 10L)
    d$y <- rbinom(200, 10, plogis(-0.5 * xp / (-6 + xp)))
    t0 <- proc.time()[["elapsed"]]
    r <- tt(frm(fm, family = binomial(), data = d))
    el <- proc.time()[["elapsed"]] - t0
    ests <- if (iserr(r)) c(NA, NA) else r$estimates$beta
    best <- -Inf
    for (st in list(c(0, -7.5), c(-0.5, -7.5), c(ests[1], -7.5),
                    c(0, -6), c(-1, -10))) {
      if (anyNA(st)) next
      q <- tt(frm(fm, family = binomial(), data = d,
                  start = list(beta = st),
                  control = frmtmb_control(nl_starts = FALSE)))
      best <- max(best, llv(q), na.rm = TRUE)
    }
    cat(sprintf(paste0("PAST seed %d | default ll %.6f code %s Vm %.4g K %.4g ",
                       "warn %s msg %s | best start %.6f | short %.3f | ",
                       "t %.2f\n"), s,
                llv(r), if (iserr(r)) NA else r$opt$convergence, ests[1],
                ests[2], wsum(r), msum(r), best, best - llv(r), el))
  }
}
if ("two" %in% secs) {
  prof2 <- function(x, y, b, c) prof_z(1 / ((x + b) * (x + c)), y)
  for (s in seeds %||% 1:3) {
    set.seed(s)
    x <- runif(400, 0, 4)
    x <- x[abs(x - 1) > 0.25 & abs(x - 3) > 0.25]
    d <- data.frame(x = x, y = 1 / ((x - 1) * (x - 3)) +
                      rnorm(length(x), 0, 0.2))
    o <- optim(c(-1, -3), function(p) -prof2(d$x, d$y, p[1], p[2]),
               control = list(reltol = 1e-14))
    t0 <- proc.time()[["elapsed"]]
    r <- tt(frm(bf(y ~ a / ((x + b) * (x + c)), a + b + c ~ 1, nl = TRUE),
                data = d))
    el <- proc.time()[["elapsed"]] - t0
    cat(sprintf(paste0("TWO seed %d | ll %.6f code %s beta %s | warn %s ",
                       "msg %s | GLOB %.6f at %.4f %.4f | short %.3f | ",
                       "t %.2f\n"), s, llv(r),
                if (iserr(r)) NA else r$opt$convergence,
                if (iserr(r)) "-" else
                  paste(sprintf("%.5g", r$estimates$beta), collapse = " "),
                wsum(r), msum(r), -o$value, o$par[1], o$par[2],
                -o$value - llv(r), el))
    wtext(r)
  }
}
if ("sq" %in% secs) {
  for (x0 in c(1, 1e3, 1e4, 2e4, 5e4, 1e5, 1e7)) {
    set.seed(1)
    x <- x0 + runif(200, 0, 4)
    d <- data.frame(x = x, y = rnorm(200))
    f <- frm(bf(y ~ a / (x + b)^2, a + b ~ 1, nl = TRUE), data = d,
             control = frmtmb_control(nl_starts = FALSE))
    lp <- Filter(function(q) !is.null(q$nl_body), f$frame$linpreds)[[1]]
    dens <- ns$nl_denoms(lp$nl_body)
    tpl <- f$estimates
    tpl$beta[2] <- 0
    wl <- ns$nl_pole_walls(f$frame, lp, tpl, "beta", 2L, dens)
    cat(sprintf("SQ x0 %g | denominators %d | wall sets %d | ranges %s\n",
                x0, length(dens), length(wl),
                paste(vapply(wl, function(z) sprintf("[%.6g, %.6g]", z$lo,
                                                     z$hi), ""),
                      collapse = " ")))
  }
}
cat("DONE\n")
