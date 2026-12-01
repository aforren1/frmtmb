# Lane smoothsd, fix round 1: what the change of se_sd_scale() moves
# beside the refit (sd_up_escape()'s line and grid, and the SE check's
# up-probe). On the lane's build, in one process, each design and seed
# is fitted with the refit off (smooth_sd_refit() returns NULL) and
# se_sd_scale() as on 0.84.0 ("old") and as now ("new"), in alternating
# order. Compared: objective, estimates, sd_escape record, warnings and
# messages (text), the standard errors and the printed diagnose().
# Usage: Rscript dev/smoothsd-scale-probe.R "<ids>" <seeds>
source("dev/smoothsd-common.R")
source("dev/smoothsd-designs.R")
ns <- asNamespace("frmtmb")
a <- commandArgs(TRUE)
ids <- strsplit(a[1], " ")[[1]]
seeds <- eval(parse(text = a[2]))
new_scale <- ns$se_sd_scale
# 0.84.0's body (R/se-check.R at 00c68f48)
old_scale <- function(fit, k) {
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    if (!k %in% bk[["theta_idx"]]) next
    key <- bk[["components"]][[1L]]$lp_key
    lp <- fit$frame[["linpreds"]][[key]]
    rs <- lp[["resp"]]
    dp <- tryCatch(autocor_marg_dpars(fit, rs,
                                      eval_dpars(fit, b = NULL)[[rs]]),
                   error = keep_missing(NULL))
    sg <- dp[["sigma"]]
    if (is.numeric(sg) && length(sg) && all(is.finite(sg))) {
      return(stats::median(sg))
    }
    break
  }
  1
}
environment(old_scale) <- ns
utils::assignInNamespace("smooth_sd_refit", function(...) NULL, "frmtmb")
set_arm <- function(new) {
  utils::assignInNamespace("se_sd_scale", if (new) new_scale else old_scale,
                           "frmtmb")
}
# designs with a group term outside the location predictor
scale_design <- function(id, seed) {
  set.seed(seed)
  n <- 300
  g <- factor(rep(1:30, each = 10))
  x <- stats::runif(n)
  switch(id,
    # a sigma group term whose true sd is 0, and one whose sd is 0.3
    sig0 = list(fo = bf(y ~ x + (1 | g), sigma ~ (1 | g)),
                data = data.frame(x, g, y = x + stats::rnorm(30, 0, .5)[g] +
                                    stats::rnorm(n)), args = list()),
    sig3 = list(fo = bf(y ~ x + (1 | g), sigma ~ (1 | g)),
                data = data.frame(x, g, y = x + stats::rnorm(30, 0, .5)[g] +
                                    exp(stats::rnorm(30, 0, .3))[g] *
                                    stats::rnorm(n)), args = list()),
    # the same at y * 100, where the old scale is 100 times larger
    sig0y100 = {
      d <- data.frame(x, g, y = 100 * (x + stats::rnorm(30, 0, .5)[g] +
                                         stats::rnorm(n)))
      list(fo = bf(y ~ x + (1 | g), sigma ~ (1 | g)), data = d,
           args = list())
    },
    # a log-link location with a residual sd: the group sd is on the log
    loglink = list(fo = bf(y ~ x + (1 | g)),
                   data = data.frame(x, g, y = exp(1 + x +
                                       stats::rnorm(30, 0, .2)[g]) +
                                       stats::rnorm(n, 0, .5)),
                   args = list(family = gaussian(link = "log"))),
    # a two-component gaussian mixture with a group term in each
    # location whose true sd is 0 (fix round 2: sigma<k> for mu<k>),
    # at y * 1 and y * 100, and with a smooth in each location
    mixre0 = {
      cmp <- stats::rbinom(n, 1, 0.5)
      list(fo = bf(y ~ x + (1 | g)) + mixture(gaussian(), gaussian()),
           data = data.frame(x, g, y = ifelse(cmp == 1, 3, -3) + x +
                               stats::rnorm(n, 0, .5)), args = list())
    },
    mixre0y100 = {
      cmp <- stats::rbinom(n, 1, 0.5)
      list(fo = bf(y ~ x + (1 | g)) + mixture(gaussian(), gaussian()),
           data = data.frame(x, g, y = 100 * (ifelse(cmp == 1, 3, -3) + x +
                                              stats::rnorm(n, 0, .5))),
           args = list())
    },
    mixsm = {
      cmp <- stats::rbinom(n, 1, 0.5)
      list(fo = bf(y ~ s(x)) + mixture(gaussian(), gaussian()),
           data = data.frame(x, y = ifelse(cmp == 1, 3, -3) +
                               sin(2 * pi * x) + stats::rnorm(n, 0, .5)),
           args = list())
    },
    smoothsd_design(id, seed))
}
cmp <- function(f0, f1) {
  identical(f0$opt$par, f1$opt$par) &&
    identical(f0$opt$objective, f1$opt$objective) &&
    identical(attr(f0, "w"), attr(f1, "w")) &&
    identical(attr(f0, "m"), attr(f1, "m"))
}
run <- function(ds, new) {
  set_arm(new)
  f <- tt(do.call(frm, c(list(ds$fo, data = ds$data), ds$args)))
  se <- if (iserr(f)) NULL else tryCatch(suppressWarnings(
    sqrt(diag(vcov(f)))), error = function(e) conditionMessage(e))
  dg <- if (iserr(f)) NULL else tryCatch(suppressWarnings(
    utils::capture.output(print(diagnose(f)))),
    error = function(e) conditionMessage(e))
  list(f = f, se = c(se, dg))
}
for (id in ids) for (seed in seeds) {
  ds <- scale_design(id, seed)
  if (seed %% 2) {
    r0 <- run(ds, FALSE); r1 <- run(ds, TRUE)
  } else {
    r1 <- run(ds, TRUE); r0 <- run(ds, FALSE)
  }
  f0 <- r0$f; f1 <- r1$f
  if (iserr(f0) || iserr(f1)) {
    cat(sprintf("%s seed %d ERROR old %s new %s\n", id, seed,
                if (iserr(f0)) f0$msg else "-",
                if (iserr(f1)) f1$msg else "-"))
    next
  }
  same <- cmp(f0, f1) && identical(r0$se, r1$se)
  esc <- function(f) {
    e <- f$opt$sd_escape
    if (is.null(e)) "-" else format(e[["gain"]], digits = 4)
  }
  cat(sprintf(paste0("%s seed %d old %.6f new %.6f diff %.3g esc %s/%s ",
                     "warn %s/%s msg %d/%d identical %s\n"), id, seed,
              llv(f0), llv(f1), llv(f1) - llv(f0), esc(f0), esc(f1),
              wsum(f0), wsum(f1), length(attr(f0, "m")),
              length(attr(f1, "m")), same))
  if (!same) {
    w0 <- attr(f0, "w"); w1 <- attr(f1, "w")
    for (w in setdiff(w0, w1)) cat("   old only:", substr(w, 1, 200), "\n")
    for (w in setdiff(w1, w0)) cat("   new only:", substr(w, 1, 200), "\n")
  }
}
