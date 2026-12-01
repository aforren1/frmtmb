# As smoothsd-short-scale.R (mixture without order =), only the mixture
# case kept by the caller. Short review of lane smoothsd, fix round 1: what se_sd_scale() reads for
# each smooth theta, at y * 1 and y * c, and which way the refit's one run
# goes (down when the log sd is at or above log(0.01 * scale), else up).
# A scale on the term's own predictor does not move with y's units for a
# term that is not on y's scale, and moves by c for one that is.
# Lane build. Usage: Rscript <this>
source("dev/reviews/smoothsd-review-common.R")
ns <- asNamespace("frmtmb")
show <- function(lbl, f) {
  if (iserr(f)) { cat(lbl, "ERROR", f$msg, "\n"); return(invisible()) }
  thp <- which(ns$outer_par_map(f)$comp == "theta")
  for (k in ns$smooth_sd_theta(f)) {
    bk <- Filter(function(b) k %in% b$theta_idx, f$frame$re_blocks)[[1]]
    key <- bk$components[[1]]$lp_key
    lp <- f$frame$linpreds[[key]]
    sc <- ns$se_sd_scale(f, k)
    v <- f$opt$par[thp[k]]
    cat(sprintf(paste0("%-30s theta %d key %-14s dpar %-6s link %-8s ",
                       "on_y %-5s scale %10.4g log sd %7.3f run %s\n"),
                lbl, k, key, lp$dpar,
                if (is.list(lp$link)) lp$link$name else format(lp$link),
                ns$se_sd_on_y_scale(f, lp), sc, v,
                if (v >= log(0.01 * sc)) "down" else "up"))
  }
}
set.seed(3)
n <- 300
x <- runif(n)
z <- runif(n)
for (c in c(1, 1000, 0.001)) {
  # gaussian, log link on mu, against the same model as a nonlinear body
  mu <- exp(1 + 0.5 * sin(2 * pi * x))
  y <- (mu + rnorm(n, 0, 0.5)) * c
  d <- data.frame(x, z, y)
  show(sprintf("gauss(log) mu~s(x) c=%g", c),
       tt(frm(bf(y ~ s(x)), data = d, family = gaussian(link = "log"))))
  show(sprintf("nl exp(B), B~s(x) c=%g", c),
       tt(frm(bf(y ~ exp(B), B ~ s(x), nl = TRUE), data = d)))
  show(sprintf("nl A*exp(B*z), B~s(x) c=%g", c),
       tt(frm(bf(y ~ A * exp(B * z), A ~ 1, B ~ s(x), nl = TRUE),
              data = d)))
  # a two-component gaussian mixture, a smooth in each location
  grp <- rbinom(n, 1, 0.5)
  dm <- data.frame(x, y = (ifelse(grp == 1, 3, -3) + sin(2 * pi * x) +
                             rnorm(n, 0, 0.5)) * c)
  show(sprintf("mixture mu1,mu2~s(x) c=%g", c),
       tt(frm(bf(y ~ s(x)) + mixture(gaussian(), gaussian()), data = dm)))
  # a multivariate gaussian: y1 at c, y2 at 1
  dmv <- data.frame(x, y1 = (sin(2 * pi * x) + rnorm(n, 0, 0.5)) * c,
                    y2 = cos(2 * pi * x) + rnorm(n, 0, 0.5))
  show(sprintf("mvbind(y1*c, y2)~s(x) c=%g", c),
       tt(frm(bf(mvbind(y1, y2) ~ s(x)), data = dmv)))
  # sigma smooth (f11) at y * c
  df <- f11_data(5)
  df$y <- df$y * c
  show(sprintf("f11 sigma~s(x2) c=%g", c),
       tt(frm(bf(y ~ s(x1), sigma ~ s(x2)), data = df)))
  # poisson, identity link, counts near 1000 * c^0 (c not applied)
  if (c == 1) {
    dp <- data.frame(x, y = rpois(n, 1000 + 100 * sin(2 * pi * x)))
    show("poisson(identity) mean 1000",
         tt(frm(bf(y ~ s(x)), data = dp, family = poisson(link = "identity"))))
  }
}
