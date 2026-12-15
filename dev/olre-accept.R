# Acceptance of each verdict this lane adds or removes: 20 ulp draws
# (y * (1 + 2e-15 k), k = 0..19) of a fixture drawn from each model, the
# present case and the absent case. One line per fit, then a count per
# case. Arm from OLRE_ARM.
source("dev/olre-hdr.R")
source("dev/olre-lib.R")
K <- as.integer(Sys.getenv("OLRE_K", "20"))

fx_mo <- function() {
  set.seed(1)
  n <- 400
  d <- data.frame(x = rnorm(n), z = sample(1:4, n, TRUE), obs = factor(seq_len(n)))
  d$y <- 1 + d$x + rnorm(n, 0, 0.5) + rnorm(n, 0, c(0.3, 0.5, 0.6, 1.0)[d$z])
  d
}
fx_mo_x <- function() {
  set.seed(2)
  n <- 400
  d <- data.frame(x = rnorm(n), z = sample(1:4, n, TRUE), obs = factor(seq_len(n)))
  lsig <- log(c(0.3, 0.5, 0.6, 1.0))[d$z] + 0.6 * d$x
  d$y <- 1 + d$x + rnorm(n, 0, 0.5) + rnorm(n, 0, exp(lsig))
  d
}
fx_resig <- function() {
  set.seed(301)
  n <- 300
  d <- data.frame(x = rnorm(n), h = factor(sample(seq_len(30), n, TRUE)),
                  obs = factor(seq_len(n)))
  u <- rnorm(30, 0, 0.4)
  d$y <- 1 + d$x + rnorm(n, 0, 0.5) + rnorm(n, 0, 0.6 * exp(u[d$h]))
  d
}
fx_nl <- function() {
  set.seed(4)
  n <- 200
  d <- data.frame(x = rnorm(n), g1 = factor("a"))
  d$y <- 1.7 + rnorm(n, 0, 0.6)
  d$y_slope <- 1 + 0.7 * d$x + rnorm(n, 0, 0.6)
  d
}
cases <- list(
  mo = list(fx = fx_mo, expect = "olre", fo = bf(y ~ x + (1 | obs), sigma ~ mo(z))),
  mo_absent = list(fx = fx_mo_x, expect = "olre",
                   fo = bf(y ~ x + (1 | obs), sigma ~ mo(z) + x)),
  resig = list(fx = fx_resig, expect = "olre",
               fo = bf(y ~ x + (1 | obs), sigma ~ 1 + (1 | h))),
  nl = list(fx = fx_nl, expect = "nlev_1",
            fo = bf(y ~ a + b, a ~ 1, b ~ 0 + (1 | g1), nl = TRUE)),
  nl_absent = list(fx = fx_nl, expect = "nlev_1",
                   fo = bf(y_slope ~ a + b * x, a ~ 1, b ~ 0 + (1 | g1), nl = TRUE)))
sel <- commandArgs(TRUE)
if (length(sel)) cases <- cases[sel]
msg <- c(olre = "gives every observation its own random effect",
         nlev_1 = "has a single level")
for (nm in names(cases)) {
  cs <- cases[[nm]]
  d0 <- cs$fx()
  yv <- all.vars(cs$fo$formula)[1L]
  rec <- NULL
  for (k in seq_len(K) - 1L) {
    d <- d0
    d[[yv]] <- d[[yv]] * (1 + 2e-15 * k)
    r <- olre_run(frm(cs$fo, data = d))
    if (inherits(r$fit, "error")) {
      lev <- "ERROR"; rs <- conditionMessage(r$fit); ll <- NA
    } else {
      lev <- r$fit$cert$level
      rs <- paste(names(r$fit$cert$reasons), collapse = "+")
      ll <- as.numeric(logLik(r$fit))
    }
    hit <- olre_has(r, cs$expect)
    warned <- olre_warned(r, msg[[cs$expect]])
    cat(sprintf("%s k=%2d level=%s reasons=%s verdict=%s warned=%s logLik=%.8f\n",
                nm, k, lev, rs, hit, warned, ll))
    rec <- rbind(rec, data.frame(level = lev, hit = hit, warned = warned))
  }
  cat(sprintf("COUNT %s arm=%s: %s in %d of %d, warned %d of %d; levels %s\n", nm,
              olre_arm, cs$expect, sum(rec$hit), K, sum(rec$warned), K,
              paste(names(table(rec$level)), table(rec$level), sep = ":", collapse = " ")))
}
