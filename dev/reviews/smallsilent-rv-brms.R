# Reviewer of lane smallsilent, item 6254: brms 2.23.0's
# conditional_effects() band at an OBSERVED level against frmtmb's Wald
# and boot bands (lane build), on designs of smallsilent-rv-cover.R
# (data seed 1 unless given).
#   Rscript smallsilent-rv-brms.R <design> [data seed]
a <- commandArgs(TRUE)
des <- a[1]
r <- if (length(a) > 1) as.integer(a[2]) else 1L
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
.libPaths(c("C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(brms); library(frmtmb)})
options(mc.cores = 1)
cat("brms", as.character(packageVersion("brms")), "frmtmb lib",
    dirname(find.package("frmtmb")), "design", des, "seed", r, "\n")
# the generators of smallsilent-rv-cover.R
set.seed(r)
if (des == "slope") {
  ng <- 20; m <- 6
  d <- data.frame(x = rnorm(ng * m), g = factor(rep(1:ng, each = m)))
  b0 <- rnorm(ng, 0, 1); b1 <- rnorm(ng, 0, 0.5)
  d$y <- 1 + 0.5 * d$x + b0[d$g] + b1[d$g] * d$x + rnorm(ng * m)
  fo <- y ~ x + (1 + x | g); fam_b <- gaussian(); fam_f <- gaussian()
  ic <- list(x = c(-2, 0, 2)); cond <- data.frame(g = "5"); ref <- NULL
} else if (des == "pois") {
  ng <- 20; m <- 5
  d <- data.frame(x = rnorm(ng * m), g = factor(rep(1:ng, each = m)))
  b <- rnorm(ng, 0, 0.6)
  d$y <- rpois(ng * m, exp(0.3 + 0.5 * d$x + b[d$g]))
  fo <- y ~ x + (1 | g); fam_b <- poisson(); fam_f <- poisson()
  ic <- list(x = c(-1, 0, 1)); cond <- data.frame(g = "5"); ref <- NULL
} else if (des %in% c("crossed", "partial")) {
  d <- expand.grid(g = factor(1:15), h = factor(1:10))
  d$x <- rnorm(nrow(d))
  bg <- rnorm(15, 0, 0.8); bh <- rnorm(10, 0, 0.8)
  d$y <- 1 + 0.5 * d$x + bg[d$g] + bh[d$h] + rnorm(nrow(d), 0, 1.5)
  fo <- y ~ x + (1 | g) + (1 | h); fam_b <- gaussian(); fam_f <- gaussian()
  ic <- list(x = c(-1, 0, 1))
  if (des == "crossed") {
    cond <- data.frame(g = "5", h = "3"); ref <- NULL
  } else {
    cond <- data.frame(g = "5"); ref <- ~ (1 | g)
  }
} else if (des == "mixed") {
  # the lane's 30 x 2 design, one observed and one new level in one call
  set.seed(100)
  d <- data.frame(x = rnorm(60), g = factor(rep(1:30, each = 2)))
  d$y <- 1 + 0.5 * d$x + rnorm(30)[d$g] + rnorm(60, sd = 2)
  fo <- y ~ x + (1 | g); fam_b <- gaussian(); fam_f <- gaussian()
  ic <- list(x = c(-1, 0, 1))
  cond <- data.frame(g = c("10", "new"))
  rownames(cond) <- c("obs10", "new")
  ref <- NULL
} else stop("design")
fit <- brm(fo, data = d, family = fam_b, chains = 4, iter = 3000,
           warmup = 1000, seed = 1, refresh = 0, silent = 2)
print(summary(fit))
ceb <- conditional_effects(fit, "x", re_formula = ref, int_conditions = ic,
                           conditions = cond)[[1]]
ff <- frm(bf(fo), family = fam_f, data = d)
cew <- conditional_effects(ff, "x", re_formula = ref, int_conditions = ic,
                           conditions = cond)[[1]]
ceo <- suppressMessages(conditional_effects(
  ff, "x", re_formula = ref, int_conditions = ic, conditions = cond,
  band = "boot", boot = 400, seed = 2))[[1]]
w <- function(e) e$upper__ - e$lower__
f3 <- function(v) paste(sprintf("%.3f", v), collapse = " ")
cat("ROWS", paste(ceb$cond__, ceb$x), "\n")
cat("BRMS est", f3(ceb$estimate__), "width", f3(w(ceb)), "\n")
cat("WALD est", f3(cew$estimate__), "width", f3(w(cew)), "\n")
cat("BOOT est", f3(ceo$estimate__), "width", f3(w(ceo)),
    "lower", f3(ceo$lower__), "upper", f3(ceo$upper__), "\n")
cat("RATIO brms/wald", f3(w(ceb) / w(cew)), "\n")
cat("RATIO boot/wald", f3(w(ceo) / w(cew)), "\n")
cat("RATIO boot/brms", f3(w(ceo) / w(ceb)), "\n")
cat("done\n")
