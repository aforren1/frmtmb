# Reviewer of lane smallsilent, item 6254: coverage of the realized
# conditional mean at an OBSERVED level by the Wald band and the boot
# band, on designs beyond the lane's 30 x 2.
#   Rscript smallsilent-rv-cover.R <lane|base> <design> [nrep] [nboot]
# Data seed r = 1..nrep, boot seed r.
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lane") "C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
des <- a[2]
nrep <- if (length(a) > 2) as.integer(a[3]) else 100L
nb <- if (length(a) > 3) as.integer(a[4]) else 100L
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "design", des, "nrep", nrep,
    "nboot", nb, "\n")
mk <- function(r) {
  set.seed(r)
  if (des == "many") {
    ng <- 15; m <- 8
    d <- data.frame(x = rnorm(ng * m), g = factor(rep(1:ng, each = m)))
    b <- rnorm(ng, 0, 0.7)
    d$y <- 1 + 0.5 * d$x + b[d$g] + rnorm(ng * m)
    list(d = d, f = bf(y ~ x + (1 | g)), fam = gaussian(),
         ic = list(x = c(-1, 0, 1)), cond = data.frame(g = "5"),
         truth = 1 + 0.5 * c(-1, 0, 1) + b[5], ref = NULL, eff = "x")
  } else if (des == "slope") {
    ng <- 20; m <- 6
    d <- data.frame(x = rnorm(ng * m), g = factor(rep(1:ng, each = m)))
    b0 <- rnorm(ng, 0, 1); b1 <- rnorm(ng, 0, 0.5)
    d$y <- 1 + 0.5 * d$x + b0[d$g] + b1[d$g] * d$x + rnorm(ng * m)
    xs <- c(-2, 0, 2)
    list(d = d, f = bf(y ~ x + (1 + x | g)), fam = gaussian(),
         ic = list(x = xs), cond = data.frame(g = "5"),
         truth = 1 + 0.5 * xs + b0[5] + b1[5] * xs, ref = NULL, eff = "x")
  } else if (des == "pois") {
    ng <- 20; m <- 5
    d <- data.frame(x = rnorm(ng * m), g = factor(rep(1:ng, each = m)))
    b <- rnorm(ng, 0, 0.6)
    d$y <- rpois(ng * m, exp(0.3 + 0.5 * d$x + b[d$g]))
    xs <- c(-1, 0, 1)
    list(d = d, f = bf(y ~ x + (1 | g)), fam = poisson(),
         ic = list(x = xs), cond = data.frame(g = "5"),
         truth = exp(0.3 + 0.5 * xs + b[5]), ref = NULL, eff = "x")
  } else if (des %in% c("crossed", "partial")) {
    d <- expand.grid(g = factor(1:15), h = factor(1:10))
    d$x <- rnorm(nrow(d))
    bg <- rnorm(15, 0, 0.8); bh <- rnorm(10, 0, 0.8)
    d$y <- 1 + 0.5 * d$x + bg[d$g] + bh[d$h] + rnorm(nrow(d), 0, 1.5)
    xs <- c(-1, 0, 1)
    if (des == "crossed") {
      list(d = d, f = bf(y ~ x + (1 | g) + (1 | h)), fam = gaussian(),
           ic = list(x = xs), cond = data.frame(g = "5", h = "3"),
           truth = 1 + 0.5 * xs + bg[5] + bh[3], ref = NULL, eff = "x")
    } else {
      list(d = d, f = bf(y ~ x + (1 | g) + (1 | h)), fam = gaussian(),
           ic = list(x = xs), cond = data.frame(g = "5"),
           truth = 1 + 0.5 * xs + bg[5], ref = ~ (1 | g), eff = "x")
    }
  } else if (des == "rr") {
    ng <- 20
    d <- expand.grid(rep = 1:2, trait = factor(c("a", "b", "c")),
                     g = factor(1:ng))
    lam <- c(1, 0.8, -0.6)
    u <- rnorm(ng)
    mu <- c(1, 2, 0)
    d$y <- mu[d$trait] + lam[d$trait] * u[d$g] + rnorm(nrow(d), 0, 0.7)
    list(d = d, f = bf(y ~ 0 + trait + rr(0 + trait | g, d = 1)),
         fam = gaussian(), ic = NULL, cond = data.frame(g = "5"),
         truth = mu + lam * u[5], ref = NULL, eff = "trait")
  } else stop("design")
}
cov_w <- cov_b <- matrix(NA, nrep, 3)
rw <- rb <- cen <- matrix(NA_real_, nrep, 3)
nfail <- 0L
t0 <- proc.time()[["elapsed"]]
wmsg <- character(0)
for (r in seq_len(nrep)) {
  s <- mk(r)
  f <- tryCatch(suppressMessages(withCallingHandlers(
    frm(s$f, family = s$fam, data = s$d),
    warning = function(w) {
      wmsg <<- c(wmsg, conditionMessage(w)); invokeRestart("muffleWarning")
    })), error = function(e) NULL)
  if (is.null(f)) { nfail <- nfail + 1L; next }
  ce <- function(...) {
    args <- list(f, s$eff, re_formula = s$ref, conditions = s$cond, ...)
    if (!is.null(s$ic)) args$int_conditions <- s$ic
    tryCatch(suppressMessages(withCallingHandlers(
      do.call(conditional_effects, args),
      warning = function(w) {
        wmsg <<- c(wmsg, conditionMessage(w)); invokeRestart("muffleWarning")
      }))[[1]], error = function(e) {
        cat("ERR rep", r, conditionMessage(e), "\n"); NULL
      })
  }
  cw <- ce()
  cb <- ce(band = "boot", boot = nb, seed = r)
  tr <- s$truth
  if (!is.null(cw)) {
    cov_w[r, ] <- cw$lower__ <= tr & tr <= cw$upper__
    rw[r, ] <- cw$upper__ - cw$lower__
  }
  if (!is.null(cb)) {
    cov_b[r, ] <- cb$lower__ <= tr & tr <= cb$upper__
    rb[r, ] <- cb$upper__ - cb$lower__
    # where the band's midpoint sits against the estimate, in band widths
    cen[r, ] <- ((cb$lower__ + cb$upper__) / 2 - cw$estimate__) /
      (cb$upper__ - cb$lower__)
  }
}
el <- proc.time()[["elapsed"]] - t0
f3 <- function(v) paste(sprintf("%.3f", v), collapse = " ")
n_ok <- function(m) sum(!is.na(m[, 1]))
cat(sprintf("WALD %s reps %d covered %s; mean width %s\n", des, n_ok(cov_w),
            paste(colSums(cov_w, na.rm = TRUE), collapse = " "),
            f3(colMeans(rw, na.rm = TRUE))))
cat(sprintf("BOOT %s reps %d covered %s; mean width %s\n", des, n_ok(cov_b),
            paste(colSums(cov_b, na.rm = TRUE), collapse = " "),
            f3(colMeans(rb, na.rm = TRUE))))
cat(sprintf("RATIO %s boot/wald width median %s min %s max %s\n", des,
            f3(apply(rb / rw, 2, median, na.rm = TRUE)),
            f3(apply(rb / rw, 2, min, na.rm = TRUE)),
            f3(apply(rb / rw, 2, max, na.rm = TRUE))))
cat(sprintf("CENTER %s (mid - est)/width mean %s max abs %s\n", des,
            f3(colMeans(cen, na.rm = TRUE)),
            f3(apply(abs(cen), 2, max, na.rm = TRUE))))
cat("fit failures", nfail, "warnings", length(wmsg), "\n")
if (length(wmsg)) print(head(table(substr(wmsg, 1, 100)), 10))
cat(sprintf("elapsed %.0fs\n", el))
cat("done\n")
