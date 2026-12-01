# Re-review of lane cumse, fix round 2: on fits of my own choice, is the
# covariance the same on the lane as on base? Fits ten models, saves
# cov.fixed, vcov(full = TRUE) and vcov() per fit to an rds per arm, with
# whether se_axis_remeasure() changed a Hessian (lane) and the seconds in
# sdr_of(). `cmp` compares the two rds files.
#   Rscript cumse-rr-ident.R <base|lane>   or   Rscript cumse-rr-ident.R cmp
arm <- commandArgs(trailingOnly = TRUE)[1]
dir <- "C:/Users/adf44/source/r/frmtmb-wt-cumse/dev/reviews"
if (arm == "cmp") {
  b <- readRDS(file.path(dir, "cumse-rr-ident-base.rds"))
  l <- readRDS(file.path(dir, "cumse-rr-ident-lane.rds"))
  for (nm in names(b)) {
    rel <- function(x, y) {
      if (is.null(x) || is.null(y) || !all(dim(x) == dim(y))) return(NA)
      ok <- is.finite(x) & is.finite(y)
      if (!identical(is.finite(x), is.finite(y))) return(Inf)
      max(c(0, abs(x[ok] - y[ok]) / pmax(abs(y[ok]), 1e-300)))
    }
    cat(sprintf(paste("%-14s err %-5s | identical cov.fixed %s vcov(full) %s",
                      "vcov %s | max rel %s %s %s | axis changed %s |",
                      "sdr s base %.2f lane %.2f\n"),
                nm, !is.null(b[[nm]]$err) || !is.null(l[[nm]]$err),
                identical(b[[nm]]$cf, l[[nm]]$cf),
                identical(b[[nm]]$vf, l[[nm]]$vf),
                identical(b[[nm]]$v, l[[nm]]$v),
                format(rel(l[[nm]]$cf, b[[nm]]$cf), digits = 3),
                format(rel(l[[nm]]$vf, b[[nm]]$vf), digits = 3),
                format(rel(l[[nm]]$v, b[[nm]]$v), digits = 3),
                format(l[[nm]]$axis), b[[nm]]$t %||% NA, l[[nm]]$t %||% NA))
  }
  quit(save = "no")
}
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib" else
  "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "\n")
axis_hits <- 0L
if (arm == "lane") {
  ns <- asNamespace("frmtmb")
  f0 <- get("se_axis_remeasure", ns)
  hook <- function(fit, H, E) {
    r <- f0(fit, H, E)
    if (!is.null(r)) axis_hits <<- axis_hits + 1L
    r
  }
  environment(hook) <- environment()
  unlockBinding("se_axis_remeasure", ns)
  assign("se_axis_remeasure", hook, envir = ns)
}
set.seed(42)
n <- 400L
ng <- 40L
d <- data.frame(x = stats::rnorm(n), g = factor(rep(seq_len(ng), length.out = n)))
u <- stats::rnorm(ng, 0, 0.6)[d$g]
us <- stats::rnorm(ng, 0, 0.3)[d$g]
d$y <- 1 + 0.5 * d$x + u + stats::rnorm(n, 0, 0.5)
d$y0 <- 1 + 0.5 * d$x + stats::rnorm(n, 0, 0.5)
d$cnt <- stats::rpois(n, exp(0.3 + 0.4 * d$x + u))
d$bin <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.8 * d$x + u + us * d$x))
d$nb <- stats::rnbinom(n, mu = exp(0.5 + 0.3 * d$x + u), size = 2)
d$gam <- stats::rgamma(n, shape = 3, rate = 3 / exp(0.2 + 0.3 * d$x + u))
d$yc <- factor(cut(0.8 * d$x + u + stats::rlogis(n), c(-Inf, -0.5, 0.7, Inf),
                   labels = c("lo", "mid", "hi")), ordered = TRUE)
d$xu <- stats::runif(n, 1, 2)
for (j in 1:5) d[[paste0("p", j)]] <- d$xu^j
d$yp <- sin(3 * d$xu) + u + stats::rnorm(n, 0, 0.3)
d$ys <- 1 + 0.5 * d$x + u + us * d$x + stats::rnorm(n, 0, 0.5)
fits <- list(
  gauss_ml = quote(frm(y ~ x + (1 | g), data = d)),
  gauss_reml = quote(frm(y ~ x + (1 | g), data = d, REML = TRUE)),
  pois = quote(frm(cnt ~ x + (1 | g), data = d, family = poisson())),
  binom_slope = quote(frm(bin ~ x + (1 + x | g), data = d,
                          family = bernoulli())),
  sd0_reml = quote(frm(y0 ~ x + (1 | g), data = d, REML = TRUE)),
  cum_reml = quote(frm(yc ~ x + (1 | g), data = d, family = cumulative(),
                       REML = TRUE)),
  negbin = quote(frm(nb ~ x + (1 | g), data = d, family = negbinomial())),
  gamma_reml = quote(frm(gam ~ x + (1 | g), data = d,
                         family = Gamma(link = "log"), REML = TRUE)),
  poly5_reml = quote(frm(yp ~ p1 + p2 + p3 + p4 + p5 + (1 | g), data = d,
                         REML = TRUE)),
  slope_reml = quote(frm(ys ~ x + (1 + x | g), data = d, REML = TRUE))
)
out <- list()
for (nm in names(fits)) {
  axis_hits <- 0L
  r <- tryCatch({
    t <- system.time({
      fit <- suppressWarnings(suppressMessages(eval(fits[[nm]])))
      s <- suppressWarnings(frmtmb:::sdr_of(fit))
    })[["elapsed"]]

    list(cf = s$cov.fixed,
         vf = suppressWarnings(vcov(fit, full = TRUE)),
         v = suppressWarnings(vcov(fit)), t = t,
         lost = s$se_lost, axis = axis_hits)
  }, error = function(e) list(err = conditionMessage(e)))
  cat(sprintf("%-14s %s lost [%s] axis %s t %s\n", nm,
              if (is.null(r$err)) "ok" else paste("ERROR", r$err),
              paste(names(r$lost), r$lost, collapse = ","),
              format(r$axis), format(r$t)))
  out[[nm]] <- r
}
saveRDS(out, file.path(dir, sprintf("cumse-rr-ident-%s.rds", arm)))
