# Lane slopecenter: the new tests' assertions over roundings. Each case
# of tests/testthat/test-slope-center.R at y * (1 + 2e-15 k), k = 0..20
# (x for poisson counts): shortfall against the centered twin fitted on
# the same draw, warnings, and for the year cases the SE checks.
# Usage: Rscript dev/slopecenter-ulp.R <lib> [label]
#   lib: a library to put first, or "none" for rellib-r23 alone
a <- commandArgs(TRUE)
lib <- a[1]
.libPaths(c(if (lib != "none") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("label", if (length(a) > 1) a[2] else "", "lib:",
    dirname(find.package("frmtmb")), "BLAS:", extSoftVersion()[["BLAS"]],
    "\n")
src <- readLines("tests/testthat/test-slope-center.R")
# the data generators of the test file
eval(parse(text = src[seq_len(grep("^conditions_of", src) - 1L)]))
cond <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, substr(conditionMessage(x), 1, 70))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
rel <- function(a, b) max(abs(a - b) / abs(b))
cases <- list(
  list("two_slopes", 2, y ~ 1 + (1 + x1 + x2 | g), "gaussian"),
  list("nested", 3, y ~ 1 + (1 + x | g1 / g2), "gaussian"),
  list("grby", 2, y ~ 1 + cs(1 + x | g), "gaussian"),
  list("grby", 7, y ~ 1 + (1 + x | gr(g, by = h)), "gaussian"),
  list("fac", 9, y ~ trt + x + (1 + trt + x | g), "gaussian"),
  list("fac", 2, y ~ trt + x + (1 + trt + x | g), "gaussian"),
  list("year", c(2, 3), y ~ 1 + (1 + x | g), "gaussian"),
  list("year", c(3, 1), y ~ 1 + (1 + x | g), "gaussian"),
  list("year", c(2, 3), y ~ x + (1 + x | g), "gaussian"),
  list("year", c(2, 3), y ~ 1 + (1 + x | g), "poisson"),
  list("quad", c(7, 3), y ~ x + I(x^2) + (1 + x | g), "gaussian"),
  list("quad", c(8, 3), y ~ x + I(x^2) + (1 + x | g), "gaussian"),
  list("quad", c(9, 3), y ~ x + I(x^2) + (1 + x | g), "gaussian"))
wt_all <- character(0)
for (cs in cases) {
  n_ok <- c(max = 0, nowarn = 0, se = 0)
  for (k in 0:20) {
    d <- if (cs[[1]] %in% c("year", "quad")) {
      year_data(cs[[2]][1], cs[[2]][2], cs[[4]])
    } else {
      slopecenter_data(cs[[1]], cs[[2]])
    }
    if (cs[[4]] == "poisson") d$x <- d$x * (1 + 2e-15 * k) else
      d$y <- d$y * (1 + 2e-15 * k)
    dz <- d
    on <- if (cs[[1]] == "fac") d$trt == 1 else rep(TRUE, nrow(d))
    for (v in intersect(c("x", "x1", "x2"), names(d))) {
      dz[[v]][on] <- (d[[v]][on] - mean(d[[v]][on])) / stats::sd(d[[v]][on])
    }
    fam <- if (cs[[4]] == "gaussian") gaussian() else poisson()
    fd <- cond(frm(cs[[3]], data = d, family = fam))
    fz <- cond(frm(cs[[3]], data = dz, family = fam))
    lz <- as.numeric(logLik(fz$v))
    n_ok["max"] <- n_ok["max"] +
      (lz - as.numeric(logLik(fd$v)) < 1e-8 * abs(lz))
    n_ok["nowarn"] <- n_ok["nowarn"] + !length(fd$w)
    wt_all <- c(wt_all, fd$w)
    if (cs[[1]] == "quad") {
      n_ok["se"] <- n_ok["se"] +
        (rel(fitted(fd$v)[, "Est.Error"], fitted(fz$v)[, "Est.Error"]) < 1e-3)
    }
    if (cs[[1]] == "year") {
      ok <- rel(fitted(fd$v)[, "Est.Error"], fitted(fz$v)[, "Est.Error"]) <
        1e-3
      if (!"x" %in% rownames(fixef(fd$v))) {
        ok <- ok && rel(fixef(fd$v)["Intercept", "Est.Error"],
                        fixef(fz$v)["Intercept", "Est.Error"]) < 1e-3
      }
      vd <- suppressWarnings(VarCorr(fd$v))$g
      ok <- ok && all(is.finite(c(vd$sd[, "Est.Error"],
                                  vd$cor[1, "Est.Error", 2])))
      n_ok["se"] <- n_ok["se"] + ok
    }
  }
  cat(sprintf("%-10s %-6s %-36s %-8s : at max %2d, no warning %2d, SE %2d of 21\n",
              cs[[1]], paste(cs[[2]], collapse = "/"), deparse(cs[[3]]),
              cs[[4]], n_ok["max"], n_ok["nowarn"], n_ok["se"]))
}
cat("warning heads:\n")
print(table(wt_all))
cat("DONE\n")
