# Lane cox: splines2's default internal knots, which brms's cox() baseline
# takes: equally spaced quantiles of x, and when do they fall back to
# equidistant knots? Rscript dev/cox-probe-splines2.R
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("splines2 ", format(packageVersion("splines2")), " ",
    dirname(find.package("splines2")), "\n", sep = "")
show <- function(lab, x, df = 7, bk = range(x)) {
  w <- character(0)
  m <- withCallingHandlers(
    splines2::mSpline(x, df = df, intercept = TRUE, Boundary.knots = bk),
    warning = function(w2) {
      w <<- c(w, conditionMessage(w2))
      invokeRestart("muffleWarning")
    })
  nint <- df - 4L
  p <- seq(0, 1, length.out = nint + 2L)[-c(1L, nint + 2L)]
  q <- unname(stats::quantile(x[x >= bk[1] & x <= bk[2]], p))
  cat(sprintf("%-28s knots %-40s q7 %-30s %s\n", lab,
              paste(signif(attr(m, "knots"), 6), collapse = " "),
              paste(signif(q, 6), collapse = " "),
              if (length(w)) paste("WARN:", substr(w[1], 1, 60)) else ""))
}
set.seed(1)
x <- stats::rexp(50)
show("distinct", x, bk = c(0, 6))
show("dup quantiles", c(rep(1, 30), 2:21), bk = c(0, 22))
show("quantile on lower bk", c(rep(1, 30), 2:21), df = 5, bk = c(1, 22))
show("quantile on upper bk", c(1:20, rep(22, 30)), df = 5, bk = c(0, 22))
show("x outside bk ignored", c(stats::rexp(50), 100, 200), df = 5,
     bk = c(0, 50))
show("two equal of three", c(rep(1, 20), rep(2, 20), 3:12), df = 7,
     bk = c(0, 13))
show("x at bk ends", c(0, 1:20, 22), df = 6, bk = c(0, 22))
