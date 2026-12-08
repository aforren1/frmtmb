# Lane seremeas: the year design (dev/seremeas-dbg-yr.R) at draws k, with
# se_axis_measure() traced: rows asked, rows measured, the SE agreement.
#   Rscript dev/seremeas-dbg-yr2.R <ks>
ks <- eval(parse(text = commandArgs(trailingOnly = TRUE)[1]))
.libPaths(c("C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
trace("se_axis_measure", where = ns, print = FALSE, exit = quote({
  cat("  MEASURE ask", if (exists("ask", inherits = FALSE)) ask,
      "| done", if (exists("done", inherits = FALSE)) done,
      "| se ratio", if (exists("s1", inherits = FALSE) && !is.null(s1) && !is.null(s2)) format(max(abs(s1 / s2 - 1)), digits = 3) else "NA",
      "| d", format(diag(H), digits = 3), "\n")
}))
trace("se_axis_coords", where = ns, print = FALSE, exit = quote({
  cat("  COORDS", if (is.null(returnValue())) "natural" else if (isTRUE(h$centered)) "centered tape" else "U route", "\n")
}))
for (k in ks) {
  set.seed(1)
  n <- 300L; ng <- 30L
  d <- data.frame(x = stats::runif(n, 1, 2), g = factor(rep(seq_len(ng), length.out = n)))
  z <- stats::rnorm(n)
  u <- stats::rnorm(ng, 0, 0.5)[d$g]
  s <- stats::rnorm(ng, 0, 0.4)[d$g]
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u + s * z) + stats::rlogis(n),
                     c(-Inf, -0.5, 0.3, 1.1, Inf), labels = c("a", "b", "c", "d")),
                 ordered = TRUE)
  d$v <- 2000 + 3 * z
  d$x <- d$x * (1 + 2e-15 * k)
  for (j in 1:6) d[[paste0("x", j)]] <- d$x^j
  fo <- stats::as.formula(paste("yc ~", paste(paste0("x", 1:6), collapse = " + "), "+ (1 + v | g)"))
  cat("== k", k, "\n")
  fit <- suppressWarnings(suppressMessages(frm(fo, data = d, family = cumulative(), REML = TRUE)))
  sdr <- frmtmb:::sdr_of(fit)
  cat("  se", format(sqrt(diag(sdr$cov.fixed)), digits = 6), " lost", names(sdr$se_lost), "\n")
}
