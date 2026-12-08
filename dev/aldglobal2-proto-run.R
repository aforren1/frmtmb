# Lane aldglobal2, item 1: run the prototype search of
# dev/aldglobal2-qsearch.R on design E (y ~ x, quantile ~ z) and compare
# with the fit and a 27-start multi-start reference.
#   Rscript dev/aldglobal2-proto-run.R <base|lane> <seeds> [ms 0|1] [n]
a <- commandArgs(TRUE)
lib_arg <- a[1]
seeds <- eval(parse(text = a[2]))
do_ms <- length(a) >= 3 && a[3] == "1"
nrow_ <- if (length(a) >= 4) as.integer(a[4]) else 200L
Aarg <- if (length(a) >= 5) as.numeric(a[5]) else 8
source("dev/aldglobal2-common.R")
source("dev/aldglobal2-qsearch.R")

for (s in seeds) {
  d <- make_E(s, nrow_)
  r <- cap(frm(bf(y ~ x, quantile ~ z), family = asym_laplace(), data = d))
  f <- r$v
  if (inherits(f, "error")) { cat("ERR", s, conditionMessage(f), "\n"); next }
  ll <- as.numeric(logLik(f))
  dp <- ns$eval_dpars(f, b = NULL)$y
  q <- as.numeric(dp$quantile)
  eta <- qlogis(q)
  X <- cbind(1, d$x)
  lam <- (d$z - min(d$z)) / diff(range(d$z))
  a0 <- eta[which.min(d$z)]; b0 <- eta[which.max(d$z)]
  bl <- unname(f$opt$par[1:2])
  st <- qs_state(X, d$y, rep(1, nrow(d)), lam, bl)
  pf <- qs_prof(st, a0, b0)
  t0 <- proc.time()[["elapsed"]]
  sr <- tryCatch(qs_search(st, a0, b0, A = Aarg), error = function(e) {
    list(proved = FALSE, why = conditionMessage(e))
  })
  ts <- proc.time()[["elapsed"]] - t0
  ms <- NA_real_
  if (do_ms) {
    ms <- -Inf
    for (q0 in c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)) {
      for (sl in c(-1, 0, 1)) {
        am <- tryCatch(alt_max(d$y, X, cbind(rep(1, nrow(d))), cbind(1, d$z),
                               0, c(qlogis(q0), sl)), error = function(e) NULL)
        if (!is.null(am) && is.finite(am$ll) && am$ll > ms) ms <- am$ll
      }
    }
  }
  bv <- sr$best$value %||% NA_real_
  if (!isTRUE(sr$proved) && length(sr$open)) {
    ks <- vapply(sr$open, `[[`, "", "kind")
    cat("  open by kind:", paste(names(table(ks)), table(ks), collapse = " "),
        "\n")
    ubs <- vapply(sr$open, `[[`, 0, "ub")
    for (o in sr$open[order(-ubs)][1:min(8, length(ubs))]) {
      cat(sprintf("  %-6s ub-best %.3e depth %d V %s G %s\n", o$kind,
                  o$ub - bv, o$depth,
                  paste(sprintf("(%.3g,%.3g)", o$V[, 1], o$V[, 2]),
                        collapse = ""),
                  paste(vapply(o$G, function(g) sprintf("(%.3g,%.3g)", g[1],
                                                        g[2]), ""),
                        collapse = "")))
    }
  }
  cat(sprintf(paste0("E %3d fit %.8f prof %.8f search %.8f gain %.3e lpfail %d kinds %s lps %s ",
                     "proved %-5s %s evals %d regions %d time %.2f ms %.8f ",
                     "ms-search %.3e at (a %.3f, b %.3f)\n"),
              s, ll, pf$value, bv, bv - ll, st$lpfail %||% 0L,
              paste(names(sr$bykind), unlist(sr$bykind), collapse = ","),
              paste(names(sr$lpkind), unlist(sr$lpkind), collapse = ","), sr$proved, sr$why %||% "",
              sr$evals %||% NA_integer_, sr$nproc %||% NA_integer_, ts, ms,
              ms - bv, sr$best$a %||% NA, sr$best$b %||% NA))
}
cat("DONE\n")
