# Lane gpby (round of 2026-12-03), item 2: would descending from the best
# cell of each of the top `m` length-scale steps of the joint sweep (not
# the best cell alone) reach the maxima of the three step-curve rows the
# fix leaves short? The lane build's gp_marginal_joint() is replaced in
# the namespace by a variant with argument m; m = 1 is the build's rule.
#   Rscript dev/gpby-r87-jointk.R <rows: class:curve:n:seed,...> <m,...>
args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-gpby-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb at", find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
real <- ns$gp_marginal_joint
variant <- function(m) {
  f <- function(s, gpi, phis, prs, scales, lrs) {
    if (length(gpi) < 2L) return(list())
    frame <- s$frame
    blocks <- frame[["re_blocks"]]
    d <- vapply(gpi, function(i) {
      sqrt(max(Reduce(`+`, blocks[[i]][["aux_D2"]])))
    }, 0)
    ok <- is.finite(d) & d > 0
    if (sum(ok) < 2L) return(list())
    bestk <- list()
    for (k in 0:10) {
      rho <- stats::setNames(as.list(d[ok] / 2^k), as.character(gpi[ok]))
      for (ip in seq_along(phis)) {
        s$pr <- prs[[ip]]
        for (s0 in scales) {
          lsd <- if (is.null(s0)) 0 else log(s0)
          th <- gp_marginal_theta(frame, lsd, rho)
          for (lr in lrs) {
            cv <- gp_marginal_cell(s, th, lr, s0)
            if (!is.finite(cv$value)) next
            b <- bestk[[as.character(k)]]
            if (is.null(b) || cv$value < b$value) {
              bestk[[as.character(k)]] <- list(value = cv$value, rho = rho,
                lr = lr, beta = cv$beta, s = cv$s, phi = phis[[ip]])
            }
          }
        }
      }
    }
    if (!length(bestk)) return(list())
    v <- vapply(bestk, `[[`, 0, "value")
    unname(bestk[order(v)][seq_len(min(m, length(v)))])
  }
  e <- new.env(parent = ns); e$m <- m
  environment(f) <- e
  f
}
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x),
               step = function(x) 2 * (x > 5) - 1)
rows <- strsplit(strsplit(args[1], ",")[[1]], ":")
ms <- as.integer(strsplit(args[2], ",")[[1]])
for (r in rows) {
  cl <- r[1]; cn <- r[2]; n <- as.integer(r[3]); seed <- as.integer(r[4])
  set.seed(74000 + seed * 31 + n)
  x <- sort(round(runif(n, 0, 10), 4))
  z <- rnorm(n)
  e <- 0.02 * rnorm(n)
  g <- factor(sample(c("a", "b"), n, TRUE))
  d <- data.frame(x = x, z = z, g = g, y = curves[[cn]](x) + e)
  fo <- if (cl == "byc") bf(y ~ g + gp(x, by = g)) else
    bf(y ~ g + gp(x, by = g), sigma ~ z)
  out <- character()
  for (m in ms) {
    put("gp_marginal_joint", variant(m))
    w <- character()
    t0 <- proc.time()[[3]]
    fit <- withCallingHandlers(frm(fo, data = d),
      warning = function(c) {
        w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
      }, message = function(c) invokeRestart("muffleMessage"))
    el <- proc.time()[[3]] - t0
    put("gp_marginal_joint", real)
    out <- c(out, sprintf("m %d %.6f conv %d [%s] %.2fs", m,
                          as.numeric(logLik(fit)), fit$opt$convergence,
                          paste(w, collapse = ","), el))
  }
  cat("JOINTK", cl, cn, n, seed, "|", paste(out, collapse = " | "), "\n")
}
