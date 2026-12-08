# Lane aldglobal2, item 1: is an asym_laplace() fit with a quantile model
# (quantile ~ z) at the highest maximum? The reference is the best of a
# 27-start alternating maximization (dev/aldglobal2-common.R alt_max())
# and the fit itself (the earlier lane's dev/aldglobal-multistart.R,
# design E, extended).
#   E:   y ~ x, quantile ~ z, gaussian errors (seed 5000 + s)
#   Q:   one maximum: the quantile truly moves with z, asymmetric
#        Laplace errors at quantile plogis(0.5 + 1.5 z) (seed 6000 + s)
#   B:   E with a binary z (seed 7000 + s)
#   T:   E with t(3) errors and z skewed (exp(z)) (seed 8000 + s)
#   W:   E with case weights 1 to 3 (seed 9000 + s)
#   Rscript dev/aldglobal2-multistart.R <base|lane> <designs> <seeds> [n]
a <- commandArgs(TRUE)
lib_arg <- a[1]
designs <- strsplit(a[2], ",")[[1]]
seeds <- eval(parse(text = a[3]))
n <- if (length(a) >= 4) as.integer(a[4]) else 200L
source("dev/rel088-kt/cost2/aldglobal2-aldglobal2-common.R")

make <- function(des, s) {
  w <- rep(1, n)
  if (des == "E") {
    d <- make_E(s, n)
  } else if (des == "Q") {
    set.seed(6000 + s)
    d <- data.frame(x = rnorm(n), z = rnorm(n))
    p <- plogis(0.5 + 1.5 * d$z)
    d$y <- 1 + 0.5 * d$x + brms::rasym_laplace(n, 0, 1, p)
  } else if (des == "B") {
    set.seed(7000 + s)
    d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.4))
    d$y <- 1 + 0.5 * d$x + rnorm(n)
  } else if (des == "T") {
    set.seed(8000 + s)
    d <- data.frame(x = rnorm(n), z = exp(rnorm(n)))
    d$y <- 1 + 0.5 * d$x + rt(n, 3)
  } else if (des == "W") {
    set.seed(9000 + s)
    d <- data.frame(x = rnorm(n), z = rnorm(n))
    d$y <- 1 + 0.5 * d$x + rnorm(n)
    w <- sample(1:3, n, replace = TRUE)
  }
  d$w <- w
  d
}

res <- NULL
for (des in designs) for (s in seeds) {
  d <- make(des, s)
  X <- cbind(1, d$x)
  fo <- if (des == "W") bf(y | weights(w) ~ x, quantile ~ z) else
    bf(y ~ x, quantile ~ z)
  t0 <- proc.time()
  r <- cap(frm(fo, family = asym_laplace(), data = d))
  tt <- proc.time() - t0
  f <- r$v
  if (inherits(f, "error")) {
    cat(sprintf("%s %3d ERROR %s\n", des, s, conditionMessage(f)))
    next
  }
  ll <- as.numeric(logLik(f))
  best <- -Inf
  for (q0 in c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)) {
    for (sl in c(-1, 0, 1)) {
      am <- tryCatch({
        if (des == "W") {
          # the weighted check sum: alt_max() with each row repeated
          ii <- rep(seq_len(n), d$w)
          alt_max(d$y[ii], X[ii, ], cbind(rep(1, length(ii))),
                  cbind(1, d$z[ii]), 0, c(qlogis(q0), sl))
        } else {
          alt_max(d$y, X, cbind(rep(1, n)), cbind(1, d$z), 0,
                  c(qlogis(q0), sl))
        }
      }, error = function(e) NULL)
      if (!is.null(am) && is.finite(am$ll) && am$ll > best) best <- am$ll
    }
  }
  ref <- max(best, ll)
  cls <- unique(sub("^frmtmb_", "", r$wc))
  cert <- f$opt$ald_cert
  ev <- cert$search$evals %||% NA_integer_
  cat(sprintf(paste0("%s %3d code %d global %-5s ll %.8f multistart %.8f ",
                     "gap %.3e evals %s elapsed %.2f cpu %.2f | %s | %s\n"),
              des, s, f$opt$convergence, isTRUE(cert$global), ll, best,
              ref - ll, ev, tt[["elapsed"]],
              tt[["user.self"]] + tt[["sys.self"]],
              paste(cls, collapse = ","),
              substr(cert$local %||% "", 1, 90)))
  res <- rbind(res, data.frame(des = des, seed = s, gap = ref - ll,
                               over = ll - best,
                               local = "ald_local" %in% cls,
                               conv = any(c("conv_code", "conv_gradient") %in%
                                            cls),
                               other = length(setdiff(cls, c("ald_local",
                                                             "ald_no_se"))),
                               global = isTRUE(cert$global),
                               time = tt[["elapsed"]],
                               cpu = tt[["user.self"]] + tt[["sys.self"]]))
}
for (k in split(res, res$des)) {
  sh <- k$gap > 1e-6
  cat(sprintf(paste0("SUMMARY %s n %d: n %d | short > 1e-6: %d | short and ",
                     "silent: %d | max gap %.3e | global %d | local-warned ",
                     "%d | other warnings %d | fit above multistart by > ",
                     "1e-6: %d | elapsed median %.2f max %.2f | cpu median ",
                     "%.2f max %.2f\n"),
              k$des[1], n, nrow(k), sum(sh), sum(sh & !k$local & !k$conv),
              max(k$gap), sum(k$global), sum(k$local), sum(k$other > 0),
              sum(k$over > 1e-6), median(k$time), max(k$time),
              median(k$cpu), max(k$cpu)))
}
cat("DONE\n")
