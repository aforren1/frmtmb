# rel085 key-table copy (lane aldglobal) of dev/aldglobal-multistart.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - source(): dev/aldglobal-common.R -> dev/rel085-kt/aldglobal-aldglobal-common.R
# ----- original script follows -----
# Lane aldglobal, item 5108: is an asym_laplace() fit with a scale or a
# quantile model at the highest maximum? The reference is the best of a
# multi-start alternating maximization (dev/aldglobal-common.R alt_max())
# and the fit itself.
#   D: sigma ~ z, an estimated constant quantile (alapse review design D)
#   E: quantile ~ z, a constant sigma (review design E)
#   F5, F2: sigma ~ z, quantile fixed at 0.5 or 0.2, sd exp(0.4 z)
#   H5, H2: the same with sd exp(1.2 z) (dev/alapse-fixsig.R)
#   Rscript dev/aldglobal-multistart.R <base|lane> <designs> <seeds>
a <- commandArgs(TRUE)
lib_arg <- a[1]
designs <- strsplit(a[2], ",")[[1]]
seeds <- eval(parse(text = a[3]))
source("dev/rel085-kt/aldglobal-aldglobal-common.R")

make <- function(des, s) {
  if (des == "D") {
    set.seed(4000 + s)
    d <- data.frame(x = rnorm(200), z = rnorm(200))
    d$y <- 1 + 0.5 * d$x + exp(0.4 * d$z) * rnorm(200)
    return(list(d = d, fo = bf(y ~ x, sigma ~ z), Xs = cbind(1, d$z),
                Xq = cbind(rep(1, 200)), fq = NULL))
  }
  if (des == "E") {
    set.seed(5000 + s)
    d <- data.frame(x = rnorm(200), z = rnorm(200))
    d$y <- 1 + 0.5 * d$x + rnorm(200)
    return(list(d = d, fo = bf(y ~ x, quantile ~ z), Xs = cbind(rep(1, 200)),
                Xq = cbind(1, d$z), fq = NULL))
  }
  k <- if (substr(des, 1, 1) == "F") 0.4 else 1.2
  p <- if (substr(des, 2, 2) == "5") 0.5 else 0.2
  set.seed(4000 + s)
  d <- data.frame(x = rnorm(200), z = rnorm(200))
  d$y <- 1 + 0.5 * d$x + exp(k * d$z) * rnorm(200)
  list(d = d, fo = bf(y ~ x, sigma ~ z, quantile = p), Xs = cbind(1, d$z),
       Xq = NULL, fq = p)
}

starts_of <- function(m) {
  if (!is.null(m$fq)) {
    g <- expand.grid(i = c(-1, 0, 1), s = c(-2, -1, 0, 1, 2))
    return(lapply(seq_len(nrow(g)), function(j) {
      list(bs = c(g$i[j], g$s[j]), bq = numeric(0))
    }))
  }
  out <- list()
  for (q0 in c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)) {
    for (sl in c(-1, 0, 1)) {
      if (ncol(m$Xs) > 1) {
        out[[length(out) + 1]] <- list(bs = c(0, sl), bq = qlogis(q0))
      } else {
        out[[length(out) + 1]] <- list(bs = 0, bq = c(qlogis(q0), sl))
      }
    }
  }
  out
}

res <- NULL
for (des in designs) for (s in seeds) {
  m <- make(des, s)
  X <- cbind(1, m$d$x)
  t0 <- proc.time()[["elapsed"]]
  r <- cap(frm(m$fo, family = asym_laplace(), data = m$d))
  tf <- proc.time()[["elapsed"]] - t0
  f <- r$v
  if (inherits(f, "error")) {
    cat(sprintf("%s %3d ERROR %s\n", des, s, conditionMessage(f)))
    next
  }
  ll <- as.numeric(logLik(f))
  best <- -Inf
  for (st in starts_of(m)) {
    am <- tryCatch(alt_max(m$d$y, X, m$Xs, m$Xq, st$bs, st$bq, m$fq),
                   error = function(e) NULL)
    if (!is.null(am) && is.finite(am$ll) && am$ll > best) best <- am$ll
  }
  ref <- max(best, ll)
  cls <- unique(sub("^frmtmb_", "", r$wc))
  local <- "ald_local" %in% cls
  conv <- any(c("conv_code", "conv_gradient") %in% cls)
  cert <- f$opt$ald_cert
  cat(sprintf(paste0("%s %3d code %d proved %-5s global %-5s ll %.8f ",
                     "multistart %.8f gap %.3e time %.2f | %s\n"),
              des, s, f$opt$convergence, isTRUE(cert$ok),
              isTRUE(cert$global), ll, best, ref - ll, tf,
              paste(cls, collapse = ",")))
  res <- rbind(res, data.frame(des = des, seed = s, gap = ref - ll,
                               over = ll - best, local = local, conv = conv,
                               global = isTRUE(cert$global), time = tf))
}
for (k in split(res, res$des)) {
  sh <- k$gap > 1e-6
  cat(sprintf(paste0("SUMMARY %s: n %d | short > 1e-6: %d | short and ",
                     "silent: %d | max gap %.3e | global %d | local-warned ",
                     "%d | fit above multistart by > 1e-6: %d | median ",
                     "time %.2f max %.2f\n"),
              k$des[1], nrow(k), sum(sh), sum(sh & !k$local & !k$conv),
              max(k$gap), sum(k$global), sum(k$local), sum(k$over > 1e-6),
              median(k$time), max(k$time)))
}
cat("DONE\n")
