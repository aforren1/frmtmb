# Review of lane cumse, F1/F2 follow-up: on the RTMB REML reference of
# cumse-review-cum7.R, (a) the fitted SEs with the first threshold held
# against the marginal ones, (b) the cosine of each fitted row with the
# outer flat direction, held (outer only) and lifted into the inner
# positions by J = -Qrr^-1 Qrf, and (c) the profile = TRUE fit of the
# same model on the package.
#   Rscript cumse-review-cum7c.R <base|lane> <seeds>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
seeds <- eval(parse(text = a[2]))
deg <- 7L
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib" else
  "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
suppressMessages(library(RTMB))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "\n")
quiet <- function(expr, tag) {
  withCallingHandlers(expr, warning = function(w) {
    cat("  ", tag, " W: ", substr(conditionMessage(w), 1, 220), "\n", sep = "")
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
}
for (seed in seeds) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(seq_len(ng), length.out = n)))
  for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
  xs <- paste0("x", 1:deg)
  u <- stats::rnorm(ng, 0, 0.5)[d$g]
  us <- stats::rnorm(ng, 0, 0.5)[d$g]
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(n),
                     c(-Inf, 0, 0.8, Inf), labels = c("lo", "mid", "hi")),
                 ordered = TRUE)
  X <- as.matrix(d[, xs])
  qx <- qr(X)
  Qx <- qr.Q(qx)
  y <- as.integer(d$yc)
  gi <- as.integer(d$g)
  I1 <- as.numeric(y == 1); I2 <- as.numeric(y == 2); I3 <- as.numeric(y == 3)
  nll <- function(p) {
    getAll(p)
    eta <- drop(Qx %*% gamma) + b[gi]
    F1 <- 1 / (1 + exp(-(a1 - eta)))
    F2 <- 1 / (1 + exp(-(a1 + exp(a2) - eta)))
    -sum(I1 * log(F1) + I2 * log(F2 - F1) + I3 * log(1 - F2)) -
      sum(dnorm(b, 0, exp(theta), log = TRUE))
  }
  obj <- MakeADFun(nll, list(a1 = 0, a2 = 0, theta = log(0.4),
                             gamma = rep(0, deg), b = rep(0, ng)),
                   random = c("gamma", "b"), silent = TRUE)
  opt <- suppressWarnings(nlminb(obj$par, obj$fn, obj$gr))
  rp <- sdreport(obj, getJointPrecision = TRUE)
  Qj <- as.matrix(rp$jointPrecision)
  V <- solve(Qj)
  nm <- names(obj$env$last.par.best)
  pr <- obj$env$last.par.best
  r <- which(nm %in% c("gamma", "b"))
  f <- which(!nm %in% c("gamma", "b"))
  ia <- which(nm == "a1")
  ig <- which(nm == "gamma"); ib <- which(nm == "b")
  a1 <- pr[["a1"]]; a2 <- pr[["a2"]]
  eta <- drop(Qx %*% pr[ig]) + pr[ib][gi]
  t1 <- a1; t2 <- a1 + exp(a2)
  Fz <- function(z) 1 / (1 + exp(-z))
  fz <- function(z) Fz(z) * (1 - Fz(z))
  Vc <- V - V[, ia, drop = FALSE] %*% V[ia, , drop = FALSE] / V[ia, ia]
  J <- -solve(Qj[r, r], Qj[r, f])
  he <- optimHess(opt$par, obj$fn, obj$gr)
  ev <- eigen(he, symmetric = TRUE)
  wf <- ev$vectors[, 3]            # outer flat direction (a1, a2, theta)
  held <- numeric(length(nm)); held[f] <- wf
  lift <- held; lift[r] <- J %*% wf
  out <- NULL
  for (k in 1:3) {
    G <- matrix(0, n, length(nm))
    de <- switch(k, -fz(t1 - eta), fz(t1 - eta) - fz(t2 - eta), fz(t2 - eta))
    dt1 <- switch(k, fz(t1 - eta), -fz(t1 - eta), 0)
    dt2 <- switch(k, 0, fz(t2 - eta), -fz(t2 - eta))
    G[, ig] <- de * Qx
    G[cbind(seq_len(n), ib[gi])] <- de
    G[, nm == "a1"] <- dt1 + dt2
    G[, nm == "a2"] <- dt2 * exp(a2)
    sm <- sqrt(rowSums((G %*% V) * G))
    sc <- sqrt(rowSums((G %*% Vc) * G))
    gn <- sqrt(rowSums(G^2))
    out <- rbind(out, cbind(sc / sm, abs(G %*% held) / (gn * sqrt(sum(held^2))),
                            abs(G %*% lift) / (gn * sqrt(sum(lift^2)))))
  }
  cat(sprintf(paste("seed %d: outer eigen %s | fitted held/marginal SE %.6f..%.6f",
                    "| cos with held dir max %.3g min %.3g | cos with lifted",
                    "dir max %.3g\n"),
              seed, paste(format(ev$values, digits = 3), collapse = " "),
              min(out[, 1]), max(out[, 1]), max(out[, 2]), min(out[, 2]),
              max(out[, 3])))
  fo <- stats::as.formula(paste("yc ~", paste(xs, collapse = " + "),
                                "+ (1 | g)"))
  fp <- quiet(frm(fo, data = d, family = cumulative(),
                  control = frmtmb_control(profile = TRUE)), "profile fit")
  sp <- frmtmb:::sdr_of(fp)
  cat(sprintf("  profile = TRUE lost [%s]\n",
              paste(names(sp$se_lost), sp$se_lost, collapse = ",")))
  s2 <- quiet(summary(fp), "profile summary")
  cat("  profile summary SE:", format(s2$fixed[xs, "Est.Error"], digits = 5),
      "\n")
  f2 <- quiet(fitted(fp), "profile fitted")
  se2 <- f2[, "Est.Error", ]
  cat(sprintf("  profile fitted NaN %d of %d max %s\n", sum(is.na(se2)),
              length(se2), format(suppressWarnings(max(se2, na.rm = TRUE)),
                                  digits = 4)))
}
