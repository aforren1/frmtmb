# Reviewer of lane nlpole2: every call of nl_far_at_max() on a survey of
# ridge designs. Per call: the refit's K, code, the lost reasons of the
# cached analysis and of one recomputed with the caches cleared (stale
# cache), the verdict, and the objective's gradient and Hessian at the
# refit (a maximum has eigmin > 0). Then nl_far_at_max() asked directly
# of fits that stop on a ridge (not a maximum), and a constrained maximum
# with a coefficient on a bound.
# Usage: Rscript nlpole2-rv-farkeep.R <sections>  (A,B,C,E,F)
args <- commandArgs(TRUE)
secs <- if (length(args)) strsplit(args[1], ",")[[1]] else c("A", "B", "C", "E", "F")
source("C:/Users/adf44/source/r/frmtmb-wt-nlpole2/dev/reviews/nlpole2-rv-common.R")
tag <- ""
fresh_lost <- function(f) {
  ce <- f$cache
  keep <- mget(c("se_fit_an", "se_analysis", "hessian_fixed"), envir = ce,
               ifnotfound = list(NULL, NULL, NULL))
  he <- f$obj$env$.frmtmb_he
  for (k in names(keep)) if (exists(k, envir = ce, inherits = FALSE)) rm(list = k, envir = ce)
  f$obj$env$.frmtmb_he <- NULL
  an <- tryCatch(ns$se_fit_analysis(f, force = TRUE), error = function(e) NULL)
  for (k in names(keep)) if (exists(k, envir = ce, inherits = FALSE)) rm(list = k, envir = ce)
  for (k in names(keep)) if (!is.null(keep[[k]])) assign(k, keep[[k]], envir = ce)
  f$obj$env$.frmtmb_he <- he
  if (is.null(an)) "NULLAN" else if (length(an$lost)) paste(sort(paste0(names(an$lost), ":", an$lost)), collapse = ",") else "-"
}
report <- function(r, rv, where) {
  f <- r$fit
  an <- f$cache$se_fit_an
  cl <- if (is.null(an)) "NOCACHE" else if (length(an$lost)) paste(sort(paste0(names(an$lost), ":", an$lost)), collapse = ",") else "-"
  fl <- fresh_lost(f)
  am <- any(vapply(r$held, inherits, NA, "frmtmb_converged_at_max"))
  cat(sprintf("FARCALL %s %s | K %.5g code %s atmax %s | cached %s | fresh %s | stale %s | keep %s | %s\n",
              tag, where, f$estimates$beta[2], f$opt$convergence, am, cl, fl,
              !identical(cl, fl) && !identical(cl, "NOCACHE"), rv, maxchk(f)))
}
suppressMessages(trace("nl_far_at_max", where = ns, print = FALSE,
  exit = quote(report(r, returnValue(), "escape"))))
one <- function(lab, expr) {
  tag <<- lab
  t0 <- proc.time()[["elapsed"]]
  q <- tt(expr)
  el <- proc.time()[["elapsed"]] - t0
  cat(sprintf("FIT %s | ll %.6f code %s beta %s | warn %s msg %s | %s | t %.1f\n",
              lab, llv(q), if (iserr(q)) "ERR" else q$opt$convergence,
              if (iserr(q)) q$msg else paste(sprintf("%.5g", q$estimates$beta), collapse = ","),
              wsum(q), msum(q), maxchk(q), el))
  flush.console()
  invisible(q)
}
mm_data <- function(seed, family) {
  set.seed(seed * 1000 + 1)
  n <- 300
  d <- data.frame(x = round(rnorm(n), 3), z = round(rnorm(n), 3),
                  w = round(rnorm(n), 3), xp = round(runif(n, 0.1, 5), 3),
                  xq = round(runif(n, 0, 5), 3),
                  xb = round(runif(n, 0, 3000), 1),
                  g = factor(sample(1:15, n, TRUE)))
  d$ug <- rnorm(15, 0, 0.4)[d$g]
  lat <- 3 * d$xp / (1 + d$xp)
  d$nt <- 10L
  d$y <- switch(family,
                bernoulli = rbinom(n, 1, plogis(lat - 2)),
                binomial = rbinom(n, 10, plogis(lat - 2)),
                gaussian = lat + rnorm(n, 0, 0.5))
  d
}
fg <- bf(y ~ Vm * x / (K + x), Vm + K ~ 1, nl = TRUE)
mmlin <- function(n, seed) {
  set.seed(seed)
  d <- data.frame(x = runif(n, 0, 1))
  d$y <- 0.5 * d$x + rnorm(n, 0, 0.2)
  d
}
if ("A" %in% secs) {
  for (s in 1:30) one(sprintf("A mmlin n50 s%d", s), frm(fg, data = mmlin(50, s)))
}
if ("B" %in% secs) {
  mb <- bf(y ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
  mbn <- bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
  for (s in 1:30) one(sprintf("B bern s%d", s),
                      frm(mb, family = bernoulli(), data = mm_data(s, "bernoulli")))
  for (s in 1:10) one(sprintf("B binom s%d", s),
                      frm(mbn, family = binomial(), data = mm_data(s, "binomial")))
}
if ("C" %in% secs) {
  fp <- bf(y ~ log(Vm * x / (K + x)), Vm + K ~ 1, nl = TRUE)
  for (s in 1:10) {
    set.seed(s)
    d <- data.frame(x = runif(200, 0.1, 5))
    d$y <- rpois(200, 0.8 * d$x)
    one(sprintf("C poismmlin s%d", s), frm(fp, family = poisson(), data = d))
  }
}
if ("E" %in% secs) {
  # an intercept c held at a bound by a prior: the maximum beyond the band
  # has c on its bound, a constrained maximum
  fc <- bf(y ~ c + Vm * x / (K + x), c + Vm + K ~ 1, nl = TRUE)
  pr <- set_prior("", nlpar = "c", lb = 0)
  for (s in 1:10) {
    set.seed(s)
    d <- data.frame(x = runif(100, 0, 1))
    d$y <- -0.1 + 0.5 * d$x + rnorm(100, 0, 0.1)
    q <- one(sprintf("E bound s%d default", s), frm(fc, data = d, prior = pr))
    one(sprintf("E bound s%d from K -3", s),
        frm(fc, data = d, prior = pr, start = list(beta = c(0, -1, -3)),
            control = frmtmb_control(nl_starts = FALSE)))
    one(sprintf("E bound s%d unbounded default", s), frm(fc, data = d))
  }
}
if ("F" %in% secs) {
  # asked directly of fits that stop on a ridge to the linear limit
  for (s in c(2, 3, 5, 8, 9)) {
    tag <<- sprintf("F ridge mmlin n50 s%d", s)
    q <- suppressWarnings(suppressMessages(
      frm(fg, data = mmlin(50, s), start = list(beta = c(1, 1)),
          control = frmtmb_control(nl_starts = FALSE))))
    rv <- ns$nl_far_at_max(list(fit = q, held = list()))
    cat(sprintf("RIDGE %s | K %.4g code %s | nl_far_at_max %s | limit %s\n", tag,
                q$estimates$beta[2], q$opt$convergence, rv,
                !is.null(ns$nl_limit_message(q))))
  }
  mb <- bf(y ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
  for (k in 0:4) {
    d <- mm_data(55, "bernoulli")
    d$xp <- d$xp * (1 + 2e-15 * k)
    tag <<- sprintf("F ridge mm55 k%d", k)
    q <- suppressWarnings(suppressMessages(
      frm(mb, family = bernoulli(), data = d,
          control = frmtmb_control(nl_starts = FALSE))))
    rv <- ns$nl_far_at_max(list(fit = q, held = list()))
    cat(sprintf("RIDGE %s | K %.4g code %s | nl_far_at_max %s | limit %s | %s\n", tag,
                q$estimates$beta[2], q$opt$convergence, rv,
                !is.null(ns$nl_limit_message(q)), maxchk(q)))
  }
}
cat("DONE\n")
