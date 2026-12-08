# Re-review of the seremeas guards: guard 1 (no re-measurement on a
# centered-basis fit). Cumulative REML, K = 4, x..x^6, x in [1, 2] (the
# earlier review's rv-6 design, whose first threshold the FD Hessian does
# not resolve), plus (1 + v | g) where v = 2000 + 3 z (a year, which
# qualifies for outer_re_basis()) or v = 3 z (the twin, same model).
#   Rscript seremeas-guards-g1.R <base|lane> <yr|twin> <seeds> <ks> [rich]
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
des <- a[2]
seeds <- eval(parse(text = a[3]))
ks <- eval(parse(text = a[4]))
do_rich <- "rich" %in% a[-(1:4)]
pm <- sub("^patch=", "", grep("^patch=", a, value = TRUE))
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
if (length(pm)) {
  source("C:/Users/adf44/source/r/frmtmb-wt-seremeas/dev/reviews/seremeas-guards-patch.R")
  patch_remeasure(strsplit(pm, ",")[[1]])
}
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")), "patch", pm,
    "arm", arm, "design", des, "\n")
deg <- 6L
for (seed in seeds) for (k in ks) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(seq_len(ng), length.out = n)))
  z <- stats::rnorm(n)
  u <- stats::rnorm(ng, 0, 0.5)[d$g]
  s <- stats::rnorm(ng, 0, 0.4)[d$g]
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u + s * z) + stats::rlogis(n),
                     c(-Inf, -0.5, 0.3, 1.1, Inf),
                     labels = c("a", "b", "c", "d")), ordered = TRUE)
  d$v <- if (des == "yr") 2000 + 3 * z else 3 * z
  d$x <- d$x * (1 + 2e-15 * k)
  for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
  fo <- stats::as.formula(paste("yc ~", paste(paste0("x", 1:deg),
                                               collapse = " + "),
                                "+ (1 + v | g)"))
  ws <- character(0)
  fit <- withCallingHandlers(
    frm(fo, data = d, family = cumulative(), REML = TRUE),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  sdr <- frmtmb:::sdr_of(fit)
  p <- fit$opt$par
  U <- tryCatch(frmtmb:::outer_re_basis(fit), error = function(e) NULL)
  h <- fit$cache$hessian_fixed
  H <- h$H
  E <- h$E
  ne <- apply(abs(E), 1, max)
  an <- fit$cache$se_fit_an
  se <- sqrt(diag(sdr$cov.fixed))
  if (k == ks[1]) cat("names:", frmtmb:::outer_par_names(fit), "\n")
  cat(sprintf(paste("RESULT %s %s seed %d k %d: obj %.10f | basis %s centered %s",
                    "| lost [%s] | remeasured %s | se %s | Hdiag %s |",
                    "|d|/noise %s | warnings %d\n"),
              arm, des, seed, k, fit$opt$objective, !is.null(U),
              isTRUE(h$centered),
              paste(names(sdr$se_lost), sdr$se_lost, collapse = ","),
              isTRUE(an$remeasured),
              paste(sprintf("%.7g", se), collapse = " "),
              paste(sprintf("%.5g", diag(H)), collapse = " "),
              paste(sprintf("%.3g", abs(diag(H)) / ne), collapse = " "),
              length(ws)))
  if (length(ws)) cat("  WARN:", substr(paste(unique(ws), collapse = " || "), 1, 400), "\n")
  if (do_rich) {
    rich <- function(dd) {
      J <- numDeriv::jacobian(function(x) as.numeric(fit$obj$gr(x)), p,
                              method = "Richardson",
                              method.args = list(d = dd, r = 6))
      (J + t(J)) / 2
    }
    R2 <- rich(1e-2)
    fit$obj$fn(p)
    cat(sprintf("RICH %s %s seed %d k %d: se_rich(1e-2) %s | Rdiag %s\n",
                arm, des, seed, k,
                paste(sprintf("%.7g", sqrt(diag(solve(R2)))), collapse = " "),
                paste(sprintf("%.5g", diag(R2)), collapse = " ")))
  }
  # What a re-measurement would give if it were carried in the centered
  # coordinates the fit's Hessian is held in: the threshold row (natural
  # axis, which is also a centered axis; its column of J is u e_i) taken
  # from the gradient's central difference at se_obj_curv()'s step, mapped
  # by J' into Hq, and the covariance J Hq^-1 J'.
  if ("cprobe" %in% a[-(1:4)] && is.matrix(h$Hq) && is.matrix(h$J)) {
    i <- match("tau_raw_1", frmtmb:::outer_par_names(fit))
    e <- replace(numeric(length(p)), i, 1)
    c0 <- frmtmb:::se_obj_curv(fit, p, e)
    s <- attr(c0, "step")
    g <- function(x) as.numeric(fit$obj$gr(x))
    w <- (g(p + s * e) - g(p - s * e)) / (2 * s)
    w2 <- (g(p + s / 2 * e) - g(p - s / 2 * e)) / s
    fit$obj$fn(p)
    J <- h$J
    Hq0 <- h$Hq
    col <- drop(crossprod(J, w)) * J[i, i]
    Hq1 <- Hq0
    Hq1[, i] <- col
    Hq1[i, ] <- col
    col2 <- drop(crossprod(J, w2)) * J[i, i]
    Hq2 <- Hq0
    Hq2[, i] <- col2
    Hq2[i, ] <- col2
    vse <- function(Hq) {
      V <- tryCatch(J %*% solve(Hq) %*% t(J), error = function(e) NULL)
      if (is.null(V)) NA_real_ else suppressWarnings(sqrt(V[i, i]))
    }
    cat(sprintf(paste("CPROBE %s %s seed %d k %d: step %g c0 %.6g w_ii %.6g",
                      "w2_ii %.6g | SE tau_raw_1 from Hq as is %.7g, with w %.7g,",
                      "with w2 %.7g\n"),
                arm, des, seed, k, s, c0, w[i], w2[i], vse(Hq0), vse(Hq1),
                vse(Hq2)))
  }
}
cat("DONE\n")
