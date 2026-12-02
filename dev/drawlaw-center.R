# Lane drawlaw, after the move onto 0.85.0: does a random slope that
# autoscale centers (0.85.0) read coherently through the draw law? The
# 5644 fit (S0.1 seed 14) as it is and with x shifted by 5, so that the
# slope's column is far from centered. Per fit: whether the fit holds a
# centered joint (`joint_center` in its cache), the verdict, the maps,
# the excess of every direction read near the estimate (0.05 of the
# reading's distance, put on its scale; a law and an objective in the
# same coordinates read about 0 there), and the new level's 90% and 98%
# widths (4000 draws, seed 1) with the direction law and without.
# Usage: Rscript dev/drawlaw-center.R <lib>
args <- commandArgs(TRUE)
.libPaths(c(args[1], "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "\n")
q <- function(expr) suppressMessages(suppressWarnings(expr))
w <- function(p, a) unname(diff(stats::quantile(p, c(a / 2, 1 - a / 2))))
real <- ns$draw_reweight
cap <- new.env()
for (shift in c(0, 5)) {
  set.seed(2014)
  d <- data.frame(g = factor(rep(1:15, each = 8)), x = stats::rnorm(120))
  ug <- stats::rnorm(15, 0, 0.8)
  sg <- stats::rnorm(15, 0, 0.1)
  d$y <- 1 + 0.5 * d$x + ug[d$g] + sg[d$g] * d$x + stats::rnorm(120)
  d$x <- d$x + shift
  said <- character(0)
  fit <- withCallingHandlers(frm(bf(y ~ x + (1 + x | g)), data = d),
    warning = function(w) {
      said <<- c(said, class(w)[1])
      invokeRestart("muffleWarning")
    }, message = function(m) {
      said <<- c(said, class(m)[1])
      invokeRestart("muffleMessage")
    })
  nd <- data.frame(x = 2 + shift, g = factor("new"))
  cen <- is.environment(fit$cache) &&
    any(grepl("center", ls(fit$cache), fixed = TRUE))
  assignInNamespace("draw_reweight", function(object, dw) {
    dw$off <- length(dw$v0) - length(object$opt$par)
    cap$dw <- dw
    dw$D
  }, ns = "frmtmb")
  set.seed(1)
  q(ns$predict_par_drawer(fit, TRUE, 2L))
  assignInNamespace("draw_reweight", real, ns = "frmtmb")
  dw <- cap$dw
  Lf <- dw$law$Lc %||% dw$L
  sv <- colSums(Lf^2)
  R <- which(sv > 0)
  t <- 0.05 * ns$draw_edge_k
  U <- Lf[, R, drop = FALSE] / rep(sqrt(sv[R]), each = nrow(Lf))
  Z <- cbind(t * U, -t * U)
  D <- dw$v0 + if (is.null(dw$law)) crossprod(dw$L, Z) else
    ns$draw_edge_apply(dw$law, dw$L, Z)
  r <- ns$draw_logratio(fit, dw, D, Z)
  near <- r$e / (t / ns$draw_edge_k)^2
  set.seed(1)
  p1 <- q(predict(fit, newdata = nd, allow_new_levels = TRUE, ndraws = 4000,
                  summary = FALSE))
  chk <- fit$cache[["draw_check"]]
  dl <- fit$cache[["draw_dir_law"]]
  chk0 <- chk
  chk0$fire <- FALSE
  assign("draw_check", chk0, envir = fit$cache)
  set.seed(1)
  p0 <- q(predict(fit, newdata = nd, allow_new_levels = TRUE, ndraws = 4000,
                  summary = FALSE))
  cat(sprintf("shift %d | fit said %s | cache has a centered entry %s (%s) | fire %s warn_only %s dir %s (%s) maps %s\n",
              shift, paste(unique(said), collapse = ","), cen,
              paste(grep("center", ls(fit$cache), value = TRUE),
                    collapse = ","), chk$fire, chk$warn_only,
              format(chk$dir, digits = 4), chk$dir_par,
              if (is.list(dl)) length(dl) else "-"))
  cat(sprintf("  near the estimate, excess on the full scale: max |.| %.4f over %d ends\n",
              max(abs(near)), length(near)))
  cat(sprintf("  new level: law w90 %.3f w98 %.3f | normal w90 %.3f w98 %.3f | finite %s\n",
              w(p1, 0.1), w(p1, 0.02), w(p0, 0.1), w(p0, 0.02),
              all(is.finite(p1))))
}
cat("DONE\n")
