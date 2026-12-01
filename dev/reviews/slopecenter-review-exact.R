# Review of lane slopecenter: is the pre-fit's frame the user's model
# under the plan's map? For each design: build the frame, take the plan
# autoscale_decide(autoscale = TRUE) gives, draw random parameters in the
# pre-fit's (scaled) coordinates, map them to the user's
# (autoscale_map(.., "original")), and compare
#   (a) every linear predictor: X' beta' + Z' b' against X beta + Z b
#   (b) every centered block's covariance: T Sigma' T' against Sigma
#   (c) every centered block's density: nll(b) + n_lev log|det T| against
#       nll'(b')
# Usage: Rscript slopecenter-review-exact.R <lib> ; log to stdout.
args <- commandArgs(TRUE)
lib <- if (length(args)) args[1] else
  "C:/Users/adf44/source/r/wt-slopecenter-lib"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "version",
    format(packageVersion("frmtmb")), "\n")
cat("opt_basis has recov = FALSE:",
    grepl("recov = FALSE", paste(deparse(ns$opt_basis), collapse = " ")), "\n")

set.seed(20261124)
n <- 300
g <- factor(rep(1:20, each = 15))
z <- rnorm(n); z2 <- rnorm(n); z3 <- rnorm(n)
b0 <- rnorm(20, 0, .5); b1 <- rnorm(20, 0, .5)
base <- data.frame(g = g, h = factor(ifelse(as.integer(g) <= 10, "a", "b")),
                   x = 2000 + 3 * z, x2 = 50 + 2 * z2, x3 = 10 + 0.5 * z3,
                   trt = rep(c(0, 1), length.out = n),
                   w = runif(n, 0.5, 2), off = rnorm(n, 0, 0.1))
base$xt <- base$trt * base$x
base$y <- 0.5 + b0[g] + (0.3 + b1[g]) * z + 0.2 * z2 + rnorm(n)
base$y2 <- 1 + b0[g] + 0.5 * z + rnorm(n)
base$cnt <- rpois(n, exp(0.3 + 0.2 * z))
base$ed <- ordered(sample(1:4, n, TRUE))
base$xmi <- base$x2; base$xmi[sample(n, 20)] <- NA
base$xme <- base$x2 + rnorm(n, 0, .1); base$sdme <- 0.1
A <- {
  M <- matrix(rnorm(400), 20); S <- crossprod(M) / 20 + diag(20)
  S <- S / sqrt(outer(diag(S), diag(S))); dimnames(S) <- list(1:20, 1:20); S
}
Q <- solve(A); dimnames(Q) <- dimnames(A)
bmiss <- base; bmiss$y[c(3, 50, 77)] <- NA

designs <- list(
  us3 = list(y ~ 1 + (1 + x + x2 + x3 | g)),
  us_fac = list(y ~ trt + xt + (1 + trt + xt | g)),
  grby = list(y ~ 1 + (1 + x | gr(g, by = h))),
  cs2 = list(y ~ 1 + cs(1 + x | g)),
  cs3 = list(y ~ 1 + cs(1 + x + x2 | g)),
  diag = list(y ~ 1 + (1 + x || g)),
  us_t = list(y ~ 1 + (1 + x | gr(g, dist = "student"))),
  grcov = list(y ~ 1 + (1 + x | gr(g, cov = A)), data2 = list(A = A)),
  grprec = list(y ~ 1 + (1 + x | gr(g, prec = Q)), data2 = list(Q = Q)),
  grcov_nocor = list(y ~ 1 + (1 + x | gr(g, cov = A, cor = FALSE)),
                     data2 = list(A = A)),
  dpar = list(bf(y ~ 1 + (1 + x |p| g), sigma ~ 1 + (1 + x |p| g))),
  offset_w = list(y | weights(w) ~ 1 + offset(off) + (1 + x | g)),
  missing = list(y ~ 1 + (1 + x | g), data = bmiss),
  mvbind = list(bf(mvbind(y, y2) ~ 1 + (1 + x |p| g)) + set_rescor(FALSE)),
  pois = list(cnt ~ 1 + (1 + x | g), family = poisson()),
  mo_slope = list(y ~ 1 + mo(ed) + (1 + mo(ed) + x | g)),
  me_slope = list(y ~ 1 + me(xme, sdme) + (1 + x | g)),
  mi_fixed = list(bf(y | mi() ~ 1 + mi(xmi) + (1 + x | g)) +
                    bf(xmi | mi() ~ 1) + set_rescor(FALSE)),
  nested = list(y ~ 1 + (1 + x | g / h))
)

rel <- function(a, b) max(abs(a - b)) / max(1e-300, max(abs(b)))

for (nm in names(designs)) {
  ds <- designs[[nm]]
  f <- ds[[1]]
  dat <- ds[["data"]] %||% base
  res <- tryCatch({
    fr <- do.call(frm, c(list(f, data = dat, dry_run = "frame"),
                         ds[setdiff(names(ds), c("", "data"))]))
    plan <- ns$autoscale_decide(fr, frmtmb_control(autoscale = TRUE), FALSE)
    tpl <- fr$par_template
    sfr <- ns$autoscale_frame(fr, plan)
    ncen <- sum(vapply(unlist(lapply(plan, `[[`, "z"), recursive = FALSE),
                       function(e) !is.null(e$cblock), NA))
    out <- c(cen_cols = ncen, eta = NA, sig = NA, dens = NA, ncb = 0)
    worst_eta <- 0
    worst_sig <- 0
    worst_dens <- 0
    for (rep in 1:3) {
      ps <- lapply(tpl, function(v) {
        if (is.numeric(v)) rnorm(length(v), 0, 0.3) else v
      })
      po <- ns$autoscale_map(ps, plan, "original")
      for (key in names(fr$linpreds)) {
        lp <- fr$linpreds[[key]]
        slp <- sfr$linpreds[[key]]
        if (is.null(lp$X) && is.null(lp$Z)) next
        e1 <- 0; e2 <- 0
        if (!is.null(lp$X) && !is.null(lp$par) && lp$n_param_cols > 0) {
          np <- lp$n_param_cols
          ii <- lp$idx[seq_len(np)]
          okc <- !is.na(ii)
          e1 <- e1 + as.vector(as.matrix(lp$X[, seq_len(np), drop = FALSE][, okc, drop = FALSE]) %*%
                                 po[[lp$par]][ii[okc]])
          e2 <- e2 + as.vector(as.matrix(slp$X[, seq_len(np), drop = FALSE][, okc, drop = FALSE]) %*%
                                 ps[[lp$par]][ii[okc]])
        }
        if (!is.null(lp$Z)) {
          e1 <- e1 + as.vector(lp$Z %*% po$b)
          e2 <- e2 + as.vector(slp$Z %*% ps$b)
        }
        if (length(e1) > 1) worst_eta <- max(worst_eta, rel(e2, e1))
      }
      done <- integer(0)
      for (zz in unlist(lapply(plan, `[[`, "z"), recursive = FALSE)) {
        cb <- zz$cblock
        if (is.null(cb) || cb$id %in% done) next
        done <- c(done, cb$id)
        bk <- fr$re_blocks[[cb$id]]
        e <- ns$cs_entry(bk$covstruct)
        S1 <- e$vcov(po$theta[cb$theta], bk)
        S2 <- cb$T %*% e$vcov(ps$theta[cb$theta], bk) %*% t(cb$T)
        worst_sig <- max(worst_sig, rel(unname(S2), unname(S1)))
        l1 <- as.numeric(e$nll(po$b[bk$b_idx], po$theta[cb$theta], bk))
        l2 <- as.numeric(e$nll(ps$b[bk$b_idx], ps$theta[cb$theta], bk))
        jac <- bk$n_levels * log(abs(det(cb$T)))
        worst_dens <- max(worst_dens, abs((l1 + jac) - l2) / max(1, abs(l2)))
      }
    }
    out["eta"] <- worst_eta
    out["sig"] <- worst_sig
    out["dens"] <- worst_dens
    out["ncb"] <- length(done)
    cs_names <- vapply(fr$re_blocks, `[[`, "", "covstruct")
    paste(sprintf("%-12s", nm), "blocks:", paste(cs_names, collapse = ","),
          "| centered cols", ncen, "blocks", out["ncb"],
          "| eta rel", signif(worst_eta, 3), "| Sigma rel",
          signif(worst_sig, 3), "| dens rel", signif(worst_dens, 3),
          "| fixed base", paste(vapply(plan, function(p)
            if (is.null(p$cmat)) "-" else paste(p$base, collapse = "+"), ""),
            collapse = ";"))
  }, error = function(e) paste(sprintf("%-12s", nm), "ERROR",
                               conditionMessage(e)))
  cat(res, "\n")
}
