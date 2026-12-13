# Reviewer of lane flat: the exact alias of two variances under ML and
# REML over data seeds (the lane's test uses one seed), and the reading's
# dependence on the stop's gradient. Library: wt-flat-lib over rellib-r29.
#   Rscript dev/flat-rev-probe2.R
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"),
    " pid", Sys.getpid(), "\n")
ns <- asNamespace("frmtmb")
chk <- ns$cert_flat_check
quiet <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(x) {
      w <<- c(w, class(x)[1])
      invokeRestart("muffleWarning")
    },
    message = function(x) invokeRestart("muffleMessage"))
  attr(v, "warn") <- w
  v
}
alias_data <- function(seed) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::rnorm(n),
                  g = factor(rep(seq_len(ng), length.out = n)))
  d$g2 <- factor(paste0("h", d$g))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(ng, 0, 0.7)[d$g] +
    stats::rnorm(n, 0, 0.5)
  d
}
sdpos <- function(fit) {
  nm <- ns$cert_flat_names(fit)
  match(c("sd_g__Intercept", "sd_g2__Intercept"), nm)
}

cat("\n== the alias over data seeds 1 to 20 (k = 0)\n")
cat(sprintf("%-5s %4s %10s %10s %10s %11s %5s %-6s %s\n", "REML", "seed",
            "sd_g", "sd_g2", "max|g|", "ratio", "flat", "warned", "pars"))
tab <- NULL
for (reml in c(TRUE, FALSE)) {
  for (s in 1:20) {
    fit <- quiet(frm(y ~ x + (1 | g) + (1 | g2), data = alias_data(s),
                     REML = reml))
    if (inherits(fit, "error")) {
      cat(reml, s, "error", conditionMessage(fit), "\n")
      next
    }
    i <- sdpos(fit)
    p <- fit$opt$par
    st <- ns$obj_state_save(fit$obj)
    g <- as.numeric(fit$obj$gr(p))
    ns$obj_state_restore(fit$obj, st)
    r <- chk(fit)
    sds <- exp(p[i])
    cat(sprintf("%-5s %4d %10.3g %10.3g %10.3g %11.3g %5s %-6s %s\n", reml, s,
                sds[1], sds[2], max(abs(g)), r$ratio, r$flat,
                length(attr(fit, "warn")) > 0, paste(r$pars, collapse = ";")))
    tab <- rbind(tab, data.frame(reml = reml, seed = s, flat = r$flat,
                                 small = min(sds) / max(sds)))
  }
}
cat("\nflagged by REML:\n")
print(table(REML = tab$reml, flat = tab$flat))
cat("ratio of the smaller sd to the larger, by verdict:\n")
print(aggregate(small ~ reml + flat, tab, function(x) signif(range(x), 3)))

cat("\n== one ML miss: polish the stop, read again\n")
for (s in 1:20) {
  fit <- quiet(frm(y ~ x + (1 | g) + (1 | g2), data = alias_data(s),
                   REML = FALSE))
  if (inherits(fit, "error")) next
  r <- chk(fit)
  if (r$flat) next
  obj <- fit$obj
  st <- ns$obj_state_save(obj)
  p <- fit$opt$par
  cat("seed", s, ": ratio at frm()'s stop", signif(r$ratio, 4), "\n")
  o <- stats::nlminb(p, obj$fn, obj$gr,
                     control = list(rel.tol = 1e-15, x.tol = 1e-15,
                                    iter.max = 2000, eval.max = 4000))
  q <- o$par
  gq <- as.numeric(obj$gr(q))
  H <- ns$cert_flat_jacobian(function(z) as.numeric(obj$gr(z)), q)
  ns$obj_state_restore(obj, st)
  rq <- chk(fit, hess = H)
  cat("  polished: fn change", signif(obj$fn(p) - o$objective, 3),
      " max|g|", signif(max(abs(gq)), 3), " sds",
      signif(exp(q[sdpos(fit)]), 3), " ratio", signif(rq$ratio, 4),
      " flat", rq$flat, "\n")
  ns$obj_state_restore(obj, st)
  break
}

cat("\n== a bilinear alias (s1 * s2) without a prior: ratio and gradient\n")
set.seed(107)
n <- 300
db <- data.frame(x = round(stats::rnorm(n), 3), z = round(stats::rnorm(n), 3))
db$y <- 1 + 0.5 * db$x + 0.4 * db$z + stats::rnorm(n)
fb <- bf(y ~ b0 + s1 * s2 * z + b1 * x, b0 + s1 + s2 + b1 ~ 1, nl = TRUE)
fit <- quiet(frm(fb, data = db))
if (!inherits(fit, "error")) {
  cat("warnings:", attr(fit, "warn"), "\n")
  obj <- fit$obj
  p <- fit$opt$par
  r0 <- chk(fit)
  st <- ns$obj_state_save(obj)
  cat("names", paste(ns$cert_flat_names(fit), collapse = ","), "\n")
  cat(sprintf("frm()'s stop: max|g| %.3g ratio %.4g flat %s pars %s\n",
              max(abs(obj$gr(p))), r0$ratio, r0$flat,
              paste(r0$pars, collapse = ";")))
  # stops of nlminb at looser and tighter tolerances from the same start
  for (tol in c(1e-4, 1e-6, 1e-8, 1e-10, 1e-14)) {
    o <- stats::nlminb(obj$par, obj$fn, obj$gr,
                       control = list(rel.tol = tol, iter.max = 2000,
                                      eval.max = 4000))
    rr <- chk(fit, hess = obj$he(o$par))
    cat(sprintf("  nlminb rel.tol %.0e: max|g| %.3g ratio %.4g flat %s\n",
                tol, max(abs(obj$gr(o$par))), rr$ratio, rr$flat))
  }
  ns$obj_state_restore(obj, st)
} else cat("bilinear fit error:", conditionMessage(fit), "\n")
cat("\nPROBE2 DONE\n")
