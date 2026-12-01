# Review of lane parity3: Est.Error of the blocks that do not read b
# position by position (exact and approximate gp(), rr()), a latent
# residual beside a group term (sparse joint covariance), a lost standard
# error, and frm_multiple() pooling. Arms:
#   P3R_ARM=base  rellib-r23: attr(ranef(condVar = TRUE), "condSD")
#   P3R_ARM=lane  the lane build: ranef()[, "Est.Error", ]
# Each arm saves its values; the lane arm compares with the base arm's.
#   P3R_ARM=base Rscript dev/reviews/parity3-review-special.R
#   P3R_ARM=lane Rscript dev/reviews/parity3-review-special.R
arm <- Sys.getenv("P3R_ARM", "lane")
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-parity3-lib"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "frmtmb from", dirname(system.file(package = "frmtmb")), "\n")
here <- "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev/reviews"
set.seed(31)
n <- 120
g <- factor(rep(sprintf("g%02d", 1:12), each = 10))
x <- runif(n, 0, 4)
z <- rnorm(n)
w <- rnorm(n)
t <- rep(1:10, 12)
u <- rnorm(12, 0, 0.6)[g]
l <- rnorm(12)
y <- sin(1.5 * x) + 0.3 * z + u + l[g] * (0.5 * z + 0.3 * w) +
  rnorm(n, 0, 0.4)
cnt <- rpois(n, exp(0.3 + 0.4 * z + u))
dd <- data.frame(y, x, z, w, g, t, cnt)
mods <- list(
  gp_exact = list(f = bf(y ~ z + gp(x)), fam = gaussian()),
  gp_approx = list(f = bf(y ~ z + gp(x, k = 12)), fam = gaussian()),
  rr = list(f = bf(y ~ x + rr(0 + z + w | g, d = 1)), fam = gaussian()),
  latres = list(f = bf(cnt ~ z + (1 | g) + ar(t, g, cov = TRUE)),
                fam = poisson())
)
quiet <- function(e) {
  ws <- character()
  v <- withCallingHandlers(tryCatch(e, error = function(c) c),
    warning = function(w) {
      ws <<- c(ws, paste0("[", class(w)[1], "] ",
                          substr(conditionMessage(w), 1, 150)))
      invokeRestart("muffleWarning")
    })
  list(v = v, ws = ws)
}
out <- list()
for (nm in names(mods)) {
  m <- mods[[nm]]
  f <- quiet(frm(m$f, family = m$fam, data = dd))
  if (inherits(f$v, "error")) {
    cat(nm, "FIT ERROR", conditionMessage(f$v), "\n")
    next
  }
  fit <- f$v
  cat("\n##", nm, " logLik", format(as.numeric(logLik(fit)), digits = 10),
      "\n")
  r <- if (arm == "base") quiet(ranef(fit, condVar = TRUE)) else
    quiet(ranef(fit))
  for (w in r$ws) cat("  ranef warning:", w, "\n")
  if (inherits(r$v, "error")) {
    cat("  ranef ERROR", conditionMessage(r$v), "\n")
    next
  }
  vals <- lapply(seq_along(r$v), function(i) {
    A <- unclass(r$v)[[i]]
    if (arm == "base") {
      list(est = unclass(A)[, , drop = FALSE], sd = attr(A, "condSD"))
    } else {
      list(est = A[, "Estimate", , drop = TRUE],
           sd = A[, "Est.Error", , drop = TRUE])
    }
  })
  names(vals) <- names(r$v)
  out[[nm]] <- vals
  for (k in names(vals)) {
    cat(sprintf("  $%s  n %d  sd range %s  NA/NaN %d\n", k,
                length(vals[[k]]$est),
                paste(format(range(vals[[k]]$sd, na.rm = TRUE), digits = 5),
                      collapse = " to "),
                sum(!is.finite(vals[[k]]$sd))))
  }
  if (arm == "lane") {
    cf <- quiet(coef(fit))
    for (w in cf$ws) cat("  coef warning:", w, "\n")
    if (inherits(cf$v, "error")) cat("  coef ERROR", conditionMessage(cf$v),
                                     "\n") else
      cat("  coef entries:", paste(names(cf$v), vapply(cf$v, function(a)
        paste(dim(a), collapse = "x"), ""), collapse = "; "), "\n")
  }
}
saveRDS(out, file.path(here, paste0("parity3-review-special-", arm, ".rds")))
if (arm == "lane") {
  bf_ <- file.path(here, "parity3-review-special-base.rds")
  if (file.exists(bf_)) {
    b <- readRDS(bf_)
    cat("\n## lane Est.Error over base condSD (same fit, same data)\n")
    for (nm in names(out)) for (k in names(out[[nm]])) {
      ls <- as.numeric(out[[nm]][[k]]$sd)
      bs <- as.numeric(b[[nm]][[k]]$sd)
      le <- as.numeric(out[[nm]][[k]]$est)
      be <- as.numeric(b[[nm]][[k]]$est)
      cat(sprintf("  %-10s $%-6s est max rel %.2e  sd ratio %s  base NA %d\n",
                  nm, k, max(abs(le - be) / pmax(abs(be), 1e-12)),
                  if (length(bs) == length(ls) && any(is.finite(bs))) {
                    paste(format(range(ls / bs, na.rm = TRUE), digits = 8),
                          collapse = " to ")
                  } else "no base condSD",
                  sum(!is.finite(bs))))
    }
  }
}

# ---- a lost standard error: coef() and ranef() NaN where the effect
# moves along the lost direction, and the warning class
if (arm == "lane") {
  set.seed(5)
  d2 <- data.frame(g = factor(rep(1:8, each = 5)), x = rnorm(40))
  d2$y <- 1 + 0.5 * d2$x + rnorm(40)     # no group variance at all
  f2 <- quiet(frm(bf(y ~ x + (1 + x | g)), family = gaussian(), data = d2))
  cat("\n## lost SE fit warnings:\n")
  for (w in f2$ws) cat("  ", w, "\n")
  r2 <- quiet(ranef(f2$v))
  c2 <- quiet(coef(f2$v))
  cat("  ranef warnings:", r2$ws, sep = "\n    ")
  cat("  coef warnings:", c2$ws, sep = "\n    ")
  cat("  ranef Est.Error NaN:", sum(is.nan(r2$v$g[, "Est.Error", ])),
      "of", length(r2$v$g[, "Est.Error", ]), "\n")
  cat("  coef Est.Error NaN:", sum(is.nan(c2$v$g[, "Est.Error", ])),
      "of", length(c2$v$g[, "Est.Error", ]), "\n")
  p2 <- quiet(fitted(f2$v, scale = "linear"))
  cat("  fitted(scale = linear) Est.Error NaN:",
      sum(is.nan(p2$v[, "Est.Error"])), "of", nrow(p2$v), "\n")

  # ---- frm_multiple(): Rubin by hand on one level
  set.seed(9)
  d3 <- data.frame(g = factor(rep(1:10, each = 6)), x = rnorm(60))
  d3$y <- 1 + 0.5 * d3$x + rnorm(10, 0, 0.7)[d3$g] + rnorm(60)
  dl <- lapply(1:4, function(i) {
    di <- d3
    di$y <- di$y + rnorm(60, 0, 0.3)
    di
  })
  fm <- quiet(frm_multiple(bf(y ~ x + (1 | g)), family = gaussian(),
                           data = dl))
  for (w in fm$ws) cat("  multiple warning:", w, "\n")
  if (inherits(fm$v, "error")) {
    cat("frm_multiple ERROR", conditionMessage(fm$v), "\n")
  } else {
    per <- lapply(fm$v$fits, function(f) coef(f)$g)
    pc <- coef(fm$v)$g
    E <- sapply(per, function(a) a[, "Estimate", "Intercept"])
    U <- sapply(per, function(a) a[, "Est.Error", "Intercept"]^2)
    m <- ncol(E)
    tv <- rowMeans(U) + (1 + 1 / m) * apply(E, 1, var)
    cat("  multiple coef: est max rel", format(max(abs(
      pc[, "Estimate", "Intercept"] / rowMeans(E) - 1)), digits = 3),
      "  Est.Error ratio to hand Rubin", paste(format(range(
        pc[, "Est.Error", "Intercept"] / sqrt(tv)), digits = 10),
        collapse = " to "), "\n")
    q <- (pc[, "Q97.5", "Intercept"] - pc[, "Estimate", "Intercept"]) /
      pc[, "Est.Error", "Intercept"]
    cat("  multiple coef: Q97.5 half-width / Est.Error",
        paste(format(range(q), digits = 6), collapse = " to "),
        " (qnorm 1.959964; a t quantile is larger)\n")
  }
}
cat("done\n")
