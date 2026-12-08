# Review of lane silent3: the alias lift (joint_cov_lift_alias()).
#   Rscript dev/reviews/silent3-rv-alias.R <before|after>
# 1. exact alias, seeds the sdreport does not flag (2, 4, 7): theta SEs,
#    curvature along the split, and the (1 | g) SE.
# 2. near aliases (one row moved, two levels merged, 5 rows moved): SEs and
#    warnings in both arms.
# 3. a fit saved by the before arm read by the after arm; update().
arm <- commandArgs(trailingOnly = TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "after") libs <- c("C:/Users/adf44/source/r/wt-silent3-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "arm", arm, "\n")
out <- "C:/Users/adf44/source/r/frmtmb-wt-silent3/dev/reviews/silent3-rv-out"
run <- function(expr) {
  w <- character()
  v <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, class(c)[1])
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
adata <- function(seed, variant = "exact") {
  set.seed(seed)
  n <- 300L
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(1:30, length.out = n)))
  gi <- as.integer(d$g)
  if (variant == "one_row") gi[1] <- 2L
  if (variant == "merge2") gi[gi == 30L] <- 29L
  if (variant == "five_rows") gi[c(1, 50, 100, 150, 200)] <-
    gi[c(2, 51, 101, 151, 201)]
  d$g2 <- factor(paste0("h", gi))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(30L, 0, 0.7)[d$g] +
    stats::rnorm(n, 0, 0.5)
  d
}
f4 <- function(x) paste(format(x, digits = 4), collapse = " ")
report <- function(tag, fit, d) {
  sdr <- frmtmb:::sdr_of(fit)
  one <- run(fitted(fit, newdata = d[1:4, ], re_formula = ~ (1 | g)))
  both <- run(fitted(fit, newdata = d[1:4, ]))
  cat(sprintf("%s: theta %s lost %d | (1|g) SE %s W[%s] | both SE %s W[%s]\n",
              tag, f4(fit$estimates$theta), length(sdr$se_lost),
              f4(one$v[, "Est.Error"]), paste(one$w, collapse = ","),
              f4(both$v[, "Est.Error"]), paste(both$w, collapse = ",")))
}
# 1. exact alias, unflagged seeds
for (seed in c(2, 4, 7, 1)) {
  d <- adata(seed)
  fit <- run(frm(y ~ x + (1 | g) + (1 | g2), data = d))$v
  report(paste("exact seed", seed), fit, d)
  # the curvature along the split, against the other outer directions
  H <- optimHess(fit$opt$par, fit$obj$fn, fit$obj$gr)
  th <- which(names(fit$opt$par) == "theta")
  u <- numeric(length(fit$opt$par))
  u[th] <- c(-1, 1) / sqrt(2)
  ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
  cat(sprintf(paste("  curvature along split %.3g; Hessian eigenvalues %s;",
                    "grad theta %s; summary theta SE %s\n"),
              drop(t(u) %*% H %*% u), f4(ev), f4(fit$obj$gr(fit$opt$par)[th]),
              f4(sqrt(pmax(diag(solve(H)), 0))[th])))
  if (seed == 1 && arm == "before") saveRDS(fit, file.path(out, "alias-s1.rds"))
}
# 2. near aliases
for (variant in c("one_row", "merge2", "five_rows")) {
  for (seed in c(1, 3, 5)) {
    d <- adata(seed, variant)
    fit <- run(frm(y ~ x + (1 | g) + (1 | g2), data = d))
    cat("  fit W[", paste(fit$w, collapse = ","), "]\n", sep = "")
    report(paste(variant, "seed", seed), fit$v, d)
  }
}
# 3. old fit, update()
if (arm == "after") {
  old <- readRDS(file.path(out, "alias-s1.rds"))
  d <- adata(1)
  r <- tryCatch({
    report("readRDS before-arm fit seed 1", old, d)
    "ok"
  }, error = function(e) conditionMessage(e))
  cat("readRDS:", r, "\n")
  fit <- run(frm(y ~ x + (1 | g) + (1 | g2), data = d))$v
  up <- tryCatch(run(update(fit, data = d))$v, error = function(e) e)
  if (inherits(up, "error")) cat("update error:", conditionMessage(up), "\n") else
    report("update() seed 1", up, d)
  pr <- run(predict(fit, newdata = d[1:4, ], re_formula = ~ (1 | g)))
  cat("predict (1|g) draws: Estimate", f4(pr$v[, "Estimate"]), "W[",
      paste(pr$w, collapse = ","), "]\n")
  # a REML fit of the same seed
  fr <- run(frm(y ~ x + (1 | g) + (1 | g2), data = d, REML = TRUE))$v
  report("REML seed 1", fr, d)
}
cat("DONE\n")
