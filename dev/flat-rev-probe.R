# Reviewer of lane flat: defect probes of cert_flat_check() outside the
# corpus draws. Library: wt-flat-lib over rellib-r29.
#   Rscript dev/flat-rev-probe.R
# Sections print "== <name>" and end "PROBE DONE".
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"),
    " pid", Sys.getpid(), "\n")
ns <- asNamespace("frmtmb")
chk <- ns$cert_flat_check
show <- function(lbl, r) {
  if (inherits(r, "error")) {
    cat(sprintf("%-44s ERROR %s\n", lbl, conditionMessage(r)))
    return(invisible())
  }
  cat(sprintf("%-44s run %s ratio %-12.4g flat %s src %s pars [%s] %.3fs\n",
              lbl, r$run, r$ratio, r$flat, r$source,
              paste(r$pars, collapse = ";"), r$seconds))
}
cap <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(x) {
      w <<- c(w, conditionMessage(x))
      invokeRestart("muffleWarning")
    },
    message = function(x) invokeRestart("muffleMessage"))
  attr(v, "warn") <- w
  v
}
sec <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  v <- expr
  list(v = v, s = proc.time()[["elapsed"]] - t0)
}

cat("\n== TMB inner start\n")
print(formals(TMB::MakeADFun)$random.start)

alias_data <- function(seed = 1) {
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
d <- alias_data()

cat("\n== quadrature and importance (no corpus case uses them)\n")
for (q in list(list(lbl = "alias, quadrature = TRUE",
                    f = function() frm(y ~ x + (1 | g) + (1 | g2), data = d,
                                       quadrature = TRUE)),
               list(lbl = "one term, quadrature = TRUE",
                    f = function() frm(y ~ x + (1 | g), data = d,
                                       quadrature = TRUE)),
               list(lbl = "alias, importance = 200",
                    f = function() frm(y ~ x + (1 | g) + (1 | g2), data = d,
                                       importance = 200L)),
               list(lbl = "one term, importance = 200",
                    f = function() frm(y ~ x + (1 | g), data = d,
                                       importance = 200L)),
               list(lbl = "alias, Laplace ML",
                    f = function() frm(y ~ x + (1 | g) + (1 | g2), data = d)))) {
  fit <- cap(q$f())
  if (inherits(fit, "error")) {
    cat(q$lbl, "fit error:", conditionMessage(fit), "\n")
    next
  }
  cat(q$lbl, ": np", length(fit$opt$par), " nre", length(fit$obj$env$random),
      " he", is.function(fit$obj$he), " warnings", length(attr(fit, "warn")),
      "\n")
  r <- cap(chk(fit))
  show(q$lbl, r)
  if (length(attr(r, "warn"))) cat("  check warned:", attr(r, "warn"), "\n")
}

cat("\n== a coordinate the likelihood does not read (zero column), and a copy\n")
set.seed(3)
dz <- data.frame(x = stats::rnorm(200))
dz$y <- 1 + 0.5 * dz$x + stats::rnorm(200)
dz$z0 <- 0
dz$x2 <- 2 * dz$x
for (fo in list(y ~ x + z0, y ~ x + x2)) {
  fit <- cap(frm(fo, data = dz))
  if (inherits(fit, "error")) {
    cat(deparse(fo), "fit error:", conditionMessage(fit), "\n")
    next
  }
  cat(deparse(fo), ": np", length(fit$opt$par), "names",
      paste(ns$cert_flat_names(fit), collapse = ","), " warnings:",
      substr(paste(attr(fit, "warn"), collapse = " | "), 1, 200), "\n")
  H <- fit$obj$he(fit$opt$par)
  cat("  diag(H):", format(diag(H), digits = 4), "\n")
  show(deparse(fo), chk(fit))
}
# a poisson random-intercept model with an all-zero column: Richardson
set.seed(3)
dp <- data.frame(x = stats::rnorm(300), g = factor(rep(1:30, 10)))
dp$y <- stats::rpois(300, exp(0.3 + 0.4 * dp$x + stats::rnorm(30, 0, 0.5)[dp$g]))
dp$z0 <- 0
fit <- cap(frm(y ~ x + z0 + (1 | g), data = dp, family = poisson()))
if (!inherits(fit, "error")) {
  cat("poisson RE + zero column: np", length(fit$opt$par), "\n")
  show("poisson RE + zero column", chk(fit))
} else cat("poisson RE + zero column fit error:", conditionMessage(fit), "\n")

cat("\n== a constant dpar (map) beside the alias: names aligned?\n")
fit <- cap(frm(bf(y ~ x + (1 | g) + (1 | g2), nu = 4), data = d,
               family = student()))
if (!inherits(fit, "error")) {
  nm <- ns$cert_flat_names(fit)
  cat("np", length(fit$opt$par), " names", length(nm), ":",
      paste(nm, collapse = ","), "\n")
  show("student nu = 4, alias", chk(fit))
} else cat("fit error:", conditionMessage(fit), "\n")
fit <- cap(frm(bf(y ~ x + (1 | g) + (1 | g2), sigma ~ x), data = d))
if (!inherits(fit, "error")) {
  nm <- ns$cert_flat_names(fit)
  cat("np", length(fit$opt$par), " names", length(nm), ":",
      paste(nm, collapse = ","), "\n")
  show("sigma ~ x, alias", chk(fit))
}

cat("\n== priors on the aliased sds\n")
for (pr in c("normal(0, 1)", "student_t(3, 0, 2.5)", "normal(0, 100)")) {
  fit <- cap(frm(y ~ x + (1 | g) + (1 | g2), data = d, REML = TRUE,
                 prior = set_prior(pr, class = "sd")))
  if (inherits(fit, "error")) {
    cat(pr, "fit error:", conditionMessage(fit), "\n")
    next
  }
  show(paste("prior", pr, "on sd"), chk(fit))
}

cat("\n== supplied Hessians\n")
fit <- frm(y ~ x, data = d)
np <- length(fit$opt$par)
H <- fit$obj$he(fit$opt$par)
show("negative diagonal", chk(fit, hess = -diag(np)))
show("indefinite, diag 1", chk(fit, hess = {
  A <- diag(np); A[1, 2] <- A[2, 1] <- 2; A
}))
show("integer storage", chk(fit, hess = matrix(as.integer(round(H)), np)))
if (requireNamespace("Matrix", quietly = TRUE)) {
  show("Matrix::Matrix(H)", chk(fit, hess = Matrix::Matrix(H)))
}
show("NA_real_ entries", chk(fit, hess = matrix(NA_real_, np, np)))
show("H with Inf", chk(fit, hess = replace(H, 2, Inf)))
show("H * 1e300 (overflow in eigen?)", chk(fit, hess = H * 1e300))
show("H * 1e-300", chk(fit, hess = H * 1e-300))

cat("\n== the bilinear alias: ratio against the stop's gradient\n")
# products s1 * s2 alias one direction; at a stop with outer gradient g
# the small eigenvalue of the product block is first order in g
set.seed(107)
n <- 300
db <- data.frame(x = round(stats::rnorm(n), 3), z = round(stats::rnorm(n), 3))
db$y <- 1 + 0.5 * db$x + 0.4 * db$z + stats::rnorm(n)
fb <- bf(y ~ b0 + s1 * s2 * z + b1 * x, b0 + s1 + s2 + b1 ~ 1, nl = TRUE)
fit <- cap(frm(fb, data = db, prior = c(set_prior("normal(0, 10)", nlpar = "s1"),
                                        set_prior("normal(0, 10)", nlpar = "s2"))))
if (!inherits(fit, "error")) {
  p <- fit$opt$par
  g <- as.numeric(fit$obj$gr(p))
  r0 <- chk(fit)
  show("bilinear, frm()'s stop", r0)
  cat("  max |g| at the stop", format(max(abs(g)), digits = 3), "\n")
  obj <- fit$obj
  st <- ns$obj_state_save(obj)
  # move the point along the gradient by small steps: how does the ratio
  # track |g|?
  for (eps in c(1e-6, 1e-5, 1e-4, 1e-3)) {
    q <- p
    q[] <- p + eps * c(0, 1, 0, 0)[seq_along(p)]
    H <- obj$he(q)
    gq <- as.numeric(obj$gr(q))
    rr <- chk(fit, hess = H)
    cat(sprintf("  s1 moved by %.0e: max|g| %.3g ratio %.4g flat %s\n",
                eps, max(abs(gq)), rr$ratio, rr$flat))
  }
  ns$obj_state_restore(obj, st)
} else cat("bilinear fit error:", conditionMessage(fit), "\n")

cat("\n== cost on a wide random-effect fit (ML, many fixed effects)\n")
for (pk in c(10L, 40L)) {
  set.seed(9)
  n <- 4000
  X <- matrix(stats::rnorm(n * pk), n, pk)
  colnames(X) <- paste0("v", seq_len(pk))
  dw <- data.frame(X, g = factor(sample(1:200, n, TRUE)))
  dw$y <- stats::rpois(n, exp(0.2 + X %*% rep(0.05, pk) +
                                stats::rnorm(200, 0, 0.4)[dw$g]))
  fo <- stats::as.formula(paste("y ~", paste(colnames(X), collapse = " + "),
                                "+ (1 | g)"))
  f1 <- sec(frm(fo, data = dw, family = poisson()))
  c1 <- sec(chk(f1$v))
  cat(sprintf("p = %d: np %d frm %.2fs check %.2fs (%.2f x frm) flat %s ratio %.3g\n",
              pk, length(f1$v$opt$par), f1$s, c1$s, c1$s / f1$s, c1$v$flat,
              c1$v$ratio))
}

cat("\n== the fit's methods after the check (two identical fits)\n")
fa <- frm(y ~ x + (1 | g), data = d)
fb2 <- frm(y ~ x + (1 | g), data = d)
invisible(chk(fb2))
sa <- summary(fa)
sb <- summary(fb2)
cat("summary fixed identical:", identical(sa$fixed, sb$fixed),
    " ranef identical:", identical(ranef(fa), ranef(fb2)),
    " vcov identical:", identical(vcov(fa), vcov(fb2)), "\n")

cat("\nPROBE DONE\n")
