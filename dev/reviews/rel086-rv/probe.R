# Release review of 0.86.0: probes. One part and one library per process.
#   Rscript dev/reviews/rel086-rv/probe.R <part> <lib>
# Parts:
#   A  installed frmtmb functions against the tree's R/ (rel086)
#   B  CHOLMOD on a matrix that is not positive definite: does a warning
#      escape tryCatch(error = )?
#   C  gp() beside a random slope (slpw designs of lane drawlaw): does the
#      draw law narrow, and do gp field draws run on the narrowed draws?
#   D  gp() alone, small designs: any variance-component-only fire?
#   E  cost of re_centered_exact() on a centered fit with many groups
args <- commandArgs(trailingOnly = TRUE)
part <- args[[1]]
lib <- args[[2]]
.libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    as.character(packageVersion("frmtmb")), "part", part, "\n")
ns <- asNamespace("frmtmb")
tree <- "C:/Users/adf44/source/r/frmtmb-wt-rel086"

said <- function(expr) {
  cls <- character(0)
  val <- withCallingHandlers(expr,
    message = function(m) {
      cls <<- c(cls, paste0("M:", class(m)[1L]))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      cls <<- c(cls, paste0("W:", class(w)[1L]))
      invokeRestart("muffleWarning")
    })
  list(value = val, said = cls)
}

if (part == "A") {
  files <- list.files(file.path(tree, "R"), pattern = "[.]R$",
                      full.names = TRUE)
  n <- 0L
  bad <- character(0)
  for (f in files) {
    ex <- parse(f, keep.source = FALSE)
    for (e in ex) {
      if (!is.call(e) || !(identical(e[[1]], as.name("<-")) ||
                           identical(e[[1]], as.name("=")))) next
      if (!is.name(e[[2]])) next
      rhs <- e[[3]]
      if (!is.call(rhs) || !identical(rhs[[1]], as.name("function"))) next
      nm <- as.character(e[[2]])
      fn <- eval(rhs, ns)
      n <- n + 1L
      inst <- get0(nm, envir = ns, inherits = FALSE)
      same <- is.function(inst) &&
        identical(deparse(body(inst)), deparse(body(fn))) &&
        identical(deparse(formals(inst)), deparse(formals(fn)))
      if (!same) bad <- c(bad, paste0(basename(f), ":", nm))
    }
  }
  cat("A functions", n, "differ", length(bad), "\n")
  if (length(bad)) cat("A differ:", bad, sep = "\n  ")
}

if (part == "B") {
  Q <- Matrix::Matrix(matrix(c(1, 2, 2, 1), 2), sparse = TRUE)
  Q <- methods::as(Q, "CsparseMatrix")
  r <- said(tryCatch(Matrix::Cholesky(Q, LDL = FALSE),
                     error = function(e) "ERROR caught"))
  cat("B Matrix", as.character(packageVersion("Matrix")), "| value",
      if (is.character(r$value)) r$value else class(r$value),
      "| escaped", if (length(r$said)) r$said else "none", "\n")
  # the same through re_cov_ctx()'s own form for a fit that is not
  # centered: tryCatch(..., error = function(e) NULL)
  r2 <- said(tryCatch(Matrix::Cholesky(Q, LDL = FALSE),
                      error = function(e) NULL))
  cat("B re_cov_ctx form: value", if (is.null(r2$value)) "NULL" else "L",
      "| escaped", if (length(r2$said)) r2$said else "none", "\n")
}

slp_gp <- function(seed, gpeff = 15) {
  # lane drawlaw's slpw generator (dev/reviews/drawdir-review-survey.R)
  # with a covariate w on 12 positions and a smooth effect of it
  set.seed(seed)
  d <- expand.grid(Days = 0:9, Subject = factor(1:18))
  ss <- 2
  S <- matrix(c(24.74^2, 0.066 * 24.74 * ss, 0.066 * 24.74 * ss, ss^2), 2)
  U <- matrix(stats::rnorm(36), 18) %*% chol(S)
  mu <- 251.4 + 10.47 * d$Days + U[d$Subject, 1] + U[d$Subject, 2] * d$Days
  d$Reaction <- mu + stats::rnorm(nrow(d), 0, 25.59)
  set.seed(1000 + seed)
  d$w <- sample(seq(0, 1, length.out = 12), nrow(d), replace = TRUE)
  d$Reaction <- d$Reaction + gpeff * sin(2 * pi * d$w)
  d
}

drawline <- function(lab, fit, nd = 400L) {
  t0 <- proc.time()[["elapsed"]]
  set.seed(1)
  p <- tryCatch(said(predict(fit, ndraws = nd, summary = FALSE)),
                error = function(e) list(value = NULL,
                                         said = paste0("E:", conditionMessage(e))))
  t1 <- proc.time()[["elapsed"]] - t0
  chk <- if (is.environment(fit$cache)) fit$cache[["draw_check"]]
  dl <- if (is.environment(fit$cache)) fit$cache[["draw_dir_law"]]
  pool <- is.environment(fit$cache) && !is.null(fit$cache[["draw_pool"]])
  v <- p$value
  fin <- if (is.null(v)) NA else all(is.finite(v))
  m <- if (is.null(v)) NA else mean(abs(colMeans(v) - fitted(fit)[, 1]))
  cat(sprintf("%s | predict %.1f s | %s | fire %s warn_only %s dir %s (%s) | maps %s | pool %s | finite %s | mean|pm - fitted| %.4g\n",
              lab, t1, paste(unique(p$said), collapse = ","),
              chk$fire, chk$warn_only, format(chk$dir, digits = 4),
              chk$dir_par, if (is.list(dl)) length(dl) else "-", pool,
              fin, m))
  invisible(p$value)
}

if (part == "C") {
  for (seed in c(12, 14, 15, 18, 1:11, 13, 16, 17, 19, 20)) {
    d <- slp_gp(seed)
    f <- said(frm(bf(Reaction ~ Days + gp(w) + (Days | Subject)), data = d))
    fit <- f$value
    gpb <- length(frmtmb:::gp_drawn_b(fit))
    drawline(sprintf("C slpw+gp:%d code %s fit %s gp_b %d", seed,
                     fit$opt$convergence,
                     paste(unique(f$said), collapse = ",") , gpb), fit)
  }
}

if (part == "D") {
  des <- list(
    g16 = function(s) {
      set.seed(s)
      x <- 1:16
      list(fo = bf(y ~ gp(x)), fam = gaussian(),
           d = data.frame(x = x, y = sin(x / 2) + stats::rnorm(16, 0, 0.5)))
    },
    g10r2 = function(s) {
      set.seed(s)
      x <- rep(1:10, 2)
      list(fo = bf(y ~ gp(x)), fam = gaussian(),
           d = data.frame(x = x, y = 0.6 * sin(x / 1.5) +
                            stats::rnorm(20, 0, 0.6)))
    },
    p20 = function(s) {
      set.seed(s)
      x <- seq(0, 10, length.out = 20)
      list(fo = bf(y ~ gp(x)), fam = poisson(),
           d = data.frame(x = x, y = stats::rpois(20, exp(0.3 + 0.8 *
                                                           sin(x)))))
    },
    b40 = function(s) {
      set.seed(s)
      x <- seq(0, 10, length.out = 40)
      list(fo = bf(y ~ gp(x)), fam = bernoulli(),
           d = data.frame(x = x, y = stats::rbinom(40, 1, plogis(sin(x)))))
    })
  for (nm in names(des)) {
    for (s in 1:10) {
      cs <- des[[nm]](s)
      f <- tryCatch(said(frm(cs$fo, data = cs$d, family = cs$fam)),
                    error = function(e) NULL)
      if (is.null(f)) {
        cat("D", nm, s, "fit error\n")
        next
      }
      drawline(sprintf("D %s:%d code %s fit %s", nm, s,
                       f$value$opt$convergence,
                       paste(unique(f$said), collapse = ",")), f$value, 200L)
    }
  }
}

if (part == "E") {
  for (G in c(500L, 1500L)) {
    set.seed(1)
    g <- factor(rep(seq_len(G), each = 4))
    z <- stats::rnorm(4 * G)
    eta <- 0.5 + stats::rnorm(G, 0, 0.5)[g] +
      stats::rnorm(G, 0, 0.5)[g] * z + 0.3 * z
    d <- data.frame(g = g, x = 2000 + z, y = eta + stats::rnorm(4 * G))
    t0 <- proc.time()[["elapsed"]]
    fit <- said(frm(y ~ x + (1 + x | g), data = d))$value
    t1 <- proc.time()[["elapsed"]]
    sdr <- frmtmb:::sdr_joint_of(fit)
    t2 <- proc.time()[["elapsed"]]
    ce <- frmtmb:::re_centered_exact(fit, sdr)
    t3 <- proc.time()[["elapsed"]]
    ctx <- frmtmb:::re_cov_ctx(fit)
    t4 <- proc.time()[["elapsed"]]
    r <- said(ranef(fit))
    t5 <- proc.time()[["elapsed"]]
    cat(sprintf("E G %d joint %d | fit %.1f s | sdr_joint_of %.2f s | re_centered_exact %s %.3f s | re_cov_ctx route %s %.3f s | ranef %.2f s | %s\n",
                G, nrow(sdr$jointPrecision), t1 - t0, t2 - t1, ce, t3 - t2,
                ctx$route, t4 - t3, t5 - t4,
                paste(unique(r$said), collapse = ",")))
  }
}
cat("PROBE END", part, "\n")
