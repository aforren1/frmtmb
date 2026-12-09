# Reviewer (d089 dcond): check that the MEDIUM case's fit stops short
# (dev/dcond-rev-axisgap.R found a gain of 0.047 to 0.066 nats): the
# objective along tau_raw_1 alone, on a grid out to 2e4, with the inner
# problem started afresh at each point (last.par.best reset), on draws
# k = 0 (silent) and k = 1 (warned). Also the nocenter arm's objective.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
options(width = 200)
gap_data <- function(k) {
  set.seed(7)
  d <- data.frame(x = stats::runif(300, 1, 2),
                  g = factor(rep(seq_len(30), length.out = 300)),
                  z = stats::rnorm(300))
  u <- stats::rnorm(30, 0, 0.5)[d$g]
  s <- stats::rnorm(30, 0, 0.1)[d$g]
  d$v <- 2000 + 3 * d$z
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u + s * d$z) + stats::rlogis(300),
                     c(-Inf, 0, 0.8, Inf), labels = c("lo", "mid", "hi")),
                 ordered = TRUE)
  d$x <- d$x * (1 + 2e-15 * k)
  for (j in 1:7) d[[paste0("x", j)]] <- d$x^j
  d
}
fml <- yc ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 + v | g)
for (k in c(0L, 1L)) {
  d <- gap_data(k)
  fit <- suppressWarnings(suppressMessages(
    frm(fml, family = cumulative(), data = d, REML = TRUE)))
  obj <- fit$obj; p0 <- fit$opt$par
  j <- which(names(p0) == "tau_raw")[1L]
  init_full <- obj$env$par
  fresh <- function(p) {
    # inner problem from its initial values, not from the last solve
    obj$env$last.par.best <- init_full
    obj$env$last.par <- init_full
    as.numeric(obj$fn(p))
  }
  f0 <- fresh(p0)
  cat(sprintf("\nk = %d  reported objective %.10f (fresh inner %.10f), tau_raw_1 %.6f\n",
              k, fit$opt$objective, f0, p0[j]))
  for (dl in c(1, 10, 100, 1000, 3000, 6000, 9300, 12000, 20000)) {
    p <- p0; p[j] <- p[j] + dl
    a <- as.numeric(obj$fn(p)); b <- fresh(p)
    g <- as.numeric(obj$gr(p))
    cat(sprintf("  tau_raw_1 + %6g: objective drop %.6e (fresh inner %.6e)  d/dtau %.3e\n",
                dl, f0 - a, f0 - b, g[j]))
  }
  o1 <- stats::optimize(function(t) { p <- p0; p[j] <- t; fresh(p) },
                        p0[j] + c(-1, 3e4), tol = 1e-6)
  cat(sprintf("  1-D optimum along tau_raw_1 (others held): +%.1f, drop %.6e nats\n",
              o1$minimum - p0[j], f0 - o1$objective))
  ns <- asNamespace("frmtmb")
  orb <- get("outer_re_basis", envir = ns)
  assignInNamespace("outer_re_basis", function(fit) NULL, "frmtmb")
  fn2 <- suppressWarnings(suppressMessages(
    frm(fml, family = cumulative(), data = d, REML = TRUE)))
  assignInNamespace("outer_re_basis", orb, "frmtmb")
  cat(sprintf("  nocenter arm: objective %.10f, tau_raw_1 %.6f, tau SE %s\n",
              fn2$opt$objective, fn2$opt$par[j],
              paste(signif(suppressWarnings(sqrt(diag(vcov(fn2))))[8:9], 4), collapse = ",")))
  st <- par_template(fit); st$tau_raw[1] <- o1$minimum
  r <- tryCatch({
    w <- character(0)
    f3 <- withCallingHandlers(
      frm(fml, family = cumulative(), data = d, REML = TRUE, start = st,
          control = frmtmb_control(autoscale = FALSE)),
      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") },
      message = function(c) invokeRestart("muffleMessage"))
    sprintf("objective %.10f (gain over default %.4e), tau_raw_1 %.2f, SEs lost %d, warnings %d",
            f3$opt$objective, fit$opt$objective - f3$opt$objective, f3$opt$par[j],
            sum(!is.finite(suppressWarnings(sqrt(diag(vcov(f3)))))), length(w))
  }, error = function(e) paste("error:", conditionMessage(e)))
  cat("  refit from the 1-D optimum, autoscale = FALSE:", r, "\n")
}
cat("DONE\n")
