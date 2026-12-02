# Reviewer of lane gp, 4991: does the white certificate (gp_exact_white())
# fire where the length scale is short but interior, or where a higher point
# sits between the fit and the gate's edge? Designs (seeds in the log):
#   grid: 30 positions 0..29 (gap 1), an exp_quad field of length scale L,
#         sd 1, 3 rows each, noise 0.3; L near the gate (corr 0.05 at gap 1
#         is L = 0.408)
#   few:  6 positions on 0..10, 5 rows each, iid effect sd 1 or sin(x)
#   tiny: sin(x) on 40 random positions, 3 rows each, from a start at a
#         length scale of 0.001 (a white plateau)
#   iid:  dev/gpselimit-exact.R's iid effect, rep 1 and 2
# Per fit: ll, ls / smallest gap, the largest kernel correlation, the
# certificate, the conditions, the SE of log sdgp and log ls, se kind. Where
# the certificate holds: the profile of the log length scale (others
# optimized by nlminb from the fit) on steps of log(1.15) up to two steps
# past the gate's edge; GAIN is its largest rise over the fit.
# Args: designs (comma) seeds (R expr)
args <- commandArgs(TRUE)
designs <- strsplit(args[1], ",")[[1]]
seeds <- eval(parse(text = args[2]))
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
fitq <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") },
    message = function(c) { w <<- c(w, paste0("M:", class(c)[1])); invokeRestart("muffleMessage") })
  list(fit = f, warn = w)
}
field <- function(xs, L) {
  K <- exp(-outer(xs, xs, "-")^2 / (2 * L^2)) + diag(1e-8, length(xs))
  as.vector(t(chol(K)) %*% rnorm(length(xs)))
}
mkd <- function(des, seed) {
  set.seed(4991000 + seed)
  switch(des,
    grid30 = , grid35 = , grid40 = , grid45 = , grid50 = {
      L <- as.numeric(sub("grid", "", des)) / 100
      xs <- 0:29
      u <- field(xs, L)
      list(d = data.frame(x = rep(xs, each = 3), y = rep(u, each = 3) + 0.3 * rnorm(90)),
           start = NULL)
    },
    few_iid = {
      xs <- seq(0, 10, length.out = 6); u <- rnorm(6)
      list(d = data.frame(x = rep(xs, each = 5), y = rep(u, each = 5) + 0.3 * rnorm(30)),
           start = NULL)
    },
    few_sin = {
      xs <- seq(0, 10, length.out = 6)
      list(d = data.frame(x = rep(xs, each = 5), y = rep(sin(xs), each = 5) + 0.3 * rnorm(30)),
           start = NULL)
    },
    tiny = {
      xs <- sort(runif(40, 0, 10))
      list(d = data.frame(x = rep(xs, each = 3), y = rep(sin(xs), each = 3) + 0.3 * rnorm(120)),
           start = list(theta = c(0, log(1e-3))))
    },
    iid1 = , iid2 = {
      r <- as.integer(sub("iid", "", des))
      xs <- sort(runif(40, 0, 10)); u <- rnorm(40)
      list(d = data.frame(x = rep(xs, each = r), y = rep(u, each = r) + 0.3 * rnorm(40 * r)),
           start = NULL)
    })
}
for (des in designs) for (seed in seeds) {
  m <- mkd(des, seed)
  a <- list(bf(y ~ gp(x)), data = m$d, family = gaussian())
  if (!is.null(m$start)) a$start <- m$start
  r <- do.call(fitq, a)
  f <- r$fit
  if (inherits(f, "error")) { cat("WHITE", des, seed, "ERROR", conditionMessage(f), "\n"); next }
  bk <- Filter(function(b) identical(b$covstruct, "gp"), f$frame$re_blocks)[[1]]
  th <- f$estimates$theta[bk$theta_idx]
  xs <- sort(unique(m$d$x)); mg <- min(diff(xs))
  K <- ns$gp_corr(th, bk); D2 <- Reduce(`+`, bk$aux_D2)
  mc <- max(abs(K[D2 > 0]))
  se <- tryCatch(suppressWarnings(sqrt(diag(vcov(f, full = TRUE)))), error = function(e) NA)
  cert <- ns$gp_exact_white(f, bk)
  kind <- f$cache$se_boundary_kind
  ls <- exp(th[2]) # data units
  cat(sprintf(paste("WHITE %s %d | ll %.6f code %d | ls %.4g ls/gap %.3g maxcorr %.3g",
                    "| cert %d short %d | cond [%s] | se %s | kind [%s]\n"),
              des, seed, as.numeric(logLik(f)), f$opt$convergence, ls, ls / mg, mc,
              isTRUE(cert), isTRUE(attr(cert, "short")), paste(r$warn, collapse = ","),
              paste(sprintf("%.3g", tail(se, 2)), collapse = ","),
              paste(paste0(names(kind), "=", kind), collapse = ",")))
  if (isTRUE(cert) || des == "tiny") {
    om <- ns$outer_par_map(f)
    thpos <- which(om$comp == "theta")
    pos <- thpos[bk$theta_idx]
    p <- f$opt$par; obj <- f$obj
    f0 <- obj$fn(p)
    j <- pos[2]
    best <- 0; bt <- NA; q <- p; t <- 0; past <- 0
    while (past < 2 && t < 30 * log(1.15)) {
      t <- t + log(1.15)
      q[j] <- p[j] + t
      fn <- function(v) { qq <- q; qq[-j] <- v; r <- tryCatch(obj$fn(qq), error = function(e) NaN); if (is.finite(r)) r else NaN }
      gr <- function(v) { qq <- q; qq[-j] <- v; g <- tryCatch(obj$gr(qq), error = function(e) NULL); if (is.null(g)) rep(NaN, length(v)) else as.numeric(g)[-j] }
      o <- tryCatch(nlminb(q[-j], fn, gr), error = function(e) NULL)
      if (!is.null(o) && is.finite(o$objective)) {
        q[-j] <- o$par
        if (f0 - o$objective > best) { best <- f0 - o$objective; bt <- t }
      }
      thq <- th; thq[2] <- th[2] + t
      if (!ns$gp_exact_white_gate(bk, thq)) past <- past + 1
    }
    cat(sprintf("  PROFILE %s %d | GAIN %.3e at dlogls %.3g (ls/gap %.3g) | scanned to dlogls %.3g\n",
                des, seed, best, bt, exp(th[2] + bt) / mg, t))
  }
  flush.console()
}
cat("DONE\n")
