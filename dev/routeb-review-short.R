# Review of lane routeb: pre-fits stopped short by an optimizer budget or
# a loose tolerance. Does route (b) take a short pre-fit at the boundary
# and silence a fit that is short of lme4's maximum by more than grad_tol?
# Usage: Rscript dev/routeb-review-short.R <lib|r28> <designs> <seeds>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(lme4)
})
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
cond <- function(expr) {
  w <- character(0)
  m <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, class(x)[1])
    invokeRestart("muffleWarning")
  }, message = function(x) {
    m <<- c(m, class(x)[1])
    invokeRestart("muffleMessage")
  })
  list(v = v, w = w, m = m)
}
gen <- function(des, seed) {
  set.seed(seed)
  if (des == "bnd") {
    g <- factor(rep(1:20, each = 15))
    z <- stats::rnorm(300)
    b0 <- stats::rnorm(20, 0, 0.6)
    return(data.frame(g = g, x = 2000 + 3 * z,
      y = 0.5 + b0[g] + 0.5 * b0[g] * z + 0.3 * z + stats::rnorm(300)))
  }
  ng <- 25
  per <- 12
  g <- factor(rep(seq_len(ng), each = per))
  n <- ng * per
  z <- stats::rnorm(n)
  b0 <- stats::rnorm(ng, 0, 0.6)
  data.frame(g = g, x = 1990 + 5 * z,
             y = 1 + b0[g] - 0.7 * b0[g] * z + 0.2 * z + stats::rnorm(n))
}
ctls <- c(lapply(c(3:12, 15, 20, 25, 30), function(k) {
  list(lab = paste0("iter", k), oc = list(iter.max = k, eval.max = 2 * k))
}), lapply(c(1e-7, 1e-6, 1e-5, 1e-4, 1e-3), function(r) {
  list(lab = paste0("rel", r), oc = list(rel.tol = r))
}), lapply(c(1e-6, 1e-5, 1e-4, 1e-3, 1e-2), function(r) {
  list(lab = paste0("x", r), oc = list(x.tol = r))
}))
nbad <- 0L
for (des in strsplit(a[2], ",")[[1]]) for (seed in eval(parse(text = a[3]))) {
  d <- gen(des, seed)
  dz <- d
  dz$x <- (d$x - mean(d$x)) / sd(d$x)
  fo <- if (des == "bnd") y ~ 1 + (1 + x | g) else y ~ x + (1 + x | g)
  ref <- as.numeric(logLik(suppressMessages(lmer(fo, data = dz,
                                                  REML = FALSE))))
  for (cc in ctls) {
    f <- tryCatch(cond(frm(fo, data = d,
                           control = frmtmb_control(optCtrl = cc$oc))),
                  error = function(e) NULL)
    if (is.null(f)) {
      cat(sprintf("%-4s seed %d %-9s ERROR\n", des, seed, cc$lab))
      next
    }
    pp <- f$v$opt$prefit_point
    route <- if (is.null(pp)) "none" else if (isTRUE(pp$boundary)) "BND" else
      "int"
    gap <- ref - as.numeric(logLik(f$v))
    conv <- any(f$w %in% c("frmtmb_conv_code", "frmtmb_conv_gradient"))
    bad <- route == "BND" && !conv && gap > 1e-3
    nbad <- nbad + bad
    cat(sprintf(paste("%-4s seed %d %-9s route %-4s code %s | gap %.3e |",
                      "W [%s] M [%s]%s\n"),
                des, seed, cc$lab, route, f$v$opt$convergence, gap,
                paste(f$w, collapse = ","), paste(f$m, collapse = ","),
                if (bad) " SILENT-SHORT" else ""))
  }
}
cat("silent short boundary-route fits:", nbad, "\n")
cat("END\n")
