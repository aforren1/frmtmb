# Lane aldglobal2, fix round (review HIGH 2, MEDIUM 3 and 5): why the
# quantile model's search does not settle on skewed errors. Runs the
# worktree's ald_qmodel_search() (sourced over the installed namespace)
# on the review's capfreq data (class, seed) or on design E seed s with a
# given box, to a cap of `lps` linear programs, and prints the best point
# and the regions still open: kind, bound above the best, base vertices
# and directions.
#   Rscript dev/aldglobal2-skewdiag.R <class|E> <seed> <lps> [box]
a <- commandArgs(TRUE)
cl <- a[1]
s <- as.integer(a[2])
lps <- as.numeric(a[3])
lib_arg <- "lane"
source("dev/aldglobal2-common.R")
wt <- new.env(parent = ns)
for (f in c("R/ald-fixed.R", "R/ald-qmodel.R")) sys.source(f, envir = wt)
if (length(a) >= 4) assign("ald_qm_box", as.numeric(a[4]), envir = wt)
# keep the open regions when the cap stops the search
src <- paste(deparse(wt$ald_qmodel_search, control = "all"), collapse = "\n")
src <- sub("return(fail(capped = TRUE))",
           "return(c(fail(capped = TRUE), list(regs = acc$regs, best = acc$best)))",
           src, fixed = TRUE)
srch <- eval(parse(text = src))
environment(srch) <- wt
n <- 200
if (cl == "E") {
  d <- make_E(s, n)
} else {
  set.seed(70000 + 100 * match(cl, c("gauss", "exp", "lnorm", "t3", "zout",
                                     "chisq")) + s)
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  e <- switch(cl, gauss = rnorm(n), exp = rexp(n), lnorm = exp(rnorm(n)),
              t3 = rt(n, 3), zout = rnorm(n), chisq = rchisq(n, 3))
  if (cl == "zout") d$z[n] <- 50
  d$y <- 1 + 0.5 * d$x + e
}
options(frmtmb.ald_scale_work = lps * n)
f <- suppressWarnings(frm(bf(y ~ x, quantile ~ z), family = asym_laplace(),
                          data = d))
q <- as.numeric(ns$eval_dpars(f, b = NULL)$y$quantile)
eta <- qlogis(q)
lam <- (d$z - min(d$z)) / diff(range(d$z))
blk <- list(X = cbind(1, d$x), y = d$y, w = rep(1, n))
qa0 <- eta[which.min(d$z)]; qb0 <- eta[which.max(d$z)]
cat(sprintf("fit: ll %.8f qa %.3f qb %.3f (z range %.2f to %.2f)\n",
            as.numeric(logLik(f)), qa0, qb0, min(d$z), max(d$z)))
t0 <- proc.time()[["elapsed"]]
sr <- srch(blk, list(lam = lam), qa0, qb0, unname(f$opt$par[1:2]), 2e-5)
cat(sprintf("search: proved %s capped %s evals %d time %.1f\n", sr$proved,
            isTRUE(sr$capped), sr$evals, proc.time()[["elapsed"]] - t0))
b <- sr$best %||% sr
cat(sprintf("best: value %.8f at qa %.4f qb %.4f (above fit %.4f)\n",
            b$value, b$qa, b$qb, b$value - as.numeric(logLik(f))))
if (!is.null(sr$regs)) {
  ub <- vapply(sr$regs, `[[`, 0, "ub")
  open <- which(ub > b$value + 2e-5)
  ks <- vapply(sr$regs[open], `[[`, "", "kind")
  cat("open:", length(open), "|", paste(names(table(ks)), table(ks),
                                       collapse = " "), "\n")
  o <- open[order(-ub[open])]
  for (j in head(o, 15)) {
    r <- sr$regs[[j]]
    cat(sprintf("  %-6s ub-best %9.4f V %s G %s\n", r$kind, r$ub - b$value,
                paste(sprintf("(%.2f,%.2f)", r$V[, 1], r$V[, 2]), collapse = ""),
                paste(vapply(r$G, function(g) sprintf("(%.2f,%.2f)", g[1], g[2]),
                             ""), collapse = "")))
  }
  # where the open regions sit: the range of their base points
  allV <- do.call(rbind, lapply(sr$regs[open], `[[`, "V"))
  cat(sprintf("open bases span qa %.1f to %.1f, qb %.1f to %.1f\n",
              min(allV[, 1]), max(allV[, 1]), min(allV[, 2]), max(allV[, 2])))
}
cat("DONE\n")
