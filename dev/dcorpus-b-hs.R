# Copy of dev/reviews/gpjoint-rv-hs.R for helper b of lane dcorpus, its
# library set to rellib-r29 (0.88.0), to find the hbypois row to build.
# Reviewer of lane gpjoint: an approximate gp() beside exact ones, classes
# the lane did not run: small and large k, an approximate by-term, an
# approximate iso = FALSE field, sigma ~ z, and non-gaussian families,
# whose start is the working response and not the gaussian marginal.
# One arm per process; with ref = 1 also the best of theta starts.
#   Rscript gpjoint-rv-hs.R <arm base|lane> <classes> <seeds> <ns> <ref>
args <- commandArgs(TRUE)
arm <- args[1]
classes <- strsplit(args[2], ",")[[1]]
seeds <- eval(parse(text = args[3]))
nns <- eval(parse(text = args[4]))
do_ref <- identical(args[5], "1")
libs <- "C:/Users/adf44/source/r/rellib-r29"
if (FALSE) libs <- switch(arm,
  base = "C:/Users/adf44/source/r/rellib-r27",
  lane = c("C:/Users/adf44/source/r/wt-gpjoint-lib",
           "C:/Users/adf44/source/r/rellib-r27"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| brms", format(packageVersion("brms")), "\n")
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x),
               step = function(x) 2 * (x > 5) - 1)
mk <- function(cl, cn, n, seed) {
  set.seed(62000 + 43 * seed + n)
  x <- sort(round(runif(n, 0, 10), 4))
  x2 <- round(runif(n, 0, 10), 4)
  x3 <- round(runif(n, 0, 10), 4)
  z <- rnorm(n)
  g <- factor(sample(c("a", "b"), n, TRUE))
  f <- curves[[cn]](x)
  e <- rnorm(n)
  h <- 0.5 * cos(x2)
  fam <- gaussian()
  y <- f + h + 0.05 * e
  fo <- switch(cl,
    hk5 = bf(y ~ gp(x) + gp(x2, k = 5)),
    hk40 = bf(y ~ gp(x) + gp(x2, k = 40)),
    hby = { y <- f + h * c(1, -1)[g] + 0.05 * e
            bf(y ~ g + gp(x) + gp(x2, k = 10, by = g)) },
    hani = { y <- f + 0.5 * cos(x2) + 0.3 * sin(0.5 * x3) + 0.05 * e
             bf(y ~ gp(x) + gp(x2, x3, k = 6, iso = FALSE)) },
    hsigz = { y <- f + h + 0.05 * exp(0.5 * z) * e
              bf(y ~ gp(x) + gp(x2, k = 10), sigma ~ z) },
    hpois = { y <- rpois(n, exp(f / 2 + h + 1))
              fam <- poisson()
              bf(y ~ gp(x) + gp(x2, k = 10)) },
    hbypois = { y <- rpois(n, exp(f / 2 + h + 1))
                fam <- poisson()
                bf(y ~ g + gp(x, by = g) + gp(x2, k = 10)) })
  list(d = data.frame(x = x, x2 = x2, x3 = x3, z = z, g = g, y = y),
       fo = fo, fam = fam)
}
fitq <- function(...) {
  w <- character(0)
  t0 <- proc.time()[[3]]
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = unique(w), el = proc.time()[[3]] - t0)
}
ref_starts <- function(f0) {
  bks <- Filter(function(b) b$covstruct %in% c("gp", "hsgp"),
                f0$frame$re_blocks)
  out <- list()
  for (r1 in c(0.1, 0.3, 1, 3, 8)) for (r2 in c(0.3, 3)) {
    th <- f0$estimates$theta
    for (b in bks) {
      li <- b$theta_idx[-1]
      th[b$theta_idx[1]] <- 0
      th[li] <- log(if (b$covstruct == "hsgp") r2 * 0.3 else r1)
    }
    out[[length(out) + 1L]] <- th
  }
  out
}
for (cl in classes) for (seed in seeds) for (cn in names(curves)) {
  for (n in nns) {
    m <- mk(cl, cn, n, seed)
    r <- fitq(m$fo, data = m$d, family = m$fam)
    if (inherits(r$fit, "error")) {
      cat(sprintf("GRID hs %s %s %d %d ERROR %s\n", cl, cn, n, seed,
                  gsub("\n", " ", substr(conditionMessage(r$fit), 1, 120))))
      next
    }
    ll <- as.numeric(logLik(r$fit))
    cat(sprintf("GRID hs %s %s %d %d | ll %.6f c%d [%s] %.2f | theta %s\n",
                cl, cn, n, seed, ll, r$fit$opt$convergence,
                paste(r$warn, collapse = ","), r$el,
                paste(sprintf("%.5f", r$fit$estimates$theta),
                      collapse = " ")))
    if (do_ref) {
      ref <- -Inf
      t0 <- proc.time()[[3]]
      for (th in ref_starts(r$fit)) {
        r2 <- fitq(m$fo, data = m$d, family = m$fam,
                   start = list(theta = th))
        if (inherits(r2$fit, "error")) next
        v <- as.numeric(logLik(r2$fit))
        if (is.finite(v) && v > ref) ref <- v
      }
      cat(sprintf("REF hs %s %s %d %d | ref %.6f %.2f\n", cl, cn, n, seed,
                  ref, proc.time()[[3]] - t0))
    }
    flush.console()
  }
}
cat("GRID DONE\n")
