# Lane gp, 6390: dev/gp-gsladder.R with a cap on the steps up and on
# nlminb's iterations at each step. The rest as there:
# Lane gp, 6390: prototype (no package change) of a profile ladder for the
# exact gp() length scale. From the default fit's optimum, the length
# scale is stepped by `fac` down to half the median nearest-neighbour gap
# and up to the positions' range, every other outer value optimized with
# it held, warm from the previous step; each direction stops at the first
# point above the fit, and a free descent (nlminb) runs from the best such
# point. Same rows as dev/gp-gsgrid.R.
# Args: arm seeds fac [curves] [ns] [steps up] [nlminb iter.max]
args <- commandArgs(TRUE)
arm <- args[1]
seeds <- eval(parse(text = args[2]))
fac <- as.numeric(args[3])
nup <- if (length(args) > 5) as.integer(args[6]) else 1000L
itmax <- if (length(args) > 6) as.integer(args[7]) else 150L
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gp-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")),
    "arm", arm, "\n")
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x), step = function(x) 2 * (x > 5) - 1)
cns <- if (length(args) > 3) strsplit(args[4], ",")[[1]] else names(curves)
nns <- if (length(args) > 4) as.integer(strsplit(args[5], ",")[[1]]) else c(40L, 80L, 160L)
fo <- bf(y ~ gp(x), sigma ~ z)
for (seed in seeds) for (cn in cns) for (n in nns) {
  set.seed(74000 + seed * 31 + n)
  x <- sort(round(runif(n, 0, 10), 4))
  d <- data.frame(x = x, z = rnorm(n), y = curves[[cn]](x) + 0.02 * rnorm(n))
  t0 <- proc.time()[[3]]
  f <- tryCatch(suppressWarnings(suppressMessages(frm(fo, data = d,
                                                      family = gaussian()))),
                error = function(e) e)
  t1 <- proc.time()[[3]]
  if (inherits(f, "error")) { cat("LADDER", cn, n, seed, "ERROR\n"); next }
  obj <- f$obj; par <- f$opt$par; f0 <- f$opt$objective
  bk <- Filter(function(b) identical(b$covstruct, "gp"), f$frame$re_blocks)[[1]]
  D <- sqrt(Reduce(`+`, bk$aux_D2)); D[D <= 0] <- Inf
  lo <- log(0.5 * stats::median(apply(D, 1L, min)))
  hi <- log(max(D[is.finite(D)]))
  th <- which(names(par) == "theta")
  il <- th[bk$theta_idx[-1]]
  best <- NULL; nev <- 0L; steps <- 0L
  for (dir in c(-1, 1)) { kk <- 0L
    p <- par
    repeat {
      l <- p[il] + dir * log(fac)
      kk <- kk + 1L
      if (l < lo || l > hi || (dir > 0 && kk > nup)) break
      p[il] <- l
      fn <- function(q) { pp <- p; pp[-il] <- q; nev <<- nev + 1L; obj$fn(pp) }
      gr <- function(q) { pp <- p; pp[-il] <- q; nev <<- nev + 1L; obj$gr(pp)[-il] }
      o <- tryCatch(suppressWarnings(nlminb(p[-il], fn, gr, control = list(iter.max = itmax, eval.max = 2L * itmax))), error = function(e) NULL)
      steps <- steps + 1L
      if (is.null(o) || !is.finite(o$objective)) break
      p[-il] <- o$par
      if (o$objective < f0 - 1e-8 * max(1, abs(f0))) {
        if (is.null(best) || o$objective < best$v) best <- list(v = o$objective, p = p)
        break
      }
    }
  }
  t2 <- proc.time()[[3]]
  fin <- -f0
  if (!is.null(best)) {
    o <- tryCatch(suppressWarnings(nlminb(best$p, obj$fn, obj$gr)), error = function(e) NULL)
    if (!is.null(o) && is.finite(o$objective) && -o$objective > fin) fin <- -o$objective
  }
  t3 <- proc.time()[[3]]
  cat(sprintf("LADDER %s %d %d ll %.6f steps %d evals %d found %s final %.6f gain %.4f wall fit %.2f prof %.2f desc %.2f\n",
              cn, n, seed, -f0, steps, nev, if (is.null(best)) "none" else sprintf("%.4f", -best$v),
              fin, fin + f0, t1 - t0, t2 - t1, t3 - t2))
  flush.console()
}
cat("DONE\n")
