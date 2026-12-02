# Lane gp, 6390: prototype (no package change) of a profile start for the
# exact gp() length scale. From the default fit's optimum: at the length
# scale times each factor, every other outer value is optimized with the
# length scale held (nlminb on obj$fn); a free descent (nlminb) from the best
# such point when it is above the fit. Same rows as dev/gp-gsgrid.R.
# Args: arm seeds factors(comma) [curves(comma)] [ns(comma)]
args <- commandArgs(TRUE)
arm <- args[1]
seeds <- eval(parse(text = args[2]))
facs <- as.numeric(strsplit(args[3], ",")[[1]])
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
itmax <- if (length(args) > 5) as.integer(args[6]) else 150L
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
  if (inherits(f, "error")) { cat("PROTO", cn, n, seed, "ERROR\n"); next }
  obj <- f$obj; par <- f$opt$par; f0 <- f$opt$objective
  bk <- Filter(function(b) identical(b$covstruct, "gp"), f$frame$re_blocks)[[1]]
  th <- which(names(par) == "theta")
  il <- th[bk$theta_idx[-1]]
  vals <- NULL; pts <- list()
  for (fc in facs) {
    p <- par; p[il] <- p[il] + log(fc)
    fn <- function(q) { pp <- p; pp[-il] <- q; obj$fn(pp) }
    gr <- function(q) { pp <- p; pp[-il] <- q; obj$gr(pp)[-il] }
    o <- tryCatch(suppressWarnings(nlminb(p[-il], fn, gr, control = list(iter.max = itmax, eval.max = 2L * itmax))), error = function(e) NULL)
    if (is.null(o) || !is.finite(o$objective)) { vals <- c(vals, NA); pts <- c(pts, list(NULL)); next }
    p[-il] <- o$par
    vals <- c(vals, -o$objective); pts <- c(pts, list(p))
  }
  t2 <- proc.time()[[3]]
  fin <- -f0
  k <- if (all(is.na(vals))) NA else which.max(vals)
  if (!is.na(k) && vals[k] > -f0 + 1e-8 * max(1, abs(f0))) {
    o <- tryCatch(suppressWarnings(nlminb(pts[[k]], obj$fn, obj$gr)),
                  error = function(e) NULL)
    if (!is.null(o) && is.finite(o$objective) && -o$objective > fin) fin <- -o$objective
  }
  t3 <- proc.time()[[3]]
  obj$fn(par)
  cat(sprintf("PROTO %s %d %d ll %.6f prof %s final %.6f gain %.4f wall fit %.2f prof %.2f desc %.2f\n",
              cn, n, seed, -f0, paste(sprintf("%.4f", vals), collapse = ","),
              fin, fin + f0, t1 - t0, t2 - t1, t3 - t2))
  flush.console()
}
cat("DONE\n")
