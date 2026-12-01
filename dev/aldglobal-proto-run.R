# Lane aldglobal: run the prototype search of dev/aldglobal-proto.R on the
# base build's fits of dev/aldglobal-multistart.R's designs D, F and H,
# against the multi-start reference read from its log.
#   Rscript dev/aldglobal-proto-run.R <designs> <seeds> <ms log>
a <- commandArgs(TRUE)
lib_arg <- "base"
designs <- strsplit(a[1], ",")[[1]]
seeds <- eval(parse(text = a[2]))
mslog <- readLines(a[3])
source("dev/aldglobal-common.R")
pe <- new.env(parent = ns)
sys.source("dev/aldglobal-proto.R", envir = pe)

make <- function(des, s) {
  if (des == "D") {
    set.seed(4000 + s)
    d <- data.frame(x = rnorm(200), z = rnorm(200))
    d$y <- 1 + 0.5 * d$x + exp(0.4 * d$z) * rnorm(200)
    return(list(d = d, fo = bf(y ~ x, sigma ~ z), fq = NULL))
  }
  k <- if (substr(des, 1, 1) == "F") 0.4 else 1.2
  p <- if (substr(des, 2, 2) == "5") 0.5 else 0.2
  set.seed(4000 + s)
  d <- data.frame(x = rnorm(200), z = rnorm(200))
  d$y <- 1 + 0.5 * d$x + exp(k * d$z) * rnorm(200)
  list(d = d, fo = bf(y ~ x, sigma ~ z, quantile = p), fq = p)
}
for (des in designs) for (s in seeds) {
  m <- make(des, s)
  f <- suppressWarnings(frm(m$fo, family = asym_laplace(), data = m$d))
  ll <- as.numeric(logLik(f))
  blk <- ns$ald_lp_blocks(f, "y", NULL)[["y"]]
  ls <- f$frame$linpreds[[ns$linpred_key("y", "sigma")]]
  zz <- as.matrix(ls$X)[blk$rows, 2]
  z <- zz - sum(blk$w * zz) / sum(blk$w)
  om <- ns$outer_par_map(f)
  ps <- ns$ald_lp_pos(f, ls, om)
  g_fit <- f$opt$par[ps[2]]
  p_fit <- if (is.null(m$fq)) {
    lq <- f$frame$linpreds[[ns$linpred_key("y", "quantile")]]
    plogis(f$opt$par[ns$ald_lp_pos(f, lq, om)])
  } else m$fq
  t0 <- proc.time()[["elapsed"]]
  sr <- pe$ald_sigma_search(blk, z, m$fq, p_fit, g_fit,
                            f$opt$par[blk$pos], 2e-5)
  ts <- proc.time()[["elapsed"]] - t0
  key <- sprintf("^%s +%d code", des, s)
  line <- grep(key, mslog, value = TRUE)
  msb <- as.numeric(sub(".*multistart ([-0-9.]+) .*", "\\1", line))
  cat(sprintf(paste0("%s %3d fit %.8f ms %.8f search %.8f proved %s evals %d ",
                     "boxes %s p %.4f g %.4f | search-ms %.3e search-fit ",
                     "%.3e time %.2f ends %s\n"),
              des, s, ll, msb, sr$value %||% NA, sr$proved, sr$evals,
              format(sr$boxes %||% NA), sr$p %||% NA, sr$g %||% NA,
              (sr$value %||% NA) - msb, (sr$value %||% NA) - ll, ts,
              paste(format(sr$ends %||% NA, digits = 3), collapse = ",")))
}
cat("DONE\n")
