# Lane nestq: dev/nestq-ref.R with sv(): an integral that stats::integrate()
# rejects reads 1e10 inside the optimizers. Otherwise identical.
# Lane nestq: the reference maximum of each data seed of
# dev/nestq-dstarts-nest.R, settled by two routes that share no fitting
# code with frm()'s nested route:
#   Q: the nested rule at 31 x 31 nodes, anchored afresh at every point
#      (quad_nest_anchor() + quad_nest_objective() on doubles, no tape,
#      no trust-region loop), maximized by optim(BFGS) from the default
#      start's fit.
#   I: the independent integral (true_v(), dev/nestq-truev.R: the dstarts
#      script's stats::integrate route at rel.tol 1e-9, vectorized) at Q's
#      point, then polished by optim(BFGS) from there.
# The value is settled when I's polish gains less than 1e-4 over Q's
# point and I and Q agree there to 1e-4.
# And the alpha -> infinity limit (the half normal), which a skew normal
# approaches without a finite maximum: the integral with alpha held at
# 1e6, the other five parameters maximized by Nelder-Mead from the point
# the base build's alpha = 0 fit escaped to.
# The reference is the lower of I's polished value and the limit's.
# Run: Rscript dev/nestq-ref.R   (base build; the rule functions are not
# changed by the lane)
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
src <- readLines("dev/nestq-dstarts-nest.R")
eval(parse(text = src[grep("^sim <- ", src):(grep("^cat\\(\"\\\\n== 5 data", src) - 1)]))
source("dev/nestq-truev.R")
ns <- asNamespace("frmtmb")
seeds <- as.integer(strsplit(Sys.getenv("NESTQ_SEEDS", "20261209,20261210,20261211,20261212,20261213"), ",")[[1]])
f10 <- function(x) formatC(x, digits = 10, format = "f")
quiet <- function(expr) suppressWarnings(suppressMessages(expr))

for (seed in seeds) {
  d <- sim(seed)
  t0 <- proc.time()[[3]]
  fd <- quiet(frm(fo, data = d, family = skew_normal(), quadrature = TRUE))
  fe <- quiet(frm(fo, data = d, family = skew_normal(), quadrature = TRUE,
                  start = start0(d)))
  fr <- fd$frame
  lap <- RTMB::MakeADFun(ns$build_objective(fr), fr$par_template,
                         random = "b", map = fr$map, silent = TRUE)
  plan <- ns$quad_check_blocks(fr)
  rule31 <- function(p) {
    pl <- ns$imp_par_list(fr$par_template, p, fr$map)
    v <- tryCatch({
      qo <- ns$quad_nest_objective(fr, plan, ns$quad_nest_anchor(lap, plan, p),
                                   c(31L, 31L), pl)
      qo$prime(pl)
      as.numeric(qo$fn(pl))
    }, error = function(e) NA_real_)
    if (is.finite(v)) v else 1e10
  }
  p_d <- fd$opt$par
  q <- optim(p_d, rule31, method = "BFGS",
             control = list(reltol = 1e-14, maxit = 500, ndeps = rep(1e-5, 6)))
  tq <- proc.time()[[3]]
  i0 <- true_v(q$par, d)
  sv <- function(p) tryCatch(true_v(p, d), error = function(e) 1e10)
  ri <- optim(q$par, sv, method = "BFGS",
              control = list(reltol = 1e-14, maxit = 25, ndeps = rep(1e-4, 6)))
  ti <- proc.time()[[3]]
  pe <- fe$opt$par
  lim_fn <- function(p5) {
    p <- pe; p[-4] <- p5; p[[4]] <- 1e6
    sv(p)
  }
  lm <- optim(pe[-4], lim_fn, method = "Nelder-Mead",
              control = list(reltol = 1e-12, maxit = 100,
                             parscale = c(0.1, 0.1, 0.05, 0.1, 0.1)))
  tl <- proc.time()[[3]]
  ref <- min(ri$value, lm$value)
  cat(sprintf("\nseed %d\n", seed))
  cat("  default fit: objective", f10(fd$opt$objective), " integral at it",
      f10(true_v(p_d, d)), "\n")
  cat("  route Q (rule 31x31 re-anchored, BFGS): value", f10(q$value),
      " code", q$convergence, " integral at its point", f10(i0),
      sprintf(" (%.0fs)", tq - t0), "\n")
  cat("  route I (integral, BFGS from Q):        value", f10(ri$value),
      " code", ri$convergence, " fn evals", ri$counts[[1]],
      sprintf(" (%.0fs)", ti - tq), "\n")
  cat("  Q - I at Q's point:", format(q$value - i0, digits = 4),
      "  I's polish gain:", format(i0 - ri$value, digits = 4), "\n")
  cat("  per parameter |I - Q|:",
      paste(names(q$par), format(abs(ri$par - q$par), digits = 3), collapse = " "), "\n")
  cat("  point I:", paste(format(ri$par, digits = 8), collapse = " "), "\n")
  cat("  half-normal limit (alpha 1e6): value", f10(lm$value), " code",
      lm$convergence, " evals", lm$counts[[1]], sprintf(" (%.0fs)", tl - ti), "\n")
  cat("  SETTLED", seed, abs(q$value - i0) < 1e-4 && (i0 - ri$value) < 1e-4, "\n")
  cat("  REFERENCE", seed, f10(ref), if (lm$value < ri$value) "limit" else "interior", "\n")
}
cat("done\n")
