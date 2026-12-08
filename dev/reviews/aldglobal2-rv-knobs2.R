# Reviewer of lane aldglobal2: the "efficiency only" constants of the
# quantile model's search. Each variant replaces one constant in the
# installed namespace (assignInNamespace, or a rewritten function body),
# and the fit on four data sets must reach the same proved maximum.
#   Rscript dev/reviews/aldglobal2-rv-knobs2.R (cap 20,000 LPs)
lib_arg <- "lane"
setwd("C:/Users/adf44/source/r/frmtmb-wt-aldglobal2")
source("dev/aldglobal2-common.R")

orig <- list(box = get("ald_qm_box", ns), narrow = get("ald_qm_narrow", ns),
             box_ub = get("ald_qm_box_ub", ns),
             search = get("ald_qmodel_search", ns))
rewrite <- function(fn, from, to) {
  src <- paste(deparse(fn, control = "all"), collapse = "\n")
  n0 <- lengths(regmatches(src, gregexpr(from, src, fixed = TRUE)))
  if (n0 != 1L) stop("pattern ", from, " found ", n0, " times")
  f2 <- eval(parse(text = sub(from, to, src, fixed = TRUE)))
  environment(f2) <- ns
  f2
}
put <- function(name, val) utils::assignInNamespace(name, val, ns = "frmtmb")
reset <- function() {
  put("ald_qm_box", orig$box)
  put("ald_qm_narrow", orig$narrow)
  put("ald_qm_box_ub", orig$box_ub)
  put("ald_qmodel_search", orig$search)
}
variants <- list(
  default = function() NULL,
  box_1.5 = function() put("ald_qm_box", 1.5),
  box_2 = function() put("ald_qm_box", 2),
  box_4 = function() put("ald_qm_box", 4),
  box_8 = function() put("ald_qm_box", 8),
  narrow_0 = function() put("ald_qm_narrow", 0),
  narrow_4 = function() put("ald_qm_narrow", 4),
  sandwich_w2 = function() put("ald_qm_box_ub", rewrite(orig$box_ub, "width > 6", "width > 2")),
  sandwich_w20 = function() put("ald_qm_box_ub", rewrite(orig$box_ub, "width > 6", "width > 20")),
  strip_1e3 = function() put("ald_qmodel_search", rewrite(orig$search, "R$lo) > 1e-06", "R$lo) > 0.001")),
  sector_1e3 = function() put("ald_qmodel_search", rewrite(orig$search, "1 - 1e-06", "1 - 0.001"))
)
# a cap of 20,000 LPs at 200 rows, so a variant that does not settle
# costs seconds, not minutes (the settled fits need 2,796 to 3,275)
options(frmtmb.ald_scale_work = 20000 * 200)
dsets <- list(E18 = make_E(18), E7 = make_E(7))
set.seed(36); d <- data.frame(x = rnorm(200), z = rnorm(200))
d$y <- 1 + 0.5 * d$x + rnorm(200)
d$y[1:5] <- d$y[1:5] + c(1e3, -1e3, 1e4, 5e2, -2e3)
# outliers dropped from this run
for (vn in names(variants)) {
  reset()
  ok <- tryCatch({ variants[[vn]](); TRUE }, error = function(e) {
    cat("VARIANT", vn, "setup error:", conditionMessage(e), "\n"); FALSE })
  if (!ok) next
  for (dn in names(dsets)) {
    t0 <- proc.time()
    r <- cap(frm(bf(y ~ x, quantile ~ z), family = asym_laplace(), data = dsets[[dn]]))
    tt <- (proc.time() - t0)[["elapsed"]]
    f <- r$v
    cat(sprintf("KNOB %-12s %-5s | ll %.12f | global %s | evals %s | %.1f s\n", vn, dn,
                as.numeric(logLik(f)), isTRUE(f$opt$ald_cert$global),
                f$opt$ald_cert$search$evals %||% NA, tt))
  }
}
reset()
cat("DONE\n")
