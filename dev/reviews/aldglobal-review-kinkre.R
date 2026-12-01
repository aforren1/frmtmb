# Review of lane aldglobal, 5167: the "kinkre" relabel says a location
# coefficient lost as flat is flat "by its kinks, not because the data do
# not determine it". A location the data do NOT determine (two columns
# equal to 1e-9) on a fit with a random effect in sigma: what is said?
#   Rscript dev/reviews/aldglobal-review-kinkre.R <lane|base>
lib_arg <- commandArgs(TRUE)[1]
source("dev/reviews/aldglobal-review-common.R")
set.seed(5)
n <- 100
d <- data.frame(x = stats::rnorm(n), gg = factor(rep(1:10, 10)))
d$xz <- d$x + 1e-9 * stats::rnorm(n)
d$y <- 1 + 0.5 * d$x + stats::rnorm(n)
for (fam in list(asym_laplace(), gaussian())) {
  r <- cap(frm(bf(y ~ x + xz, sigma ~ (1 | gg)), family = fam, data = d))
  f <- r$v
  if (inherits(f, "error")) { cat("ERROR", conditionMessage(f), "\n"); next }
  cat("family", fam$family, "code", f$opt$convergence, "\n")
  lost <- tryCatch(f$cache$sdr$se_lost, error = function(e) NULL)
  print(lost)
  for (k in seq_along(r$wc)) {
    cat(r$wc[k], ":", substr(gsub("[[:space:]]+", " ", r$wm[k]), 1, 700), "\n")
  }
}
cat("DONE\n")
f <- suppressWarnings(frm(bf(y ~ x + xz, sigma ~ (1 | gg)),
                          family = asym_laplace(), data = d))
cl <- tryCatch(frmtmb:::se_lost_clauses(f, c(x = "flat", xz = "flat")),
               error = function(e) conditionMessage(e))
cat("CLAUSE:", gsub("[[:space:]]+", " ", paste(cl, collapse = " ")), "\n")
H <- frmtmb:::obj_he_cached(f$obj, f$opt$par)
nm <- frmtmb:::outer_par_names(f)
k <- match(c("x", "xz"), nm)
ev <- eigen(H[k, k], symmetric = TRUE)$values
cat("Hessian over x, xz: eigenvalues", format(ev, digits = 4), "\n")
cat("DONE2\n")
