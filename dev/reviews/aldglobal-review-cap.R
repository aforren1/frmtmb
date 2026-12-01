# Review of lane aldglobal, item 3: the work cap ald_scale_work. (1) a
# cap lowered in this session only (assignInNamespace, nothing written):
# does a search that hits it leave the fit local and warned? (2) 20000
# rows, design D (estimated quantile): time and verdict at the shipped cap.
#   Rscript dev/reviews/aldglobal-review-cap.R lane
lib_arg <- "lane"
source("dev/reviews/aldglobal-review-common.R")
ns <- asNamespace("frmtmb")
cls <- function(r) paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")
mkD <- function(n, s, k = 0.4) {
  set.seed(4000 + s)
  d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n))
  d$y <- 1 + 0.5 * d$x + exp(k * d$z) * stats::rnorm(n)
  d
}
cap0 <- get("ald_scale_work", ns)
cat("shipped cap", cap0, "\n")
for (cv in c(cap0, 2e5, 2e4)) {
  utils::assignInNamespace("ald_scale_work", cv, ns)
  for (s in 1:3) {
    d <- mkD(200, s)
    fos <- list(est = bf(y ~ x, sigma ~ z), q02 = bf(y ~ x, sigma ~ z, quantile = 0.2))
    for (nm in names(fos)) { fo <- fos[[nm]]
      t0 <- proc.time()[["elapsed"]]
      r <- cap(frm(fo, family = asym_laplace(), data = d))
      tf <- proc.time()[["elapsed"]] - t0
      f <- r$v
      ce <- f$opt$ald_cert
      cat(sprintf("cap %.0e s%d %-26s code %d global %-5s evals %s time %.2f | %s | %s\n",
                  cv, s, nm,
                  f$opt$convergence, isTRUE(ce$global),
                  format(ce$search$evals %||% NA), tf, cls(r),
                  substr(ce$local %||% "", 1, 80)))
    }
  }
}
utils::assignInNamespace("ald_scale_work", cap0, ns)
for (n in c(20000)) {
  d <- mkD(n, 1)
  fos <- list(q02 = bf(y ~ x, sigma ~ z, quantile = 0.2), est = bf(y ~ x, sigma ~ z))
  for (nm in names(fos)) { fo <- fos[[nm]]
    t0 <- proc.time()[["elapsed"]]
    r <- cap(frm(fo, family = asym_laplace(), data = d))
    tf <- proc.time()[["elapsed"]] - t0
    f <- r$v
    ce <- f$opt$ald_cert
    cat(sprintf("n %d %s code %d global %-5s evals %s work %.2e time %.1f | %s | %s\n",
                n, nm,
                f$opt$convergence, isTRUE(ce$global),
                format(ce$search$evals %||% NA),
                (ce$search$evals %||% NA) * n, tf, cls(r),
                substr(ce$local %||% "", 1, 80)))
  }
}
cat("DONE\n")
