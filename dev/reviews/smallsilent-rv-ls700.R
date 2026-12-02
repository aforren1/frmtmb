# Reviewer of lane smallsilent, item 6084: where the tape log survivor's
# gradient and Hessian stop being finite near the switch at w = 700, in
# w alone and through the GEV (mu, log sigma, log1p xi) and the Frechet.
#   Rscript smallsilent-rv-ls700.R <lane|base>
arm <- commandArgs(TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "lib", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
ls_ad <- if (exists("log_surv_exp_neg_ad", ns)) get("log_surv_exp_neg_ad", ns) else
  function(w) log(-expm1(-get("exp_neg_capped", ns)(w)))
ws <- c(600, 650, 680, 690, 695, 698, 699, 699.5, 699.9, 699.998, 700,
        700.5, 705, 710, 750)
for (w in ws) {
  tp <- RTMB::MakeTape(function(p) ls_ad(p[1]), w)
  cat(sprintf("W %-8g value %.12g grad %.6g hess %.6g\n", w, tp(w),
              tp$jacobian(w), tp$jacfun()$jacobian(w)))
}
fam <- gen_extreme_value()
mk <- function(p) list(mu = p[1], sigma = exp(p[2]), xi = expm1(p[3]),
                       .eta_mu = p[1], .eta_sigma = p[2], .eta_xi = p[3])
for (xi in c(0, 1e-8, -1e-8, 1e-4)) {
  for (x in c(600, 680, 690, 695, 699, 700, 701, 710)) {
    p0 <- c(0, 0, log1p(xi))
    tp <- RTMB::MakeTape(function(p) fam$lccdf(x, mk(p), list()), p0)
    g <- tp$jacobian(p0); h <- tp$jacfun()$jacobian(p0)
    cat(sprintf("GEV xi %-6g x %-5g value %.10g grad finite %s hess nonfinite %d\n",
                xi, x, tp(p0), all(is.finite(g)), sum(!is.finite(h))))
  }
}
fr <- frechet()
for (w in c(600, 690, 699, 700, 701, 710)) {
  # w = nu log(q / scale) at nu = 2, mu = 1
  q <- exp(w / 2) / gamma(1 - 1 / 2)
  p0 <- c(0, log(2 - 1))
  f <- function(p) fr$lccdf(q, list(mu = exp(p[1]), nu = 1 + exp(p[2]),
                                    .eta_mu = p[1], .eta_nu = p[2]), list())
  tp <- RTMB::MakeTape(f, p0)
  h <- tp$jacfun()$jacobian(p0)
  cat(sprintf("FRECHET w %-5g value %.10g grad finite %s hess nonfinite %d\n",
              w, tp(p0), all(is.finite(tp$jacobian(p0))), sum(!is.finite(h))))
}
cat("done\n")
