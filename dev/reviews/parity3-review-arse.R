# Review of lane parity3, item 7075: where the new se() refusal fires,
# beside what brms 2.23.0 does on the same call (stancode(), no compile).
#   Rscript dev/reviews/parity3-review-arse.R > \
#     dev/reviews/parity3-review-arse.txt 2>&1
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
here <- "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev"
source(file.path(here, "parity3-skew-data.R"))
d <- ac_data()
d$cnt <- rpois(nrow(d), 3)
cases <- list(
  sn_se_ar_F = list("y | se(s, sigma = TRUE) ~ x + ar(t, g)", "skew_normal"),
  sn_se0_ar_F = list("y | se(s) ~ x + ar(t, g)", "skew_normal"),
  sn_se_ar_T = list("y | se(s, sigma = TRUE) ~ x + ar(t, g, cov = TRUE)",
                    "skew_normal"),
  sn_nose_ar_F = list("y ~ x + ar(t, g)", "skew_normal"),
  sn_se_ar2_F = list("y | se(s, sigma = TRUE) ~ x + ar(t, g, p = 2)",
                     "skew_normal"),
  sn_se_ma_F = list("y | se(s, sigma = TRUE) ~ x + ma(t, g)", "skew_normal"),
  sn_se_cosy = list("y | se(s, sigma = TRUE) ~ x + cosy(t, g)",
                    "skew_normal"),
  sn_se_unstr = list("y | se(s, sigma = TRUE) ~ x + unstr(t, g)",
                     "skew_normal"),
  ga_se_ar_F = list("y | se(s, sigma = TRUE) ~ x + ar(t, g)", "gaussian"),
  st_se_ar_F = list("y | se(s, sigma = TRUE) ~ x + ar(t, g)", "student"),
  ln_se_ar_F = list("y | se(s) ~ x + ar(t, g)", "lognormal"),
  po_ar_F = list("cnt ~ x + ar(t, g)", "poisson")
)
d$y <- abs(d$y) + 0.1   # positive for lognormal; the shape is the point
fam_of <- function(nm) get(nm, envir = asNamespace("frmtmb"))()
for (nm in names(cases)) {
  cs <- cases[[nm]]
  f <- stats::as.formula(cs[[1]])
  r <- tryCatch(suppressWarnings(frm(bf(f), family = fam_of(cs[[2]]),
                                     data = d)),
                error = function(e) e)
  cat(sprintf("%-14s %-12s frmtmb: %s\n", nm, cs[[2]],
              if (inherits(r, "error")) paste0("REFUSED [",
                                               class(r)[1], "] ",
                                               substr(conditionMessage(r),
                                                      1, 110)) else
                paste("fits, logLik", format(as.numeric(logLik(r)),
                                             digits = 8))))
}
cat("\n-- brms 2.23.0, stancode() of the same calls\n")
suppressPackageStartupMessages(library(brms))
for (nm in names(cases)) {
  cs <- cases[[nm]]
  f <- stats::as.formula(cs[[1]])
  r <- tryCatch(brms::stancode(brms::bf(f),
                               family = get(cs[[2]], asNamespace("brms"))(),
                               data = d),
                error = function(e) e)
  cat(sprintf("%-14s %-12s brms: %s\n", nm, cs[[2]],
              if (inherits(r, "error")) paste("REFUSED",
                                              substr(conditionMessage(r),
                                                     1, 110)) else
                "accepted"))
}
cat("done\n")
