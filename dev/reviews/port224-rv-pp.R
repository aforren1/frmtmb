# Reviewer: posterior_predict:543/544/549 and the conventions they assert.
.libPaths(c("C:/Users/adf44/source/r/wt-port224-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(frmtmb); library(brms)})
cat("lib:", dirname(system.file(package = "frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "brms", format(packageVersion("brms")), "\n")
lam <- 5; q <- 4; lb <- 2; ub <- 7
# the row's reference interval: brms's exclusive window (int_response FALSE)
den_x <- ppois(ub, lam) - ppois(lb, lam)
Fq_x <- (ppois(q, lam) - ppois(lb, lam)) / den_x
Fm_x <- (ppois(q - 1, lam) - ppois(lb, lam)) / den_x
# the inclusive window frmtmb uses
den_i <- ppois(ub, lam) - ppois(lb - 1, lam)
Fq_i <- (ppois(q, lam) - ppois(lb - 1, lam)) / den_i
Fm_i <- (ppois(q - 1, lam) - ppois(lb - 1, lam)) / den_i
cat(sprintf("exclusive interval [%.4f, %.4f]; inclusive PIT range [%.4f, %.4f]\n",
            Fm_x, Fq_x, Fm_i, Fq_i))
lo <- max(Fm_x, Fm_i); hi <- min(Fq_x, Fq_i)
cat(sprintf("fraction of uniforms whose inclusive PIT lies in the exclusive interval: %.4f\n",
            max(0, hi - lo) / (Fq_i - Fm_i)))
set.seed(123)
b_false <- brms:::pp_cdf(q, "pois", lb, ub, randomized = TRUE, lambda = lam)
set.seed(123)
b_true <- brms:::pp_cdf(q, "pois", lb, ub, randomized = TRUE, int_response = TRUE,
                        lambda = lam)
cat(sprintf("brms pp_cdf at set.seed(123): int_response FALSE %.9f, TRUE %.9f\n",
            b_false, b_true))
# frmtmb, through the lane's shim at the same seed
source("C:/Users/adf44/source/r/frmtmb-wt-port224/dev/brmsport-bin2-adapters.R",
       chdir = FALSE, local = (e <- new.env()))
set.seed(123)
f_val <- e$brms_pp_cdf(q = q, distribution = "pois", lb = lb, ub = ub,
                       randomized = TRUE, lambda = lam)
cat(sprintf("frmtmb (shim) at set.seed(123): %.9f\n", f_val))
# over seeds 1..1000, how often would rows 543 and 544 hold?
hold <- vapply(1:1000, function(s) {
  set.seed(s)
  v <- e$brms_pp_cdf(q = q, distribution = "pois", lb = lb, ub = ub,
                     randomized = TRUE, lambda = lam)
  v >= Fm_x && v <= Fq_x
}, TRUE)
cat("rows 543 and 544 both hold at", sum(hold), "of 1000 seeds\n")
# 549: brms with TRUE and FALSE
cat("549 brms FALSE:", tryCatch(brms:::pp_cdf(3, "pois", 1, 1, FALSE, lambda = 2),
                                error = function(e) conditionMessage(e)), "\n")
cat("549 brms TRUE:", brms:::pp_cdf(3, "pois", 1, 1, FALSE, int_response = TRUE,
                                    lambda = 2), "\n")
cat("549 frmtmb:", e$brms_pp_cdf(q = 3, distribution = "pois", lb = 1, ub = 1,
                                 randomized = FALSE, lambda = 2), "\n")
