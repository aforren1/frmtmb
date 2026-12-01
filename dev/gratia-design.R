# Lane gratia: the design gratia 0.12.1 draws its simultaneous deviation
# through (smooth_uncertainty_design(), as add_smooth_intervals() calls
# it), against mgcv's lpmatrix, on the fixture of test-curve-gratia.R.
# Then gratia's own simultaneous_intervals() on shared deviations, fed
# the whole-predictor design and the smooth-only one, so that the two
# constructions are compared on the same draws.
.libPaths(c("C:/Users/adf44/source/r/wt-gratia-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({ library(mgcv); loadNamespace("gratia") })
cat("lib: gratia", format(packageVersion("gratia")),
    dirname(find.package("gratia")), "\n")
ns <- asNamespace("gratia")
set.seed(7)
d <- data.frame(x = sort(stats::runif(300)))
d$y <- 2 * sin(pi * d$x) + 0.6 * d$x + stats::rnorm(300, 0, 0.4)
gm <- mgcv::gam(y ~ s(x, k = 10), data = d, method = "ML")
g <- data.frame(x = seq(0, 1, length.out = 60))
sm <- gm$smooth[[1L]]
cs <- sm$first.para:sm$last.para
Cg <- mgcv::PredictMat(sm, g)
Xp <- mgcv::predict.gam(gm, newdata = g, type = "lpmatrix")
V <- ns$get_vcov(gm, unconditional = FALSE, frequentist = FALSE)
cat(sprintf("VCOV identical_to_Vp=%s\n", identical(unname(V), unname(gm$Vp))))
des <- ns$smooth_uncertainty_design(sm, Cg, gm, V, overall_uncertainty = TRUE)
full_X <- matrix(0, nrow(Cg), ncol(V))
full_X[, des$cols] <- des$X
cat(sprintf("DESIGN cols=%s max_abs(full_X - lpmatrix)=%.3e\n",
            paste(des$cols, collapse = ","), max(abs(full_X - unname(Xp)))))
cat(sprintf("CMX %s\n", paste(format(gm$cmX, digits = 3), collapse = " ")))
se <- sqrt(rowSums((Xp %*% gm$Vp) * Xp))
set.seed(11)
dev <- ns$simultaneous_coefficient_deviations(V, 100000L, 1L)
smooth_X <- matrix(0, nrow(Cg), ncol(V))
smooth_X[, cs] <- Cg
est <- as.numeric(Xp %*% coef(gm))
a <- ns$simultaneous_intervals(est, se, full_X, V, n_sim = 100000L,
                               deviations = dev)$critical
b <- ns$simultaneous_intervals(est, se, smooth_X, V, n_sim = 100000L,
                               deviations = dev)$critical
cat(sprintf("SHARED whole_predictor=%.6f smooth_only=%.6f ratio=%.5f\n",
            a, b, b / a))
