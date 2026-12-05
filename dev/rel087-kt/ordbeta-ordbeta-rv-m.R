# Review of lane ordbeta's fix round 2, probe M: timing of the no-0 and
# no-1 tests at n = 1e5 (probe L's timer evaluated its promise once),
# and the second warning of the bound-only prior case.
# Output: dev/reviews/ordbeta-rv-out/m.txt
.libPaths(c("C:/Users/adf44/source/r/rellib-r26",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
tt <- function(f) min(vapply(1:3, function(i) system.time(f())[["elapsed"]], 0))
set.seed(2)
n5 <- 1e5
f50 <- factor(sample(1:50, n5, TRUE))
Xk <- model.matrix(~ 0 + f50)
Xx <- matrix(1, n5, 1)
xf <- frmtmb:::ordbeta_xi_falls
cat("xi_falls, log kappa ~ 0 + f (50), xi ~ 1:", tt(function() xf(Xx, Xk, FALSE, FALSE, TRUE, TRUE)), "s\n")
cat("xi_falls, log1p xi:", tt(function() xf(Xx, Xk, TRUE, FALSE, TRUE, TRUE)), "s\n")
Xc <- cbind(1, rnorm(n5), rnorm(n5))
cat("xi_falls, kappa ~ 1 + x1 + x2:", tt(function() xf(Xx, Xc, FALSE, FALSE, TRUE, TRUE)), "s\n")
cat("rising, ~ 0 + f (50):", tt(function() frmtmb:::ordbeta_rising(Xk)), "s\n")
cat("row groups, 1e5 x 50:", tt(function() frmtmb:::ordbeta_row_groups(Xk)), "s\n")
set.seed(3)
d2 <- data.frame(x = rnorm(400))
mu <- plogis(0.2 + 0.6 * d2$x); m <- qlogis(mu); u <- runif(400)
d2$y <- ifelse(u < plogis(-1.5 - m), 0, ifelse(u >= plogis(1.5 - m), 1, rbeta(400, mu * 6, (1 - mu) * 6)))
d2$y[d2$y == 1] <- 0.99
ws <- character(0)
f <- withCallingHandlers(frm(bf(y ~ x), family = ordbeta(), data = d2,
                             prior = set_prior("", class = "kappa", ub = 3)),
  warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") },
  message = function(m) invokeRestart("muffleMessage"))
cat("bound-only prior warnings:\n"); cat(substr(ws, 1, 300), sep = "\n")
e <- frmtmb:::resolve_prior_input(list(frame = f$frame, spec = f$spec), f$prior)$entries
cat("resolved entries:", length(e), "\n")
cat("DONE\n")
