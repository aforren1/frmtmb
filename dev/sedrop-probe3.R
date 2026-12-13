# Lane sedrop: seed 3 of sedrop-probe2.R in detail.
.libPaths(c("C:/Users/adf44/source/r/wt-sedrop-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
set.seed(3)
n <- 300
d <- data.frame(x = rnorm(n), g = factor(sample(1:12, n, TRUE)))
y <- plogis(0.3 + 0.5 * d$x + rnorm(n, 0, 0.8))
y <- pmin(pmax(rbeta(n, 4 * plogis(0.3 + 0.5 * d$x), 4 * (1 - plogis(0.3 + 0.5 * d$x))), 1e-6), 1 - 1e-6)
y[sample(n, 30)] <- 0
d$y <- y
f <- withCallingHandlers(frm(bf(y ~ x + (1 | g)), data = d,
                             family = zero_one_inflated_beta()),
  warning = function(w) { cat("WARNING:", conditionMessage(w), "\n\n"); invokeRestart("muffleWarning") },
  message = function(m) { cat("MESSAGE:", conditionMessage(m), "\n\n"); invokeRestart("muffleMessage") })
print(f$opt$par)
print(f$opt$convergence)
an <- f$cache$se_fit_an %||% f$cache$se_analysis
print(an$lost)
# the same fit without the coi problem: drop coi by holding it
f2 <- withCallingHandlers(frm(bf(y ~ x + (1 | g), coi = 0.5), data = d,
                             family = zero_one_inflated_beta()),
  warning = function(w) { cat("WARNING:", conditionMessage(w), "\n\n"); invokeRestart("muffleWarning") },
  message = function(m) { cat("MESSAGE:", conditionMessage(m), "\n\n"); invokeRestart("muffleMessage") })
print(f2$opt$par)
