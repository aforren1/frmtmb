# Lane smallsilent, item 6254: brms 2.23.0's conditional_effects() band
# at an OBSERVED level of (1 | g), on the data of
# dev/reviews/parity2-short-obslevel.R (30 groups of 2 rows, seed 100).
#   Rscript dev/smallsilent-ce-brms.R
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
.libPaths("C:/Users/adf44/AppData/Local/R/win-library/4.6")
suppressMessages(library(brms))
options(mc.cores = 1)
cat("brms", as.character(packageVersion("brms")), "\n")
set.seed(100)
d <- data.frame(x = rnorm(60), g = factor(rep(1:30, each = 2)))
d$y <- 1 + 0.5 * d$x + rnorm(30)[d$g] + rnorm(60, sd = 2)
fit <- brm(y ~ x + (1 | g), data = d, chains = 4, iter = 4000,
           warmup = 1000, seed = 1, refresh = 0, silent = 2)
print(summary(fit))
ic <- list(x = c(-1, 0, 1))
for (l in c("10", "3")) {
  ce <- conditional_effects(fit, "x", re_formula = NULL, int_conditions = ic,
                            conditions = data.frame(g = l))
  e <- ce[[1]]
  cat(sprintf("BRMS level %s x %s est %s lower %s upper %s width %s se %s\n",
              l, paste(e$x, collapse = " "),
              paste(format(e$estimate__, digits = 5), collapse = " "),
              paste(format(e$lower__, digits = 5), collapse = " "),
              paste(format(e$upper__, digits = 5), collapse = " "),
              paste(format(e$upper__ - e$lower__, digits = 4), collapse = " "),
              paste(format(e$se__, digits = 4), collapse = " ")))
}
# the posterior sd of the level's effect, for the record
dr <- as_draws_df(fit)
for (l in c("10", "3")) {
  v <- dr[[paste0("r_g[", l, ",Intercept]")]]
  cat(sprintf("BRMS r_g[%s] mean %.4f sd %.4f\n", l, mean(v), sd(v)))
}
cat("done\n")
