# brms 2.24.0 on conditional_effects() of s(x, g, bs = "fs"): which
# default displays it lists, and what its x:g curve reads, beside
# frmtmb's. Seed 7701.
#   Rscript dev/parity4-fsce.R <lib|base>
args <- commandArgs(TRUE)
lib <- if (length(args) && args[1] != "base") args[1] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
suppressMessages({library(brms); library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    "brms", format(packageVersion("brms")), "\n")
set.seed(7701)
n <- 240
g <- factor(rep(c("a", "b", "c"), each = n / 3))
x <- stats::runif(n)
off <- c(a = -0.6, b = 0, c = 0.8)[as.character(g)]
amp <- c(a = 1, b = 0.4, c = -0.7)[as.character(g)]
d <- data.frame(x = x, g = g,
                y = sin(2 * pi * x) + off + amp * x + stats::rnorm(n, 0, 0.3))
rds <- "dev/parity4-out/fsce-brms.rds"
if (file.exists(rds)) {
  bfit <- readRDS(rds)
} else {
  bfit <- brms::brm(y ~ s(x, g, bs = "fs", k = 5), data = d, chains = 2,
                    iter = 1500, seed = 7701, refresh = 0, backend = "rstan",
                    cores = 1)
  saveRDS(bfit, rds)
}
ceb <- brms::conditional_effects(bfit)
cat("brms default displays:", names(ceb), "\n")
xs <- c(0.1, 0.5, 0.9)
pick <- function(df, lv) {
  df <- df[df$g == lv, ]
  vapply(xs, function(v) df$estimate__[which.min(abs(df$x - v))], 0)
}
bxg <- ceb[["x:g"]]
ffit <- frm(frmtmb::bf(y ~ s(x, g, bs = "fs", k = 5)), family = gaussian(),
            data = d)
cef <- conditional_effects(ffit)
cat("frmtmb default displays:", names(cef), "\n")
fxg <- conditional_effects(ffit, effects = "x:g")[["x:g"]]
for (lv in levels(g)) {
  cat(sprintf("level %s at x = %s: brms %s; frmtmb %s\n", lv,
              paste(xs, collapse = ","),
              paste(sprintf("%.4f", pick(bxg, lv)), collapse = " "),
              paste(sprintf("%.4f", pick(fxg, lv)), collapse = " ")))
}
if ("g" %in% names(ceb)) {
  cat("brms g display:", sprintf("%.4f", ceb[["g"]]$estimate__),
      "at x =", unique(ceb[["g"]]$x), "\n")
}
if ("g" %in% names(cef)) {
  cat("frmtmb g display:", sprintf("%.4f", cef[["g"]]$estimate__),
      "at x =", unique(cef[["g"]]$x), "\n")
}
cat("brms x display:", sprintf("%.4f", pick(transform(ceb[["x"]], g = "z"),
                                              "z")), "g held at",
    as.character(unique(ceb[["x"]]$g)), "\n")
cat("frmtmb x display:", sprintf("%.4f", pick(transform(cef[["x"]], g = "z"),
                                                "z")), "g held at",
    as.character(unique(cef[["x"]]$g)), "\n")
cat("DONE\n")
