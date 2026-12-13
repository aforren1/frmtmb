# Lane dcond pilot: dcond_measure() on three fits, to check the
# instrument before the calibration runs. Run from the worktree root.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
source("dev/dcond-measure-lib.R")
options(width = 200)

# the control: a standardized covariate, which every system must find
# well conditioned with no direction below its floor
set.seed(4)
d0 <- data.frame(z = rnorm(200))
d0$y <- 1 + 0.5 * d0$z + rnorm(200)
f0 <- frm(y ~ z, family = gaussian(), data = d0)

set.seed(1)
d1 <- data.frame(x = runif(200, 1, 2))
d1$y <- 1 + sin(3 * d1$x) + rnorm(200, 0, 0.3)
f1 <- frm(y ~ poly(x, 6, raw = TRUE), family = gaussian(), data = d1)

set.seed(2)
d2 <- data.frame(g = factor(rep(1:20, each = 10)), z = rnorm(200))
d2$year <- 2000 + 3 * d2$z
b <- rnorm(20, 0, 1)
s <- rnorm(20, 0, 0.2)
d2$y <- 2 + b[d2$g] + (0.5 + s[d2$g]) * d2$z + rnorm(200, 0, 0.5)
f2 <- frm(y ~ year + (1 + year | g), family = gaussian(), data = d2)

set.seed(3)
d3 <- data.frame(x = runif(300, 1, 2),
                 g = factor(rep(seq_len(30), length.out = 300)))
u <- rnorm(30, 0, 0.5)[d3$g]
d3$yc <- factor(cut(0.8 * (sin(3 * d3$x) + u) + rlogis(300),
                    c(-Inf, 0, 0.8, Inf), labels = c("lo", "mid", "hi")),
                ordered = TRUE)
for (j in 1:7) d3[[paste0("x", j)]] <- d3$x^j
f3 <- frm(yc ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g),
          family = cumulative(), data = d3, REML = TRUE)

for (nm in c("f0", "f1", "f2", "f3")) {
  t0 <- proc.time()[["elapsed"]]
  m <- dcond_measure(get(nm), nm)
  print(dcond_context(get(nm), nm))
  print(m[, c("system", "np", "kappa", "kappa_capped", "kappa_dir",
              "kappa_ref", "nneg", "nbelow", "nflat", "maxerr", "same_as",
              "note")], digits = 3)
  cat(nm, "seconds", proc.time()[["elapsed"]] - t0, "\n\n")
}
