# Review of lane parity3, R1 follow-up: does the dense joint covariance
# that ranef() now forms stay in the fit (fit$cache) and travel with it
# into saveRDS()? 5000 levels, y ~ x + (1 | g), seed 7. Arms as
# P3R_ARM=lane|base; base calls ranef() (no covariance).
arm <- Sys.getenv("P3R_ARM", "lane")
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-parity3-lib"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
set.seed(7)
L <- 5000L
g <- factor(rep(seq_len(L), each = 3L))
x <- rnorm(3 * L)
dd <- data.frame(y = 1 + 0.5 * x + rnorm(L, 0, 0.7)[g] + rnorm(3 * L), x, g)
fit <- frm(bf(y ~ x + (1 | g)), family = gaussian(), data = dd)
sz <- function() {
  f <- tempfile(fileext = ".rds")
  saveRDS(fit, f)
  s <- file.size(f) / 1e6
  unlink(f)
  s
}
cat("arm", arm, "\n")
cat(sprintf("saveRDS size before ranef(): %.1f MB\n", sz()))
invisible(suppressWarnings(ranef(fit)))
cat(sprintf("saveRDS size after ranef():  %.1f MB\n", sz()))
cat(sprintf("object.size(fit$cache$Vjoint): %.1f MB\n",
            as.numeric(object.size(fit$cache$Vjoint)) / 1e6))
