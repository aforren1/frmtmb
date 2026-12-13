`%||%` <- function(x, y) if (is.null(x)) y else x
.libPaths(c(Sys.getenv("PROBE_LIB"), "C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
set.seed(20261005 + 31)
n <- 400
x <- rnorm(n)
invisible(list(rnorm(n), sample(c("a", "b"), n, TRUE), rbinom(n, 1, 0.4),
               rlogis(n), runif(n), runif(n, 0.5, 2)))
cls3 <- sample(1:3, n, TRUE, prob = c(0.3, 0.3, 0.4))
lat <- c(1.5, -0.8, 0.3)[cls3] * x + c(1.5, -1.5, 0)[cls3] + rlogis(n)
d <- data.frame(y = as.integer(cut(lat, c(-Inf, -1.5, 0, 1.5, Inf))), x = x)
for (k in 0:3) {
  dk <- d; dk$x <- d$x * (1 + 2e-15 * k)
  fit <- suppressWarnings(suppressMessages(frm(bf(y ~ x), family = mixture(cumulative("probit"), sratio("cloglog"), acat()), data = dk)))
  an <- fit$cache$se_fit_an %||% fit$cache$se_analysis
  cat("k", k, "level", fit$cert$level, "ratio", signif(fit$cert$evidence$flat$ratio %||% NA, 4), "\n  pars:", paste(fit$cert$reasons$ord_unplaced$pars, collapse = ","),
      "\n  analysis lost:", paste(names(an$lost), an$lost, sep = "=", collapse = ","), "\n")
  sdr <- ns$sdr_of(fit)
  cat("  se_lost:", paste(names(sdr$se_lost), sdr$se_lost, sep = "=", collapse = ","), "\n")
  fe <- suppressWarnings(fixef(fit)); cat("  SE:", paste(rownames(fe), signif(fe[, 2], 3), collapse = " "), "\n")
}
