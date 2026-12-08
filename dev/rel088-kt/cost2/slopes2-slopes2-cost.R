# Lane slopes2, item 6193: the first get_joint_cov() and emmeans() of a
# centered random slope at 6006 joint parameters (3000 groups x 4 rows,
# y ~ x + (1 + x | g), x = 2000 + z, seed 1; the release review's
# design), and the in-sample fitted() SEs against the twin on the
# standardized column. Time by proc.time(), memory by gc()'s max used.
# Usage: Rscript dev/slopes2-cost.R <lib|base>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/rellib-r28" else
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
set.seed(1)
n_g <- 3000
per <- 4
g <- factor(rep(seq_len(n_g), each = per))
z <- stats::rnorm(n_g * per)
eta <- 0.5 + stats::rnorm(n_g, 0, 0.5)[g] +
  stats::rnorm(n_g, 0, 0.5)[g] * z + 0.3 * z
d <- data.frame(g = g, x = 2000 + z, y = eta + stats::rnorm(n_g * per))
dz <- d
dz$x <- (d$x - mean(d$x)) / stats::sd(d$x)
w <- character(0)
hw <- function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") }
fe <- withCallingHandlers(suppressMessages(frm(y ~ x + (1 + x | g), data = d)),
                          warning = hw)
cat("fit warnings:", length(w), "\n")
invisible(gc(reset = TRUE))
m0 <- sum(gc()[, 2])
t1 <- system.time(jc <- withCallingHandlers(ns$get_joint_cov(fe),
                                             warning = hw))[["elapsed"]]
m1 <- sum(gc()[, 6])
cat(sprintf("first get_joint_cov(): %.2f s, max used %.0f MB (%.0f MB before); sparse %s; probe ran %s\n",
            t1, m1, m0, ns$jc_is_sparse(jc), isTRUE(fe$cache$joint_checked)))
t2 <- system.time(e <- withCallingHandlers(summary(emmeans::emmeans(fe, ~ x)),
                                            warning = hw))[["elapsed"]]
cat(sprintf("first emmeans() after it: %.2f s; SE %.10g\n", t2, e$SE))
t3 <- system.time(fs <- withCallingHandlers(fitted(fe)[, "Est.Error"],
                                             warning = hw))[["elapsed"]]
cat(sprintf("first fitted(): %.2f s\n", t3))
fz <- suppressMessages(frm(y ~ x + (1 + x | g), data = dz))
ez <- summary(emmeans::emmeans(fz, ~ x))
cat(sprintf("fitted() SE vs twin: %.2e ; emmeans SE vs twin: %.2e\n",
            max(abs(fs / fitted(fz)[, "Est.Error"] - 1)),
            abs(e$SE / ez$SE - 1)))
cat("warnings:", paste(unique(w), collapse = ","), "\n")
print(object.size(fe$cache), units = "MB")
cat("END\n")
