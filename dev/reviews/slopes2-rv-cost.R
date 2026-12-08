# Review of lane slopes2: time and memory of the first joint read of a
# centered random slope at 3508 joint parameters (1752 groups x 4 rows,
# y ~ x + (1 + x | g), x = 2000 + z, seed 1), with the default dense-factor
# limit (4000: the factor route) or a limit of 3000 (the sparse route on
# the lane, the mapped inverse plus reader check on the base). Also the
# saved size of the fit after fitted() and vcov(), and fitted() SEs
# against the twin.
# Usage: Rscript dev/reviews/slopes2-rv-cost.R <lib|base> <limit>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-slopes2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", a[1], "limit", a[2], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
options(frmtmb.joint_root_max = as.integer(a[2]))
set.seed(1)
n_g <- 1752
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
cat("joint parameters", length(fe$obj$env$par), "fit warnings:", length(w), "\n")
sz <- function(x) { f <- tempfile(); saveRDS(x, f); s <- file.size(f); unlink(f); round(s / 1024) }
cat("RDS fresh", sz(fe), "KB\n")
invisible(gc(reset = TRUE))
m0 <- sum(gc()[, 2])
t1 <- system.time(jc <- withCallingHandlers(ns$get_joint_cov(fe),
                                             warning = hw))[["elapsed"]]
m1 <- sum(gc()[, 6])
cat(sprintf("first get_joint_cov(): %.2f s, max used %.0f MB (%.0f MB before); sparse %s; probe ran %s\n",
            t1, m1, m0, ns$jc_is_sparse(jc), isTRUE(fe$cache$joint_checked)))
t3 <- system.time(fs <- withCallingHandlers(fitted(fe)[, "Est.Error"],
                                             warning = hw))[["elapsed"]]
cat(sprintf("first fitted(): %.2f s ; RDS after fitted() %d KB\n", t3, sz(fe)))
t4 <- system.time(v <- withCallingHandlers(vcov(fe), warning = hw))[["elapsed"]]
cat(sprintf("vcov(): %.2f s ; RDS after vcov() %d KB\n", t4, sz(fe)))
fz <- suppressMessages(frm(y ~ x + (1 + x | g), data = dz))
cat(sprintf("fitted() SE vs twin: %.2e\n",
            max(abs(fs / fitted(fz)[, "Est.Error"] - 1))))
cat("warnings:", paste(unique(w), collapse = ","), "\n")
cat("END\n")
