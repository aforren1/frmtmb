# Merge step 1 debug: why the dense route of a two-slope alias
# (autoscale = FALSE, seed 3 of dev/rel088-ms1-alias.R) keeps a finite
# one-term SE. Prints the alias columns, the held null and the
# prediction gradient's projection on it.
#   Rscript dev/rel088-ms1-debug.R <lib> <seed> <arm>
args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(args[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
seed <- as.integer(args[2])
arm <- args[3]
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), " frmtmb",
    format(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
set.seed(seed)
g <- factor(rep(1:20, each = 15))
z <- stats::rnorm(300)
eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] +
  stats::rnorm(20, 0, 0.5)[g] * z + 0.3 * z
d <- data.frame(g = g, g2 = factor(paste0("h", as.integer(g))),
                x = 2000 + 3 * z, y = eta + stats::rnorm(300))
if (arm == "z") d$x <- z
ctl <- if (arm == "default") frmtmb_control() else
  frmtmb_control(autoscale = FALSE)
f <- suppressWarnings(frm(y ~ 1 + (1 + x | g) + (1 + x | g2), data = d,
                          control = ctl))
print(f$estimates$theta)
print(VarCorr(f))
Q <- ns$joint_precision(f)
blocks <- f$frame[["re_blocks_fit"]] %||% f$frame[["re_blocks"]]
cat("blocks:", length(blocks), vapply(blocks, `[[`, "", "covstruct"), "\n")
a1 <- tryCatch(ns$re_alias_null(f, Q), error = function(e) conditionMessage(e))
str(a1)
jc <- ns$get_joint_cov(f)
cat("null cols", NCOL(jc$null), " lost_pos", jc$lost_pos, " why",
    jc$lost_why, "\n")
print(f$cache$re_alias_terms)
nd <- d[c(1, 16), ]
print(fitted(f, newdata = nd, re_formula = ~ (1 + x | g)))
cat("DEBUG DONE\n")
