# Merge step 1 debug: on the default (multi-start) fit of
# dev/rel088-ms1-alias.R, the cosines jc_nonest_null() reads for each
# column of the held null, on the one-term prediction.
#   Rscript dev/rel088-ms1-debug2.R <lib> <seed> <arm>
args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(strsplit(args[1], ";")[[1]], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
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
ctl <- if (arm == "default") frmtmb_control() else
  frmtmb_control(autoscale = FALSE)
f <- suppressWarnings(frm(y ~ 1 + (1 + x | g) + (1 + x | g2), data = d,
                          control = ctl))
cat("theta:", format(f$estimates$theta, digits = 4), "\n")
cat("par_units:", if (is.null(f$par_units)) "NULL" else
  format(range(f$par_units), digits = 4), "\n")
jc <- ns$get_joint_cov(f)
N <- jc$null
cat("null cols", NCOL(N), " limit", attr(N, "limit"), " flat cols",
    jc$flat$cols, " dscale len", length(jc$flat$dscale), " units len",
    length(jc$units), " NROW", NROW(N), "\n")
cat("alias terms:", f$cache$re_alias_terms, "\n")
orig <- ns$jc_nonest_null
hook <- function(jc, G, pos) {
  N <- jc$null
  s <- if (length(jc$flat$dscale) == NROW(N)) jc$flat$dscale else
    1 / (jc$units %||% rep(1, NROW(N)))
  s[!is.finite(s) | !(s > 0)] <- 1
  Gm <- as.matrix(G)
  Gq <- Gm / rep(s[pos], each = NROW(Gm))
  Nq <- N * s
  num <- abs(Gq %*% Nq[pos, , drop = FALSE])
  den <- outer(sqrt(rowSums(Gq^2)), sqrt(colSums(Nq^2)))
  cat("  cos per column (max over rows):",
      format(apply(num / den, 2, max), digits = 3), "\n")
  cat("  tol", ns$se_pred_tol, " pos len", length(pos), "\n")
  orig(jc, G, pos)
}
environment(hook) <- ns
utils::assignInNamespace("jc_nonest_null", hook, "frmtmb")
nd <- d[c(1, 16), ]
print(suppressWarnings(fitted(f, newdata = nd, re_formula = ~ (1 + x | g))))
cat("DEBUG2 DONE\n")
