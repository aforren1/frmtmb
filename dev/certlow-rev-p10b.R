# Reviewer (narrow check): is the split of an aliased pair of scalar
# group terms exactly flat in the objective? Moves along the curve
# sd_a^2 + sd_b^2 = const (theta = log sd) and, for contrast, one sd
# alone. Gaussian, poisson, and a student-t block beside a gaussian one.
# Usage: Rscript dev/certlow-rev-p10b.R rev
.libPaths(c("C:/Users/adf44/source/r/wt-certlow-rev-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
src <- readLines("tests/testthat/test-se-lost-re-predict.R")
i0 <- grep("^alias_data <- function", src)
i1 <- i0 + which(src[(i0 + 1):length(src)] == "}")[1]
eval(parse(text = src[i0:i1]))
curve <- function(lab, f) {
  on <- ns$outer_par_names(f)
  ia <- match("theta_1", on); ib <- match("theta_2", on)
  fn <- ns$se_probe_fn(f)
  p <- f$opt$par
  saved <- ns$obj_state_save(f$obj)
  on.exit(ns$obj_state_restore(f$obj, saved))
  f0 <- fn(p)
  S <- exp(2 * p[ia]) + exp(2 * p[ib])
  dc <- vapply(c(-0.3, -0.05, 0.05, 0.3), function(t) {
    q <- p
    q[ib] <- p[ib] + t
    rest <- S - exp(2 * q[ib])
    if (rest <= 0) return(NA_real_)
    q[ia] <- 0.5 * log(rest)
    fn(q) - f0
  }, 0)
  d1 <- vapply(c(-0.05, 0.05), function(t) { q <- p; q[ib] <- p[ib] + t; fn(q) - f0 }, 0)
  ao <- ns$re_alias_outer(f)
  cat(sprintf("%-12s level %-12s theta %s | along the curve max|dfn| %.3g | sd_b alone +-0.05: %s | alias_outer %s\n",
              lab, f$cert$level, paste(signif(p[c(ia, ib)], 4), collapse = ","),
              max(abs(dc), na.rm = TRUE), paste(signif(d1, 3), collapse = ","),
              if (NCOL(ao)) "yes" else "NULL"))
}
for (s in 1:2) curve(paste0("gauss s", s), suppressWarnings(frm(y ~ x + (1 | g) + (1 | g2), data = alias_data(s))))
for (s in 1:2) {
  d <- alias_data(s); set.seed(s)
  d$cnt <- rpois(nrow(d), exp(0.3 + 0.2 * d$x + rnorm(30, 0, 0.5)[as.integer(d$g)]))
  curve(paste0("poisson s", s), suppressWarnings(frm(cnt ~ x + (1 | g) + (1 | g2), data = d, family = poisson())))
}
for (s in 1:2) curve(paste0("student s", s), suppressWarnings(frm(y ~ x + (1 | gr(g, dist = "student")) + (1 | g2), data = alias_data(s))))
cat("REV-P10B DONE\n")
