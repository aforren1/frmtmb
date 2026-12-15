# Reviewer (narrow check): re_alias_null() before and after the split into
# re_alias_pairs(), on the fixtures of test-se-lost-re-predict.R; and, on
# the lane build, re_alias_outer(), its flatness along the objective, and
# the level of exact and near aliases (one relabeled row, two merged
# levels, five rows) and a student-t block beside a gaussian one.
# Lane copy of dev/certlow-rev-p10.R: the lane build, compared with the
# reviewer's rellib-r31 run (dev/certlow-rev-out2/p10-base.rds).
# Usage: Rscript dev/certlow-p10.R lane
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(if (a[1] == "lane") "C:/Users/adf44/source/r/wt-certlow-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
rev <- a[1] == "lane"
cat("arm", a[1], format(packageVersion("frmtmb")), dirname(find.package("frmtmb")), "\n")
src <- readLines("tests/testthat/test-se-lost-re-predict.R")
i0 <- grep("^alias_data <- function", src)
i1 <- i0 + which(src[(i0 + 1):length(src)] == "}")[1]
eval(parse(text = src[i0:i1]))
slope_data <- function(seed) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] + stats::rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, g2 = factor(paste0("h", as.integer(g))), x = 2000 + 3 * z,
             y = eta + stats::rnorm(300))
}
flat_along <- function(f, v) {
  fn <- ns$se_probe_fn(f)
  p <- f$opt$par
  saved <- ns$obj_state_save(f$obj)
  on.exit(ns$obj_state_restore(f$obj, saved))
  f0 <- fn(p)
  v <- v / max(abs(v))
  max(abs(vapply(c(-0.5, -0.1, 0.1, 0.5), function(t) fn(p + t * v) - f0, 0)))
}
res <- list()
run <- function(lab, expr) {
  f <- tryCatch(suppressWarnings(suppressMessages(expr)), error = function(e) e)
  if (inherits(f, "error")) { cat(sprintf("%-22s ERROR %s\n", lab, conditionMessage(f))); return() }
  Q <- tryCatch(ns$joint_precision(f), error = function(e) NULL)
  al <- tryCatch(ns$re_alias_null(f, Q), error = function(e) e)
  res[[lab]] <<- al
  pf <- tryCatch(fitted(f, newdata = model.frame(f)[1:4, , drop = FALSE],
                        re_formula = ~ (1 | g)), error = function(e) NULL)
  line <- sprintf("%-22s level %-12s reasons %-26s null %s terms %s nanSE(g) %s",
                  lab, f$cert$level, paste(names(f$cert$reasons), collapse = ";"),
                  if (is.matrix(al)) paste(dim(al), collapse = "x") else class(al)[1],
                  paste(f$cache$re_alias_terms, collapse = "|"),
                  if (is.null(pf)) "NA" else sum(is.nan(pf[, "Est.Error"])))
  if (rev) {
    ao <- ns$re_alias_outer(f)
    fa <- if (NCOL(ao)) max(vapply(seq_len(ncol(ao)), function(k) flat_along(f, ao[, k]), 0)) else NA
    line <- paste0(line, sprintf(" | outer %s rows %s | max|dfn| along %.3g | se_lost %s", 
                   if (NCOL(ao)) paste(dim(ao), collapse = "x") else "NULL",
                   if (NCOL(ao)) paste(rownames(ao)[rowSums(abs(ao)) > 0], collapse = ",") else "-",
                   fa, paste(names(f$cert$evidence$se_lost), f$cert$evidence$se_lost, sep = "=", collapse = ",")))
  }
  cat(line, "\n")
}
for (s in 1:8) run(paste0("alias s", s), frm(y ~ x + (1 | g) + (1 | g2), data = alias_data(s)))
for (s in 1:2) run(paste0("alias REML s", s), frm(y ~ x + (1 | g) + (1 | g2), data = alias_data(s), REML = TRUE))
for (kind in c("one_row", "merge2", "five_rows", "other")) for (s in 1:4)
  run(paste(kind, s), frm(y ~ x + (1 | g) + (1 | g2), data = alias_data(s, kind)))
for (s in 1:2) run(paste0("slope s", s), frm(y ~ 1 + (1 + x | g) + (1 + x | g2), data = slope_data(s),
                                         control = frmtmb_control(autoscale = FALSE)))
for (s in 1:2) {
  d <- alias_data(s); d$cnt <- rpois(nrow(d), exp(0.3 + 0.2 * d$x + rnorm(30, 0, 0.5)[as.integer(d$g)]))
  run(paste0("poisson s", s), frm(cnt ~ x + (1 | g) + (1 | g2), data = d, family = poisson()))
}
for (s in 1:2) run(paste0("student s", s), frm(y ~ x + (1 | gr(g, dist = "student")) + (1 | g2), data = alias_data(s)))
saveRDS(res, "dev/certlow-p10-lane.rds")
if (rev) {
  rr <- readRDS("dev/certlow-rev-out2/p10-base.rds")
  for (n in intersect(names(res), names(rr))) {
    x <- res[[n]]; y <- rr[[n]]
    same <- if (is.matrix(x) && is.matrix(y)) identical(dim(x), dim(y)) && max(abs(x - y)) == 0 else identical(class(x), class(y)) && is.null(x) == is.null(y)
    cat(sprintf("compare %-22s identical %s\n", n, same))
  }
}
cat("CERTLOW-P10 DONE\n")
