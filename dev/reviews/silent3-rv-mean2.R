# Review of lane silent3: NA mean on mixtures whose lognormal sigma does
# not read the draw (finite: must keep a number), and conditional_effects()
# and fitted() of the same me() fit.
#   Rscript dev/reviews/silent3-rv-mean2.R <before|after>
arm <- commandArgs(trailingOnly = TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "after") libs <- c("C:/Users/adf44/source/r/wt-silent3-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "arm", arm, "\n")
run <- function(expr) {
  w <- character()
  v <- tryCatch(withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, class(c)[1])
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage")),
  error = function(e) structure(conditionMessage(e), class = "err"))
  list(v = v, w = unique(w))
}
f6 <- function(x) paste(format(as.numeric(x), digits = 6), collapse = " ")
show <- function(tag, r) {
  if (inherits(r$v, "err")) {
    cat(sprintf("%-46s ERROR %s\n", tag, substr(r$v, 1, 120)))
    return(invisible())
  }
  v <- r$v
  cols <- intersect(c("Estimate", "Est.Error", "Q2.5", "Q97.5"), colnames(v))
  s <- paste(vapply(cols, function(cc) paste(cc, f6(v[, cc])), ""),
             collapse = " | ")
  cat(sprintf("%-46s %s W[%s]\n", tag, s, paste(r$w, collapse = ",")))
}
n <- 800
J <- 30
set.seed(7201)
dm <- data.frame(l = stats::rnorm(n), sz = 0.3, g = factor(sample(J, n, TRUE)))
dm$zo <- dm$l + stats::rnorm(n, 0, 0.3)
k <- stats::rbinom(n, 1, 0.5)
dm$y2 <- ifelse(k == 1, stats::rnorm(n, 8, exp(-0.3 + 0.2 * dm$l)),
                exp(stats::rnorm(n, 0.5, 0.3)))
fam <- mixture(gaussian(), lognormal(), order = "none")
f1 <- run(frm(bf(y2 ~ 1, sigma1 ~ me(zo, sz)), family = fam, data = dm))
if (inherits(f1$v, "err")) cat("4a fit ERROR", f1$v, "\n") else {
  show("4a mix(gaussian, lognormal) sigma1 ~ me()",
       run(fitted(f1$v, newdata = data.frame(zo = c(0, 1), sz = 3))))
}
f2 <- run(frm(bf(y2 ~ 1, sigma1 ~ 1 + (1 | g)), family = fam, data = dm))
if (inherits(f2$v, "err")) cat("4b fit ERROR", f2$v, "\n") else {
  show("4b mix(gaussian, lognormal) sigma1 ~ (1|g)",
       run(fitted(f2$v, newdata = data.frame(g = c("new", "3")),
                  allow_new_levels = TRUE)))
}
# the lognormal component's sigma2 reads the draw: infinite, NA
f3 <- run(frm(bf(y2 ~ 1, sigma2 ~ 1 + (1 | g)), family = fam, data = dm))
if (inherits(f3$v, "err")) cat("4c fit ERROR", f3$v, "\n") else {
  show("4c mix(gaussian, lognormal) sigma2 ~ (1|g)",
       run(fitted(f3$v, newdata = data.frame(g = c("new", "3")),
                  allow_new_levels = TRUE)))
}
cat("DONE\n")
