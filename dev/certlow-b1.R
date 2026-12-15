# Reviewer: item 6 on two correct fits whose standard-error check loses a
# parameter as "flat" at an edge: test-quadrature-nested.R's ga:gb sd at 0
# (draws 1, 2) and test-latres.R's zero-inflated poisson whose zi
# intercept runs off. Level and reasons on each build.
# Usage: Rscript dev/certlow-rev-p6.R <rev|base>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(if (a[1] == "lane") "C:/Users/adf44/source/r/wt-certlow-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("arm", a[1], "frmtmb", format(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "RTMB", format(packageVersion("RTMB")),
    "brms", format(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")
show <- function(lab, f) {
  s <- ns$se_flat_src(f)
  if (length(s)) cat("  flat_src:", paste(names(s), s, sep = "=", collapse = ","), "\n")
  ev <- f$cert$evidence
  cat(sprintf("%-14s level %-12s reasons %-28s se_lost %s | code %s at_max %s | est %s\n",
              lab, f$cert$level, paste(names(f$cert$reasons), collapse = ";"),
              paste(names(ev$se_lost), ev$se_lost, sep = "=", collapse = ","),
              f$opt$convergence, ev$at_max,
              paste(names(f$opt$par), signif(f$opt$par, 4), sep = "=", collapse = ",")))
}
src <- readLines("tests/testthat/test-quadrature-nested.R")
i0 <- grep("^quad_nest_sn_data <- function", src)
eval(parse(text = src[i0:(i0 + 11)]))
d0 <- quad_nest_sn_data()
fo <- bf(y ~ x + (1 | ga / gb))
st <- unclass(par_template(fo, data = d0, family = skew_normal()))
for (cp in names(st)) {
  nm <- names(st[[cp]])
  if (!is.null(nm)) st[[cp]][grepl("alpha", nm)] <- 0
}
for (k in 1:2) {
  d <- d0
  d$y <- d0$y * (1 + 2e-15 * k)
  f <- suppressWarnings(suppressMessages(
    frm(fo, data = d, family = skew_normal(), quadrature = TRUE, start = st)))
  show(paste0("quadnest k", k), f)
}
src <- readLines("tests/testthat/test-latres.R")
i0 <- grep("^lr_data <- function", src)
i1 <- i0 + which(src[(i0 + 1):length(src)] == "}")[1]
eval(parse(text = src[i0:i1]))
d <- lr_data(sd = 0.5)
f <- suppressWarnings(suppressMessages(
  frm(bf(cnt ~ x + ar(t, g, cov = TRUE)) + nlf(zi ~ exp(a) / (1 + exp(a))) +
        lf(a ~ 1), family = zero_inflated_poisson(), data = d)))
show("zip a", f)
cat("REV-P6 DONE\n")
