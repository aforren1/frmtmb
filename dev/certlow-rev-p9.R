# Reviewer (re-review): what if an unconfirmed downward direction ("neg")
# took the subspace path (flat test, then the one-sided tests) in place
# of counting as an edge? se_lost_undetermined() patched in this process
# only. Fits: p6's quadnest k1, k2 and ZIP (edges), p8's aliased group
# terms seeds 1:8 ML and 1:2 REML (exact aliases).
# Usage: Rscript dev/certlow-rev-p9.R <rev> <asis|negsub>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-certlow-rev-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
mode <- if (length(a) > 1) a[2] else "negsub"
if (mode == "negsub") {
  f0 <- ns$se_flat_src
  f1 <- function(fit) {
    s <- f0(fit)
    s[s == "neg"] <- "subspace"
    s
  }
  environment(f1) <- environment(f0)
  assignInNamespace("se_flat_src", f1, ns = "frmtmb")
}
cat("mode", mode, "\n")
show <- function(lab, f) {
  ev <- f$cert$evidence
  cat(sprintf("%-16s level %-12s reasons %-28s se_lost %s | code %s | est %s\n",
              lab, f$cert$level, paste(names(f$cert$reasons), collapse = ";"),
              paste(names(ev$se_lost), ev$se_lost, sep = "=", collapse = ","),
              f$opt$convergence,
              paste(signif(f$opt$par[grepl("theta", names(f$opt$par))], 4), collapse = ",")))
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
src <- readLines("tests/testthat/test-se-lost-re-predict.R")
i0 <- grep("^alias_data <- function", src)
i1 <- i0 + which(src[(i0 + 1):length(src)] == "}")[1]
eval(parse(text = src[i0:i1]))
for (reml in c(FALSE, TRUE)) for (seed in if (reml) 1:2 else 1:8) {
  f <- suppressWarnings(suppressMessages(frm(y ~ x + (1 | g) + (1 | g2),
                                             data = alias_data(seed), REML = reml)))
  show(sprintf("alias s%d R%d", seed, reml), f)
}
cat("REV-P9 DONE\n")
