# Review of the flat fix, item 2: the "kept by tiers 3/4" rule on a true
# alias. Two aliased group terms (g2 a relabeled g) beside a third term
# with no variance, whose sd at 0 sends the SE check to tier 3. Per fit:
# the fixed test (as installed), the before-fix function, the SE
# check's tier and lost parameters, the SEs of the three log sds, and
# the likelihood along the alias (the two sds moved along their circle).
#   Rscript dev/rel089-flatfix/review/probe6.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
old <- new.env(parent = ns)
sys.source("dev/rel089-flatfix/cert-flat-before.R", envir = old)
source("dev/fitcorpus/lib.R")
alias_data <- function(seed) {
  set.seed(seed)
  n <- 300L
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(1:30, length.out = n)))
  d$g2 <- factor(paste0("h", as.integer(d$g)))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(30L, 0, 0.7)[d$g] +
    stats::rnorm(n, 0, 0.5)
  d
}
for (reml in c(TRUE, FALSE)) {
  for (seed in c(3, 4, 6)) {
    d <- alias_data(seed)
    set.seed(100 + seed)
    d$h <- factor(sample(12L, nrow(d), TRUE))
    cap <- fc_capture(frm(y ~ x + (1 | g) + (1 | g2) + (1 | h), data = d,
                          REML = reml))
    fit <- cap$value
    an <- fit$cache$se_fit_an
    fl <- fit$cert$evidence$flat
    ro <- old$cert_flat_check(fit)
    se <- suppressWarnings(sqrt(diag(vcov(fit, full = TRUE))))
    th <- fit$opt$par[names(fit$opt$par) == "theta"]
    cat(sprintf("== seed %d %s: level %s; messages %d warnings %d: %s\n", seed,
                if (reml) "REML" else "ML", fit$cert$level, length(cap$mmsg),
                length(cap$wmsg), paste(substr(c(cap$mmsg, cap$wmsg), 1, 80), collapse = " | ")))
    cat("   sds", paste(signif(exp(th), 4), collapse = ", "),
        "  SE check tier", an$tier, "lost", paste(names(an$lost), an$lost, sep = ":", collapse = ","), "\n")
    cat("   fixed test: flat", fl$flat, "ratio", signif(fl$ratio, 3), "coords", fl$coords,
        "| before-fix: run", ro$run, "flat", ro$flat, "ratio", signif(ro$ratio, 3),
        "pars", paste(ro$pars, collapse = "+"), "\n")
    cat("   SE:", paste(names(se), signif(se, 4), collapse = "  "), "\n")
    # the objective along the alias: sd_g^2 + sd_g2^2 held, the split moved
    T2 <- sum(exp(2 * th[1:2]))
    p0 <- fit$opt$par
    it <- which(names(p0) == "theta")
    nll <- vapply(c(0.1, 0.3, 0.5, 0.7, 0.9), function(w) {
      p <- p0
      p[it[1]] <- 0.5 * log(w * T2)
      p[it[2]] <- 0.5 * log((1 - w) * T2)
      as.numeric(fit$obj$fn(p))
    }, 0)
    cat("   objective at the split w = 0.1..0.9 minus the fit's:",
        paste(signif(nll - fit$opt$objective, 3), collapse = " "), "\n")
  }
}
cat("PROBE6 DONE\n")
