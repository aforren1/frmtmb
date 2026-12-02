# Release review of 0.86.0: the slpw + gp() fits whose every standard
# error is lost (seeds 4, 8, 19 of probe.R part C), and a control without
# gp(). What do frm(), summary() and vcov() say? One library per process.
#   Rscript dev/reviews/rel086-rv/probe3.R <lib>
args <- commandArgs(trailingOnly = TRUE)
lib <- args[[1]]
.libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")

said <- function(expr) {
  cls <- character(0)
  val <- withCallingHandlers(expr,
    message = function(m) {
      cls <<- c(cls, paste0("M:", class(m)[1L], " ",
                            substr(conditionMessage(m), 1, 70)))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      cls <<- c(cls, paste0("W:", class(w)[1L], " ",
                            substr(conditionMessage(w), 1, 70)))
      invokeRestart("muffleWarning")
    })
  list(value = val, said = cls)
}

slp_gp <- function(seed, gpeff = 15) {
  set.seed(seed)
  d <- expand.grid(Days = 0:9, Subject = factor(1:18))
  ss <- 2
  S <- matrix(c(24.74^2, 0.066 * 24.74 * ss, 0.066 * 24.74 * ss, ss^2), 2)
  U <- matrix(stats::rnorm(36), 18) %*% chol(S)
  mu <- 251.4 + 10.47 * d$Days + U[d$Subject, 1] + U[d$Subject, 2] * d$Days
  d$Reaction <- mu + stats::rnorm(nrow(d), 0, 25.59)
  set.seed(1000 + seed)
  d$w <- sample(seq(0, 1, length.out = 12), nrow(d), replace = TRUE)
  d$Reaction <- d$Reaction + gpeff * sin(2 * pi * d$w)
  d
}

for (seed in c(4L, 8L, 19L)) {
  d <- slp_gp(seed)
  for (fo in c("gp", "nogp")) {
    f <- if (fo == "gp") {
      bf(Reaction ~ Days + gp(w) + (Days | Subject))
    } else {
      bf(Reaction ~ Days + (Days | Subject))
    }
    r <- said(frm(f, data = d))
    fit <- r$value
    th <- fit$opt$par[names(fit$opt$par) == "theta"]
    cat(sprintf("== seed %d %s | code %s | logLik %.6f | theta %s\n", seed,
                fo, fit$opt$convergence, as.numeric(logLik(fit)),
                paste(signif(th, 4), collapse = " ")))
    cat("   frm:", if (length(r$said)) paste(r$said, collapse = " ; ") else
      "none", "\n")
    cat("   deferred:", !is.null(fit$cache$se_deferred), "\n")
    s <- said(summary(fit))
    cat("   summary:", if (length(s$said)) paste(s$said, collapse = " ; ")
        else "none", "\n")
    v <- said(vcov(fit))
    cat("   vcov:", if (length(v$said)) paste(v$said, collapse = " ; ")
        else "none", "| NaN", sum(is.nan(v$value)), "of",
        length(v$value), "\n")
    cat("   se_lost:", paste(sprintf("%s=%s", names(ns$sdr_of(fit)$se_lost),
                                     ns$sdr_of(fit)$se_lost),
                             collapse = ","), "\n")
  }
}
cat("PROBE3 END\n")
