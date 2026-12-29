# brms's fit2 under its own priors (Gamma identity, a placed slope), the
# case the third start of fit_recovery_starts() was written for, and copies
# with resampled rows. Rscript dev/prune-fit2.R <lib> <shard> <shards>
a <- commandArgs(TRUE)
.libPaths(c(a[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(testthat); library(frmtmb)}); source("dev/prune-lib.R"); ns <- asNamespace("frmtmb")
sys.source("tests/testthat/helper-brms-suite.R", envir = environment())
P <- c("fit_recovery_starts", "optimizer_from_best"); o <- mget(P, envir = ns); hit <- character(0)
put <- function(p, f) { unlockBinding(p, ns); assign(p, f, ns); lockBinding(p, ns) }
d0 <- brms_fixture_data(2); d0$Trt <- as.numeric(as.character(d0$Trt))
pr <- c(set_prior("normal(2, 2)", nlpar = "a"), set_prior("normal(0, 3)", nlpar = "b"))
fos <- list(re = bf(count | weights(AgeSD) ~ a + b, a ~ Age + (1 | ID1 | patient), b ~ Age + (1 | ID1 | patient), nl = TRUE),
            fixed = bf(count ~ a + b, a ~ Age, b ~ Age, nl = TRUE), one = bf(count ~ a, a ~ Age, nl = TRUE))
for (s in 0:7) if (s %% as.integer(a[3]) == as.integer(a[2])) for (nm in names(fos)) for (off in c("none", P, "both")) {
  set.seed(s); d <- if (s == 0) d0 else d0[sort(sample(nrow(d0), replace = TRUE)), ]
  for (p in P) { f <- o[[p]]; body(f) <- bquote({ .(function(p) hit <<- c(hit, p))(.(p)); .(if (off %in% c(p, "both")) pr_off[[p]] else body(f)) }); put(p, f) }
  hit <- character(0); w <- character(0)
  m <- withCallingHandlers(tryCatch(frm(fos[[nm]], data = d, family = Gamma("identity"), prior = if (nm == "one") pr[1, ] else pr,
      control = frmtmb_control(starts = 0)), error = function(e) e),
    warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") }, message = function(c) invokeRestart("muffleMessage"))
  cat("FIT2", nm, s, "off", off, "| hit", unique(hit), "|", if (inherits(m, "error")) paste("ERR", substr(gsub("\n", " ", conditionMessage(m)), 1, 110)) else
    paste(format(m$opt$objective, digits = 8), m$opt$convergence, paste(unique(w), collapse = ";")), "\n")
}
