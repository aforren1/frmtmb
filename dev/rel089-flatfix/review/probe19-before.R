# Review 4 recheck, P2 under check_se = "ignore": does the step
# component's "degenerate" loss still NaN vcov()?
#   Rscript dev/rel089-flatfix/review/probe19.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
  e <- new.env(parent = ns)
  for (f in list.files("dev/rel089-flatfix/r4/before/R", full.names = TRUE)) sys.source(f, envir = e)
  n <- 0L
  for (nm in ls(e)) if (is.function(e[[nm]]) && exists(nm, envir = ns, inherits = FALSE)) {
    assignInNamespace(nm, e[[nm]], ns); n <- n + 1L
  }
  cat("replaced", n, "functions\n")
set.seed(20261005 + 31)
n <- 400
x <- rnorm(n)
invisible(list(rnorm(n), sample(c("a", "b"), n, TRUE), rbinom(n, 1, 0.4),
               rlogis(n), runif(n), runif(n, 0.5, 2)))
cls3 <- sample(1:3, n, TRUE, prob = c(0.3, 0.3, 0.4))
lat <- c(1.5, -0.8, 0.3)[cls3] * x + c(1.5, -1.5, 0)[cls3] + rlogis(n)
d <- data.frame(y = as.integer(cut(lat, c(-Inf, -1.5, 0, 1.5, Inf))), x = x)
for (cs in c("ignore", "warning")) {
  w <- character(0)
  fit <- withCallingHandlers(frm(bf(y ~ x), family = mixture(cumulative("probit"), sratio("cloglog"), acat()),
                                 data = d, control = frmtmb_control(check_se = cs)),
    warning = function(x) { w <<- c(w, substr(conditionMessage(x), 1, 90)); invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  cat("== check_se", cs, "level", fit$cert$level, "se", fit$cert$evidence$se, "\n")
  for (x in w) cat("  WARN:", x, "\n")
  vv <- suppressWarnings(vcov(fit))
  print(signif(sqrt(diag(vv)), 4))
  lost <- ns$sdr_of(fit)$se_lost
  cat("  se_lost:", paste(names(lost), lost, sep = ":", collapse = ", "), "\n")
}
cat("PROBE19 DONE\n")
