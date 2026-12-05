# Lane ordinal, fix round 1 (review finding 2): where the time goes.
# For each link, the operations RTMB records for one row of
#   - the link's log-odds field alone,
#   - bernoulli's density (the robust branch reads the log odds),
#   - cumulative() at categories 1, 2 and 4, sratio() and acat() at 2,
# counted by operation type from the tape's own listing, and the
# doubles cost of cumulative() over 5000 rows, 200 times.
# Usage: Rscript dev/ordinal-r87-fx-prof.R before|after
arm <- commandArgs(TRUE)[1]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "lib: frmtmb", find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
ops <- function(f, x) {
  tp <- RTMB::MakeTape(f, x)
  o <- capture.output(print(tp$print()))
  o <- trimws(o[grepl("Op ", paste0(o, " ")) & !grepl("^OpName", trimws(o))])
  nm <- sub(" .*", "", o)
  nm <- nm[!nm %in% c("InvOp", "DepOp")]
  tab <- sort(table(nm), decreasing = TRUE)
  sprintf("%3d ops: %s", length(nm),
          paste(sprintf("%s %d", names(tab), as.integer(tab)), collapse = ", "))
}
tau_raw <- c(-1, log(1.5), log(1.5))
for (lk in c("logit", "probit", "probit_approx", "cloglog", "cauchit",
             "softit")) {
  L <- ns$get_link(lk)
  q <- L[["ord_logit_eta"]] %||% L[["logit_eta"]]
  cat(sprintf("OPS %-13s q          %s\n", lk,
              if (is.null(q)) "none" else ops(function(x) q(x), 0.3)))
  fb <- ns$bernoulli(lk)
  cat(sprintf("OPS %-13s bernoulli  %s\n", lk, ops(function(e) {
    fb$lpdf(1, list(mu = L$linkinv(e), .eta_mu = e), list())
  }, 0.3)))
  fc <- ns$cumulative(lk)
  for (y in c(1, 2, 4)) {
    cat(sprintf("OPS %-13s cumul y=%d  %s\n", lk, y, ops(function(e) {
      fc$lpdf(y, list(mu = e), list(), list(tau_raw = tau_raw))
    }, 0.3)))
  }
  if (lk != "softit") {
    fs <- ns$sratio(lk)
    cat(sprintf("OPS %-13s sratio y=2 %s\n", lk, ops(function(e) {
      fs$lpdf(2, list(mu = e), list(), list(tau_raw = c(-1, 0.5, 2)))
    }, 0.3)))
  }
  fa <- ns$acat(lk)
  cat(sprintf("OPS %-13s acat y=2   %s\n", lk, ops(function(e) {
    fa$lpdf(2, list(mu = e), list(), list(tau_raw = c(-1, 0.5, 2)))
  }, 0.3)))
}
set.seed(1)
n <- 5000
eta <- rnorm(n)
y <- sample(1:4, n, TRUE)
for (lk in c("logit", "probit", "cloglog", "cauchit")) {
  fc <- ns$cumulative(lk)
  for (r in 1:2) {
    t <- system.time(for (i in 1:200) {
      fc$lpdf(y, list(mu = eta), list(), list(tau_raw = tau_raw))
    })[["elapsed"]]
    cat(sprintf("DOUBLES cumulative %-8s n=5000 x200 run %d %.3f s\n", lk,
                r, t))
  }
}
cat("PROF DONE", arm, "\n")
