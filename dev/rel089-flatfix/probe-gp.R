# rel089 flat fix: what tells a gp() field proved at its basis's white
# limit (test-gp-white-limit.R's first fit) from the corpus's short gp()
# fits (d-gp-hsgp-sigz, d-gp-hbypois)? The certificate's records with
# their texts, the SE check's boundary kinds, and the flat result.
#   Rscript dev/rel089-flatfix/probe-gp.R > dev/rel089-flatfix/out/probe-gp.log
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
source("dev/fitcorpus/lib.R")
show <- function(lab, f) {
  cat("\n==", lab, " level", f$cert$level, "\n")
  for (nm in names(f$cert$reasons)) {
    r <- f$cert$reasons[[nm]]
    cat(" -", nm, "[", r$level, "] pars:", paste(r$pars, collapse = ", "), "\n   ",
        substr(gsub("\\s+", " ", r$text), 1, 400), "\n")
  }
  cat(" boundary kind:", paste(names(f$cache$se_boundary_kind),
                               f$cache$se_boundary_kind, sep = "=", collapse = " "), "\n")
  cat(" flat:", f$cert$evidence$flat$ratio, paste(f$cert$evidence$flat$pars, collapse = ","), "\n")
  cat(" theta:", round(f$estimates$theta, 3), "\n")
  for (bk in f$frame$re_blocks) {
    if (!isTRUE(bk$covstruct %in% c("gp", "hsgp"))) next
    cat("  block", bk$term_label, "white:",
        tryCatch(ns$gp_basis_white(bk, f$estimates$theta[bk$theta_idx]), error = function(e) NA),
        " ridge:", tryCatch(ns$gp_white_ridge(f, bk), error = function(e) conditionMessage(e)), "\n")
  }
}
q <- function(expr) withCallingHandlers(expr, warning = function(w) invokeRestart("muffleWarning"),
                                       message = function(m) invokeRestart("muffleMessage"))
set.seed(9603)
x <- sort(stats::runif(60, 0, 10))
K <- exp(-outer(x, x, "-")^2 / (2 * 0.7^2)) + diag(1e-8, 60)
fx <- as.vector(t(chol(K)) %*% stats::rnorm(60))
d <- data.frame(x = x, y = fx + 0.3 * stats::rnorm(60))
show("white-limit test row 3", q(frm(bf(y ~ gp(x, k = 10)), data = d, family = gaussian())))
for (id in c("d-gp-hsgp-sigz", "d-gp-hbypois")) {
  cs <- fc_load_cases(id)[[1]]
  show(paste(id, "k=0"), q(cs$fit(fc_draw_data(cs, 0))))
}
cat("PROBE GP DONE\n")
